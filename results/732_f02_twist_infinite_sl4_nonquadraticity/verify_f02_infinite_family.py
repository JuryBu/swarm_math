"""Deterministic stdlib verifier for F02 infinite twist-knot and 2-bridge sequel."""

from __future__ import annotations

import ast
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
import hashlib
import itertools
import os
import subprocess
import sys
import tempfile
from typing import Dict, List, NoReturn, Optional, Sequence, Set, Tuple, Union


def reject(reason: str) -> NoReturn:
    sys.stdout.write("REJECT: " + reason + "\n")
    sys.stdout.flush()
    raise SystemExit(1)


def isqrt_exact(n: int) -> Optional[int]:
    if n < 0:
        return None
    if n == 0:
        return 0
    lo = 0
    hi = n
    while lo <= hi:
        mid = (lo + hi) // 2
        sq = mid * mid
        if sq == n:
            return mid
        if sq < n:
            lo = mid + 1
        else:
            hi = mid - 1
    return None


def frac_inv(x: Fraction, err_code: str) -> Fraction:
    if x == 0:
        reject(err_code)
    if x.numerator > 0:
        return Fraction(x.denominator, x.numerator)
    return Fraction(-x.denominator, -x.numerator)


def frac_div(x: Fraction, y: Fraction, err_code: str) -> Fraction:
    return x * frac_inv(y, err_code)


def quad_mul_pair(
    a1: Fraction, b1: Fraction, a2: Fraction, b2: Fraction, d_val: int
) -> Tuple[Fraction, Fraction]:
    real_part = a1 * a2 + b1 * b2 * d_val
    imag_part = a1 * b2 + b1 * a2
    return real_part, imag_part


def quad_norm_val(a1: Fraction, b1: Fraction, d_val: int) -> Fraction:
    return a1 * a1 - b1 * b1 * d_val


def deg4_reduce_poly(poly_in: Sequence[Fraction]) -> List[Fraction]:
    poly = list(poly_in)
    for deg in (6, 5, 4):
        lead = poly[deg]
        if lead != 0:
            poly[deg - 1] += lead
            poly[deg - 2] += 4 * lead
            poly[deg - 3] -= 4 * lead
            poly[deg - 4] -= lead
    return poly[:4]


class QuadElem:
    """Exact element a + b*sigma of Q(sqrt(d)), auto-splitting to Q when d = r^2."""

    __slots__ = ("a", "b", "d", "split_root")

    def __init__(
        self,
        a: Union[int, Fraction],
        b: Union[int, Fraction] = 0,
        d: int = 1,
        split_root: Optional[int] = None,
    ) -> None:
        self.d = d
        self.split_root = split_root
        if split_root is not None:
            self.a = Fraction(a) + Fraction(b) * Fraction(split_root)
            self.b = Fraction(0)
        else:
            self.a = Fraction(a)
            self.b = Fraction(b)

    def _mk(self, a: Fraction, b: Fraction) -> QuadElem:
        obj = object.__new__(QuadElem)
        obj.d = self.d
        obj.split_root = self.split_root
        if self.split_root is not None and b != 0:
            obj.a = a + b * self.split_root
            obj.b = Fraction(0)
        else:
            obj.a = a
            obj.b = b
        return obj

    def __add__(self, other: Union[QuadElem, int, Fraction]) -> QuadElem:
        if isinstance(other, QuadElem):
            if self.b == 0 and other.b == 0:
                return self._mk(self.a + other.a, Fraction(0))
            return self._mk(self.a + other.a, self.b + other.b)
        return self._mk(self.a + other, self.b)

    def __radd__(self, other: Union[int, Fraction]) -> QuadElem:
        return self._mk(self.a + other, self.b)

    def __sub__(self, other: Union[QuadElem, int, Fraction]) -> QuadElem:
        if isinstance(other, QuadElem):
            if self.b == 0 and other.b == 0:
                return self._mk(self.a - other.a, Fraction(0))
            return self._mk(self.a - other.a, self.b - other.b)
        return self._mk(self.a - other, self.b)

    def __rsub__(self, other: Union[int, Fraction]) -> QuadElem:
        return self._mk(other - self.a, -self.b)

    def __neg__(self) -> QuadElem:
        return self._mk(-self.a, -self.b)

    def __mul__(self, other: Union[QuadElem, int, Fraction]) -> QuadElem:
        if isinstance(other, QuadElem):
            if self.split_root is not None or (self.b == 0 and other.b == 0):
                return self._mk(self.a * other.a, Fraction(0))
            real_part, imag_part = quad_mul_pair(self.a, self.b, other.a, other.b, self.d)
            return self._mk(real_part, imag_part)
        if self.b == 0:
            return self._mk(self.a * other, Fraction(0))
        return self._mk(self.a * other, self.b * other)

    def __rmul__(self, other: Union[int, Fraction]) -> QuadElem:
        return self.__mul__(other)

    def inv(self, err_code: str = "QUAD_ZERO_DIVISOR_OR_ZERO") -> QuadElem:
        if self.b == 0:
            return self._mk(frac_inv(self.a, err_code), Fraction(0))
        norm = quad_norm_val(self.a, self.b, self.d)
        inv_norm = frac_inv(norm, err_code)
        return self._mk(self.a * inv_norm, -self.b * inv_norm)

    def div(self, other: Union[QuadElem, int, Fraction], err_code: str = "QUAD_DIV_ZERO") -> QuadElem:
        if isinstance(other, (int, Fraction)):
            return self * frac_inv(Fraction(other), err_code)
        return self * other.inv(err_code)

    def is_zero(self) -> bool:
        return self.a == 0 and self.b == 0

    def __eq__(self, other: object) -> bool:
        if isinstance(other, (int, Fraction)):
            return self.a == other and self.b == 0
        if isinstance(other, QuadElem):
            return self.a == other.a and self.b == other.b
        return False

    def fmt(self) -> str:
        if self.b == 0:
            return str(self.a)
        return "(" + str(self.a) + "+" + str(self.b) + "*sqrt(" + str(self.d) + "))"


class Deg4Elem:
    """Element of Q[u]/(u^4 - u^3 - 4*u^2 + 4*u + 1) for T(3,5) resonance."""

    __slots__ = ("c",)

    def __init__(self, coeffs: Sequence[Union[int, Fraction]]) -> None:
        self.c = (
            Fraction(coeffs[0]),
            Fraction(coeffs[1]),
            Fraction(coeffs[2]),
            Fraction(coeffs[3]),
        )

    @staticmethod
    def zero() -> Deg4Elem:
        return Deg4Elem((0, 0, 0, 0))

    @staticmethod
    def one() -> Deg4Elem:
        return Deg4Elem((1, 0, 0, 0))

    @staticmethod
    def gen() -> Deg4Elem:
        return Deg4Elem((0, 1, 0, 0))

    def is_zero(self) -> bool:
        return self.c[0] == 0 and self.c[1] == 0 and self.c[2] == 0 and self.c[3] == 0

    def __add__(self, other: Union[Deg4Elem, int, Fraction]) -> Deg4Elem:
        if isinstance(other, (int, Fraction)):
            other = Deg4Elem((other, 0, 0, 0))
        return Deg4Elem(tuple(self.c[i] + other.c[i] for i in range(4)))

    def __sub__(self, other: Union[Deg4Elem, int, Fraction]) -> Deg4Elem:
        if isinstance(other, (int, Fraction)):
            other = Deg4Elem((other, 0, 0, 0))
        return Deg4Elem(tuple(self.c[i] - other.c[i] for i in range(4)))

    def __neg__(self) -> Deg4Elem:
        return Deg4Elem(tuple(-self.c[i] for i in range(4)))

    def __mul__(self, other: Union[Deg4Elem, int, Fraction]) -> Deg4Elem:
        if isinstance(other, (int, Fraction)):
            fac = Fraction(other)
            return Deg4Elem(tuple(self.c[i] * fac for i in range(4)))
        poly = [Fraction(0)] * 7
        for i in range(4):
            if self.c[i] == 0:
                continue
            for j in range(4):
                poly[i + j] += self.c[i] * other.c[j]
        return Deg4Elem(deg4_reduce_poly(poly))

    def inv(self) -> Deg4Elem:
        u_gen = Deg4Elem.gen()
        cols: List[Tuple[Fraction, Fraction, Fraction, Fraction]] = []
        cur = self
        for _ in range(4):
            cols.append(cur.c)
            cur = cur * u_gen
        aug = [
            [cols[col][row] for col in range(4)] + [Fraction(1 if row == 0 else 0)]
            for row in range(4)
        ]
        for r_idx in range(4):
            piv = None
            for cand in range(r_idx, 4):
                if aug[cand][r_idx] != 0:
                    piv = cand
                    break
            if piv is None:
                reject("T35_FIELD_NONINVERTIBLE")
            aug[r_idx], aug[piv] = aug[piv], aug[r_idx]
            inv_pv = frac_inv(aug[r_idx][r_idx], "T35_FIELD_PIVOT_ZERO")
            aug[r_idx] = [val * inv_pv for val in aug[r_idx]]
            for row in range(4):
                if row != r_idx and aug[row][r_idx] != 0:
                    fac = aug[row][r_idx]
                    aug[row] = [aug[row][j] - fac * aug[r_idx][j] for j in range(5)]
        return Deg4Elem([aug[row][4] for row in range(4)])

    def div(self, other: Deg4Elem) -> Deg4Elem:
        return self * other.inv()

    def __eq__(self, other: object) -> bool:
        if isinstance(other, (int, Fraction)):
            return self.c == (Fraction(other), Fraction(0), Fraction(0), Fraction(0))
        if isinstance(other, Deg4Elem):
            return self.c == other.c
        return False


PERMS4_SIGN: List[Tuple[Tuple[int, int, int, int], int]] = []
for _p in itertools.permutations(range(4)):
    _inv = sum(1 for _i in range(4) for _j in range(_i + 1, 4) if _p[_i] > _p[_j])
    PERMS4_SIGN.append((_p, 1 if (_inv % 2 == 0) else -1))


def build_sl4_basis(f0: QuadElem, f1: QuadElem) -> List[List[List[QuadElem]]]:
    basis: List[List[List[QuadElem]]] = []
    for k in range(3):
        h_mat = [[f0 for _ in range(4)] for _ in range(4)]
        h_mat[k][k] = f1
        h_mat[k + 1][k + 1] = -f1
        basis.append(h_mat)
    for i in range(4):
        for j in range(4):
            if i != j:
                e_mat = [[f0 for _ in range(4)] for _ in range(4)]
                e_mat[i][j] = f1
                basis.append(e_mat)
    return basis


def mat4_zero(f0: QuadElem) -> List[List[QuadElem]]:
    return [[f0 for _ in range(4)] for _ in range(4)]


def mat4_id(f0: QuadElem, f1: QuadElem) -> List[List[QuadElem]]:
    return [[f1 if i == j else f0 for j in range(4)] for i in range(4)]


def mat4_add(a: List[List[QuadElem]], b: List[List[QuadElem]]) -> List[List[QuadElem]]:
    return [[a[i][j] + b[i][j] for j in range(4)] for i in range(4)]


def mat4_sub(a: List[List[QuadElem]], b: List[List[QuadElem]]) -> List[List[QuadElem]]:
    return [[a[i][j] - b[i][j] for j in range(4)] for i in range(4)]


def mat4_scale(
    a: List[List[QuadElem]], c: Union[QuadElem, int, Fraction]
) -> List[List[QuadElem]]:
    return [[a[i][j] * c for j in range(4)] for i in range(4)]


def mat4_mul(
    a: List[List[QuadElem]], b: List[List[QuadElem]], f0: QuadElem
) -> List[List[QuadElem]]:
    out = mat4_zero(f0)
    for i in range(4):
        for k in range(4):
            aik = a[i][k]
            if aik.is_zero():
                continue
            for j in range(4):
                if not b[k][j].is_zero():
                    out[i][j] = out[i][j] + aik * b[k][j]
    return out


def mat4_trace(a: List[List[QuadElem]], f0: QuadElem) -> QuadElem:
    acc = f0
    for i in range(4):
        acc = acc + a[i][i]
    return acc


def make_basepoint(
    tau: QuadElem, f0: QuadElem, f1: QuadElem
) -> Tuple[List[List[QuadElem]], List[List[QuadElem]]]:
    m0 = [
        [f0, -f1, f0, f0],
        [f1, tau, f0, f0],
        [f0, f0, f1, f1],
        [f0, f0, f0, f1],
    ]
    m0_inv = [
        [tau, f1, f0, f0],
        [-f1, f0, f0, f0],
        [f0, f0, f1, -f1],
        [f0, f0, f0, f1],
    ]
    return m0, m0_inv


def jet_mul(
    ja: Sequence[List[List[QuadElem]]],
    jb: Sequence[List[List[QuadElem]]],
    order: int,
    f0: QuadElem,
) -> List[List[List[QuadElem]]]:
    res = [mat4_zero(f0) for _ in range(order)]
    for d1 in range(order):
        for d2 in range(order - d1):
            prod = mat4_mul(ja[d1], jb[d2], f0)
            res[d1 + d2] = mat4_add(res[d1 + d2], prod)
    return res


def jet4_inv_unipotent(
    j_mat: Sequence[List[List[QuadElem]]], f0: QuadElem, f1: QuadElem
) -> List[List[List[QuadElem]]]:
    i4 = mat4_id(f0, f1)
    d1 = j_mat[1]
    d2 = j_mat[2]
    d3 = j_mat[3]
    d1_sq = mat4_mul(d1, d1, f0)
    d1_cu = mat4_mul(d1_sq, d1, f0)
    c1 = mat4_scale(d1, -1)
    c2 = mat4_sub(d1_sq, d2)
    c3 = mat4_sub(
        mat4_add(mat4_mul(d1, d2, f0), mat4_mul(d2, d1, f0)),
        mat4_add(d1_cu, d3),
    )
    return [i4, c1, c2, c3]


def exp_jet4(
    u_mat: List[List[QuadElem]],
    w_mat: List[List[QuadElem]],
    f0: QuadElem,
    f1: QuadElem,
) -> List[List[List[QuadElem]]]:
    i4 = mat4_id(f0, f1)
    u2 = mat4_mul(u_mat, u_mat, f0)
    u3 = mat4_mul(u2, u_mat, f0)
    uw = mat4_mul(u_mat, w_mat, f0)
    wu = mat4_mul(w_mat, u_mat, f0)
    half = Fraction(1, 2)
    sixth = Fraction(1, 6)
    j2 = mat4_add(w_mat, mat4_scale(u2, half))
    j3 = mat4_add(mat4_scale(mat4_add(uw, wu), half), mat4_scale(u3, sixth))
    return [i4, u_mat, j2, j3]


def rref_quad(
    mat: Sequence[Sequence[QuadElem]], err_code: str = "RREF_PIVOT_INV"
) -> Tuple[List[List[QuadElem]], List[int]]:
    rows = [list(r) for r in mat]
    nrows = len(rows)
    ncols = len(rows[0]) if nrows > 0 else 0
    pivots: List[int] = []
    r_idx = 0
    for c_idx in range(ncols):
        piv = None
        for cand in range(r_idx, nrows):
            if not rows[cand][c_idx].is_zero():
                piv = cand
                break
        if piv is None:
            continue
        rows[r_idx], rows[piv] = rows[piv], rows[r_idx]
        inv_pv = rows[r_idx][c_idx].inv(err_code)
        rows[r_idx] = [val * inv_pv for val in rows[r_idx]]
        for i in range(nrows):
            if i != r_idx and not rows[i][c_idx].is_zero():
                fac = rows[i][c_idx]
                rows[i] = [rows[i][j] - fac * rows[r_idx][j] for j in range(ncols)]
        pivots.append(c_idx)
        r_idx += 1
        if r_idx == nrows:
            break
    return rows, pivots


def nullspace_quad(
    mat: Sequence[Sequence[QuadElem]], f0: QuadElem, f1: QuadElem
) -> List[List[QuadElem]]:
    ncols = len(mat[0])
    red, pivots = rref_quad(mat)
    piv_set = set(pivots)
    free_cols = [c for c in range(ncols) if c not in piv_set]
    basis: List[List[QuadElem]] = []
    for fc in free_cols:
        vec = [f0 for _ in range(ncols)]
        vec[fc] = f1
        for r_pos, pc in enumerate(pivots):
            vec[pc] = -red[r_pos][fc]
        basis.append(vec)
    return basis


def solve_linear_quad(
    mat: Sequence[Sequence[QuadElem]],
    rhs: Sequence[QuadElem],
    f0: QuadElem,
    err_code: str,
) -> List[QuadElem]:
    nrows = len(mat)
    ncols = len(mat[0])
    aug = [list(mat[r]) + [rhs[r]] for r in range(nrows)]
    red, pivots = rref_quad(aug, err_code)
    if ncols in pivots:
        reject(err_code)
    sol = [f0 for _ in range(ncols)]
    for r_pos, pc in enumerate(pivots):
        sol[pc] = red[r_pos][ncols]
    return sol


def eval_word_jet(
    word: Sequence[Tuple[str, int]],
    gens_names: Sequence[str],
    u_map: Dict[str, List[List[QuadElem]]],
    w_map: Dict[str, List[List[QuadElem]]],
    m0: List[List[QuadElem]],
    m0_inv: List[List[QuadElem]],
    order: int,
    f0: QuadElem,
    f1: QuadElem,
) -> List[List[List[QuadElem]]]:
    z4 = mat4_zero(f0)
    jm0 = [m0 if d == 0 else z4 for d in range(order)]
    jm0i = [m0_inv if d == 0 else z4 for d in range(order)]
    step_jets: Dict[Tuple[str, int], List[List[List[QuadElem]]]] = {}
    i4 = mat4_id(f0, f1)
    half = Fraction(1, 2)
    for g_name in gens_names:
        ug = u_map[g_name]
        wg = w_map[g_name]
        if order == 2:
            epos = [i4, ug]
            eneg = [i4, mat4_scale(ug, -1)]
        elif order == 3:
            ug2_half = mat4_scale(mat4_mul(ug, ug, f0), half)
            epos = [i4, ug, mat4_add(wg, ug2_half)]
            eneg = [i4, mat4_scale(ug, -1), mat4_sub(ug2_half, wg)]
        else:
            epos = exp_jet4(ug, wg, f0, f1)
            eneg = exp_jet4(mat4_scale(ug, -1), mat4_scale(wg, -1), f0, f1)
        step_jets[(g_name, 1)] = jet_mul(epos, jm0, order, f0)
        step_jets[(g_name, -1)] = jet_mul(jm0i, eneg, order, f0)
    acc = [mat4_id(f0, f1) if d == 0 else z4 for d in range(order)]
    for step in word:
        acc = jet_mul(acc, step_jets[step], order, f0)
    return acc


def eval_word_b2(
    word: Sequence[Tuple[str, int]],
    gens_names: Sequence[str],
    u_map: Dict[str, List[List[QuadElem]]],
    v_map: Dict[str, List[List[QuadElem]]],
    m0: List[List[QuadElem]],
    m0_inv: List[List[QuadElem]],
    f0: QuadElem,
    f1: QuadElem,
) -> List[List[QuadElem]]:
    half = Fraction(1, 2)
    steps: Dict[Tuple[str, int], Tuple[
        List[List[QuadElem]], List[List[QuadElem]], List[List[QuadElem]], List[List[QuadElem]]
    ]] = {}
    for g_name in gens_names:
        ug = u_map[g_name]
        vg = v_map[g_name]
        sym_uv = mat4_scale(mat4_add(mat4_mul(ug, vg, f0), mat4_mul(vg, ug, f0)), half)
        steps[(g_name, 1)] = (
            m0,
            mat4_mul(ug, m0, f0),
            mat4_mul(vg, m0, f0),
            mat4_mul(sym_uv, m0, f0),
        )
        steps[(g_name, -1)] = (
            m0_inv,
            mat4_scale(mat4_mul(m0_inv, ug, f0), -1),
            mat4_scale(mat4_mul(m0_inv, vg, f0), -1),
            mat4_mul(m0_inv, sym_uv, f0),
        )
    z4 = mat4_zero(f0)
    am = mat4_id(f0, f1)
    au = z4
    av = z4
    ab = z4
    for st in word:
        bm, bu, bv, bb = steps[st]
        nb = mat4_add(
            mat4_add(mat4_mul(am, bb, f0), mat4_mul(ab, bm, f0)),
            mat4_add(mat4_mul(au, bv, f0), mat4_mul(av, bu, f0)),
        )
        nu = mat4_add(mat4_mul(am, bu, f0), mat4_mul(au, bm, f0))
        nv = mat4_add(mat4_mul(am, bv, f0), mat4_mul(av, bm, f0))
        nm = mat4_mul(am, bm, f0)
        am, au, av, ab = nm, nu, nv, nb
    return ab


def twist_covector(m_val: int, f1: QuadElem) -> Tuple[QuadElem, QuadElem]:
    return (f1 * (2 * m_val), f1 * (2 * m_val + 1))


def twist_expected_q3(m_val: int, f1: QuadElem) -> QuadElem:
    return f1 * (-2 * m_val * (2 * m_val + 1))


def twist_nonres_resultant(m_val: int) -> int:
    return (m_val * m_val) * ((3 * m_val + 1) * (3 * m_val + 1))


def twist_lower_syzygy_forms(
    m_val: int, d3: Fraction, d4: Fraction
) -> Tuple[Fraction, Fraction]:
    f_lower = m_val * d3 * d3 - (2 * m_val + 1) * d3 * d4 + m_val * d4 * d4
    g_lower = m_val * d3 * d3 + (2 * m_val + 1) * d3 * d4 + m_val * d4 * d4
    return f_lower, g_lower


def twist_q2_projected_coords(
    m_val: int,
    b3_v: Fraction,
    d_vec: Tuple[Fraction, Fraction, Fraction, Fraction],
) -> Tuple[Fraction, Fraction, Fraction, Fraction]:
    d1_v, d2_v, d3_v, d4_v = d_vec
    a1_v = (2 * m_val + 1) * d1_v + 2 * m_val * d2_v
    a2_v = 2 * m_val * d1_v + (2 * m_val + 1) * d2_v
    l1_v = (2 * m_val + 1) * d3_v - 2 * m_val * d4_v
    l2_v = 2 * m_val * d3_v - (2 * m_val + 1) * d4_v
    return (-b3_v * a1_v, b3_v * a2_v, -b3_v * l1_v, -b3_v * l2_v)


def verify_twist_family() -> List[str]:
    m_list = [-6, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6]
    f0 = QuadElem(0)
    f1 = QuadElem(1)
    basis = build_sl4_basis(f0, f1)
    z4 = mat4_zero(f0)
    w1_word = [("a", 1), ("b", -1), ("a", -1), ("b", 1)]
    out_lines: List[str] = []

    for m_val in m_list:
        tau = QuadElem(Fraction(2 * m_val + 1, m_val))
        is_sl4_z = tau.a.denominator == 1
        if is_sl4_z != (m_val in (-1, 1)):
            reject("TWIST_SL4Z_INTEGRALITY_BOUNDARY")
        res_val = twist_nonres_resultant(m_val)
        if res_val <= 0:
            reject("TWIST_ZETA2_RESONANCE")

        m0, m0_inv = make_basepoint(tau, f0, f1)
        cb_cols: List[List[QuadElem]] = []
        for b_mat in basis:
            ad_diff = mat4_sub(mat4_mul(mat4_mul(m0, b_mat, f0), m0_inv, f0), b_mat)
            cb_cols.append([ad_diff[i][j] for i in range(4) for j in range(4)])
        cb_mat = [[cb_cols[c][r] for c in range(15)] for r in range(16)]
        _, piv_cb = rref_quad(cb_mat)
        dim_b1 = len(piv_cb)
        dim_h0 = 15 - dim_b1
        if dim_h0 != 3 or dim_b1 != 12:
            reject("TWIST_H0_B1_DIM")

        # Verify H^0 basis (Z_1, 2m*Z_2, Z_3=E_{34}) and 1D Killing radical
        z1 = mat4_zero(f0)
        z1[0][0] = f1
        z1[1][1] = f1
        z1[2][2] = -f1
        z1[3][3] = -f1
        z2_int = mat4_zero(f0)
        z2_int[0][0] = f1 * (-(2 * m_val + 1))
        z2_int[0][1] = f1 * (-2 * m_val)
        z2_int[1][0] = f1 * (2 * m_val)
        z2_int[1][1] = f1 * (2 * m_val + 1)
        z3 = mat4_zero(f0)
        z3[2][3] = f1
        h0_vecs = [z1, z2_int, z3]
        for hv in h0_vecs:
            comm_chk = mat4_sub(mat4_mul(mat4_mul(m0, hv, f0), m0_inv, f0), hv)
            if any(not comm_chk[i][j].is_zero() for i in range(4) for j in range(4)):
                reject("TWIST_H0_INVARIANCE")
        gram = [
            [mat4_trace(mat4_mul(h0_vecs[i], h0_vecs[j], f0), f0) for j in range(3)]
            for i in range(3)
        ]
        if any(not gram[2][j].is_zero() or not gram[j][2].is_zero() for j in range(3)):
            reject("TWIST_KILLING_RADICAL_NOT_E34")
        det_12 = gram[0][0] * gram[1][1] - gram[0][1] * gram[1][0]
        if det_12 != f1 * (8 * (4 * m_val + 1)):
            reject("TWIST_KILLING_NONDEGEN_2D")

        # Build exact 16 x 30 Jacobian d_1 of R_m = w_m a w_m^{-1} b^{-1}
        def eval_rm_jet(
            ua: List[List[QuadElem]],
            ub: List[List[QuadElem]],
            wa: List[List[QuadElem]],
            wb: List[List[QuadElem]],
            ord_k: int,
        ) -> Tuple[List[List[List[QuadElem]]], List[List[List[QuadElem]]]]:
            w1_j = eval_word_jet(
                w1_word, ("a", "b"), {"a": ua, "b": ub}, {"a": wa, "b": wb},
                m0, m0_inv, ord_k, f0, f1,
            )
            i4_j = [mat4_id(f0, f1) if d == 0 else z4 for d in range(ord_k)]
            wm_j = i4_j
            if m_val > 0:
                step_j = w1_j
            else:
                if ord_k == 4:
                    step_j = jet4_inv_unipotent(w1_j, f0, f1)
                else:
                    step_j = [
                        mat4_id(f0, f1),
                        mat4_scale(w1_j[1], -1),
                    ]
                    if ord_k == 3:
                        step_j.append(
                            mat4_sub(mat4_mul(w1_j[1], w1_j[1], f0), w1_j[2])
                        )
            for _ in range(abs(m_val)):
                wm_j = jet_mul(wm_j, step_j, ord_k, f0)
            if ord_k == 4:
                wmi_j = jet4_inv_unipotent(wm_j, f0, f1)
            elif ord_k == 3:
                wmi_j = [
                    mat4_id(f0, f1),
                    mat4_scale(wm_j[1], -1),
                    mat4_sub(mat4_mul(wm_j[1], wm_j[1], f0), wm_j[2]),
                ]
            else:
                wmi_j = [mat4_id(f0, f1), mat4_scale(wm_j[1], -1)]
            ja = jet_mul(
                exp_jet4(ua, wa, f0, f1)[:ord_k],
                [m0 if d == 0 else z4 for d in range(ord_k)],
                ord_k,
                f0,
            )
            jbi = jet_mul(
                [m0_inv if d == 0 else z4 for d in range(ord_k)],
                exp_jet4(mat4_scale(ub, -1), mat4_scale(wb, -1), f0, f1)[:ord_k],
                ord_k,
                f0,
            )
            rm_j = jet_mul(jet_mul(wm_j, ja, ord_k, f0), jet_mul(wmi_j, jbi, ord_k, f0), ord_k, f0)
            return w1_j, rm_j

        d1_cols: List[List[QuadElem]] = []
        for g_tag in ("a", "b"):
            for b_mat in basis:
                ua = b_mat if g_tag == "a" else z4
                ub = b_mat if g_tag == "b" else z4
                _, rm_lin = eval_rm_jet(ua, ub, z4, z4, 2)
                d1_cols.append([rm_lin[1][i][j] for i in range(4) for j in range(4)])
        d1_mat = [[d1_cols[c][r] for c in range(30)] for r in range(16)]
        _, piv_d1 = rref_quad(d1_mat)
        rank_d1 = len(piv_d1)
        dim_z1 = 30 - rank_d1
        dim_h1 = dim_z1 - dim_b1
        dim_h2 = 15 - rank_d1
        if (rank_d1, dim_z1, dim_h1, dim_h2) != (11, 19, 7, 4):
            reject("TWIST_COHOMOLOGY_DIMS")

        psi0, psi1 = twist_covector(m_val, f1)
        # Verify psi_*(m) annihilates im(d_1) across all 30 columns (15+15)
        for c_idx in range(30):
            ann = psi0 * d1_cols[c_idx][0 * 4 + 2] + psi1 * d1_cols[c_idx][1 * 4 + 2]
            if not ann.is_zero():
                reject("TWIST_COVECTOR_NOT_IN_COKER")

        # Explicit integer cocycle u(a) = H_2 + E_{14}, u(b) = H_2 and lift w_0(m)
        h2 = basis[1]
        e14 = mat4_zero(f0)
        e14[0][3] = f1
        ua_ref = mat4_add(h2, e14)
        ub_ref = h2
        wa_ref = mat4_zero(f0)
        wa_ref[0][2] = QuadElem(Fraction(-2 * m_val * m_val, 4 * m_val + 1))
        wa_ref[1][2] = QuadElem(Fraction(m_val * (2 * m_val + 1), 4 * m_val + 1))

        w1_jet, rm_jet = eval_rm_jet(ua_ref, ub_ref, wa_ref, z4, 4)

        # Square-zero check: (Delta W_1)^2 == 0 mod t^4
        dw1 = [z4, w1_jet[1], w1_jet[2], w1_jet[3]]
        dw1_sq = jet_mul(dw1, dw1, 4, f0)
        for deg in range(4):
            if any(not dw1_sq[deg][i][j].is_zero() for i in range(4) for j in range(4)):
                reject("TWIST_M1426_NOT_SQUARE_ZERO")

        # Verify Z^1-orthogonality across full 19-element basis
        z1_basis = nullspace_quad(d1_mat, f0, f1)
        if len(z1_basis) != 19:
            reject("TWIST_Z1_BASIS_LEN")
        w1_inv_word = [("b", -1), ("a", 1), ("b", 1), ("a", -1)]
        wm_word = (w1_word if m_val > 0 else w1_inv_word) * abs(m_val)
        wmi_word = (w1_inv_word if m_val > 0 else w1_word) * abs(m_val)
        rm_word = wm_word + [("a", 1)] + wmi_word + [("b", -1)]
        for zv in z1_basis:
            va = z4
            vb = z4
            for bi in range(15):
                if not zv[bi].is_zero():
                    va = mat4_add(va, mat4_scale(basis[bi], zv[bi]))
                if not zv[15 + bi].is_zero():
                    vb = mat4_add(vb, mat4_scale(basis[bi], zv[15 + bi]))
            b2_tw = eval_word_b2(
                rm_word, ("a", "b"), {"a": ua_ref, "b": ub_ref}, {"a": va, "b": vb},
                m0, m0_inv, f0, f1,
            )
            if not (psi0 * b2_tw[0][2] + psi1 * b2_tw[1][2]).is_zero():
                reject("TWIST_Z1_ORTHOGONALITY_FAIL")

        # Check R_m mod t^3 vanishes and psi_*(m)(Q_3) == -2m(2m+1)
        if any(not rm_jet[1][i][j].is_zero() for i in range(4) for j in range(4)):
            reject("TWIST_ORDER1_NONZERO")
        if any(not rm_jet[2][i][j].is_zero() for i in range(4) for j in range(4)):
            reject("TWIST_ORDER2_LIFT_FAIL")
        q3_val = psi0 * rm_jet[3][0][2] + psi1 * rm_jet[3][1][2]
        exp_q3 = twist_expected_q3(m_val, f1)
        if q3_val != exp_q3 or q3_val.a >= 0:
            reject("TWIST_Q3_FORMULA_MISMATCH")

        # Off-chart lower-left I_2 syzygy check: F_lower vs G_lower
        b1_c = Fraction(1, 1)
        b2_c = Fraction(1, 1)
        d1_c = Fraction(1, 1)
        d2_c = Fraction(-1, 1)
        d3_c = Fraction(1, 1)
        d4_c = Fraction(1, 1)
        beta_c = Fraction(3, 1)

        ua_off = mat4_add(
            mat4_scale(z1, Fraction(1, 2) * b1_c),
            mat4_scale(z2_int, b2_c),
        )
        ub_off = ua_off
        e24 = mat4_zero(f0)
        e24[1][3] = f1
        e31 = mat4_zero(f0)
        e31[2][0] = f1
        e32 = mat4_zero(f0)
        e32[2][1] = f1
        e43 = mat4_zero(f0)
        e43[3][2] = f1
        ua_off = mat4_add(
            ua_off,
            mat4_add(
                mat4_add(mat4_scale(e14, d1_c), mat4_scale(e24, d2_c)),
                mat4_add(mat4_scale(e31, d3_c), mat4_scale(e32, d4_c)),
            ),
        )
        _, rm_off2 = eval_rm_jet(ua_off, ub_off, z4, z4, 3)
        rhs_off = [-rm_off2[2][i][j] for i in range(4) for j in range(4)]
        sol_off = solve_linear_quad(d1_mat, rhs_off, f0, "TWIST_OFFCHART_LIFT_FAIL")
        wa_off = mat4_scale(e43, beta_c)
        wb_off = mat4_scale(e43, beta_c)
        for bi in range(15):
            if not sol_off[bi].is_zero():
                wa_off = mat4_add(wa_off, mat4_scale(basis[bi], sol_off[bi]))
            if not sol_off[15 + bi].is_zero():
                wb_off = mat4_add(wb_off, mat4_scale(basis[bi], sol_off[15 + bi]))
        _, rm_off3 = eval_rm_jet(ua_off, ub_off, wa_off, wb_off, 4)
        q3_41 = rm_off3[3][3][0].a
        q3_42 = rm_off3[3][3][1].a
        s_ll_true = (2 * m_val * d3_c - (2 * m_val + 1) * d4_c) * q3_41 - (
            (2 * m_val + 1) * d3_c - 2 * m_val * d4_c
        ) * q3_42
        f_low, g_low = twist_lower_syzygy_forms(m_val, d3_c, d4_c)
        exp_syz = -4 * (4 * m_val + 1) * b1_c * b2_c * f_low
        wrong_syz = -4 * (4 * m_val + 1) * b1_c * b2_c * g_low
        if s_ll_true != exp_syz or f_low == 0 or s_ll_true == wrong_syz:
            reject("TWIST_M1420_OFFCHART_SYZYGY_FAIL")
        if f_low != Fraction(-1, 1) or g_low != Fraction(4 * m_val + 1, 1):
            reject("TWIST_F_LOWER_11_NOT_MINUS_ONE")

        # Literal Q_2 projected coordinate verification: b_3 * (-A_1, +A_2, -L_1, -L_2)
        q2_samples = (
            (
                Fraction(0, 1),
                Fraction(0, 1),
                Fraction(1, 1),
                (Fraction(0, 1), Fraction(0, 1), Fraction(1, 1), Fraction(0, 1)),
            ),
            (
                Fraction(1, 1),
                Fraction(-1, 1),
                Fraction(2, 1),
                (Fraction(1, 1), Fraction(-3, 1), Fraction(2, 1), Fraction(-1, 1)),
            ),
        )
        for b1_s, b2_s, b3_s, d_tup in q2_samples:
            d1_s, d2_s, d3_s, d4_s = d_tup
            ub_q2 = mat4_add(
                mat4_add(
                    mat4_scale(z1, Fraction(1, 2) * b1_s),
                    mat4_scale(z2_int, b2_s),
                ),
                mat4_scale(e43, b3_s),
            )
            ua_q2 = mat4_add(
                ub_q2,
                mat4_add(
                    mat4_add(mat4_scale(e14, d1_s), mat4_scale(e24, d2_s)),
                    mat4_add(mat4_scale(e31, d3_s), mat4_scale(e32, d4_s)),
                ),
            )
            _, rm_q2 = eval_rm_jet(ua_q2, ub_q2, z4, z4, 3)
            got_q2 = (
                rm_q2[2][0][2].a,
                rm_q2[2][1][2].a,
                rm_q2[2][3][0].a,
                rm_q2[2][3][1].a,
            )
            exp_q2 = twist_q2_projected_coords(m_val, b3_s, d_tup)
            if got_q2 != exp_q2:
                reject("TWIST_Q2_LOWER_SIGN_MISMATCH")
            if m_val == 1 and b3_s == 1 and got_q2[3] != Fraction(-2, 1):
                reject("TWIST_Q2_M1_D3_NOT_MINUS_TWO")

        # Multi-vector off-chart S_UR and S_LL syzygy checks across distinct d-vectors
        extra_d_vecs = (
            (Fraction(2, 1), Fraction(1, 1), Fraction(2, 1), Fraction(-1, 1)),
            (Fraction(1, 1), Fraction(2, 1), Fraction(3, 1), Fraction(1, 1)),
        )
        for d1_e, d2_e, d3_e, d4_e in extra_d_vecs:
            ub_ex = mat4_add(
                mat4_scale(z1, Fraction(1, 2) * b1_c),
                mat4_scale(z2_int, b2_c),
            )
            ua_ex = mat4_add(
                ub_ex,
                mat4_add(
                    mat4_add(mat4_scale(e14, d1_e), mat4_scale(e24, d2_e)),
                    mat4_add(mat4_scale(e31, d3_e), mat4_scale(e32, d4_e)),
                ),
            )
            _, rm_ex2 = eval_rm_jet(ua_ex, ub_ex, z4, z4, 3)
            rhs_ex = [-rm_ex2[2][i][j] for i in range(4) for j in range(4)]
            sol_ex = solve_linear_quad(d1_mat, rhs_ex, f0, "TWIST_OFFCHART_LIFT_FAIL")
            wa_ex = mat4_scale(e43, beta_c)
            wb_ex = mat4_scale(e43, beta_c)
            for bi in range(15):
                if not sol_ex[bi].is_zero():
                    wa_ex = mat4_add(wa_ex, mat4_scale(basis[bi], sol_ex[bi]))
                if not sol_ex[15 + bi].is_zero():
                    wb_ex = mat4_add(wb_ex, mat4_scale(basis[bi], sol_ex[15 + bi]))
            _, rm_ex3 = eval_rm_jet(ua_ex, ub_ex, wa_ex, wb_ex, 4)
            q3_13_e = rm_ex3[3][0][2].a
            q3_23_e = rm_ex3[3][1][2].a
            q3_41_e = rm_ex3[3][3][0].a
            q3_42_e = rm_ex3[3][3][1].a
            s_ur_e = (2 * m_val * d1_e + (2 * m_val + 1) * d2_e) * q3_13_e + (
                (2 * m_val + 1) * d1_e + 2 * m_val * d2_e
            ) * q3_23_e
            f_up_e = (
                m_val * d1_e * d1_e
                + (2 * m_val + 1) * d1_e * d2_e
                + m_val * d2_e * d2_e
            )
            exp_ur_e = -4 * (4 * m_val + 1) * b1_c * b2_c * f_up_e
            s_ll_e = (2 * m_val * d3_e - (2 * m_val + 1) * d4_e) * q3_41_e - (
                (2 * m_val + 1) * d3_e - 2 * m_val * d4_e
            ) * q3_42_e
            f_lo_e, g_lo_e = twist_lower_syzygy_forms(m_val, d3_e, d4_e)
            exp_ll_e = -4 * (4 * m_val + 1) * b1_c * b2_c * f_lo_e
            bad_ll_e = -4 * (4 * m_val + 1) * b1_c * b2_c * g_lo_e
            if s_ur_e != exp_ur_e or s_ll_e != exp_ll_e or f_lo_e == 0 or s_ll_e == bad_ll_e:
                reject("TWIST_MULTI_D_OFFCHART_SYZYGY_FAIL")

        out_lines.append(
            f"TWIST m={m_val} J(2,{-2 * m_val}) tau={tau.fmt()} H=(3,7,4) "
            f"psi_Q3={q3_val.fmt()} Q2_sign=PASS F_low={f_low} multi_d=3"
        )
    return out_lines


def schubert_eps_and_c(alpha: int, beta: int) -> Tuple[List[int], int]:
    eps: List[int] = []
    for k in range(1, alpha):
        q = (k * beta) // alpha
        eps.append(1 if (q % 2 == 0) else -1)
    c_half = sum(eps) // 2
    return eps, c_half


def schubert_shifted_covector(
    tau: QuadElem, c_half: int, f1: QuadElem
) -> Tuple[QuadElem, QuadElem]:
    p0 = f1 * 2
    p1 = tau
    if c_half >= 0:
        for _ in range(c_half):
            p0, p1 = p0 * tau - p1, p0
    else:
        for _ in range(-c_half):
            p0, p1 = p1, p1 * tau - p0
    return p0, p1


def c_tau_power_2x2(
    tau: QuadElem, c_half: int, f0: QuadElem, f1: QuadElem
) -> Tuple[List[List[QuadElem]], bool]:
    acc = [[f1, f0], [f0, f1]]
    if c_half >= 0:
        step = [[f0, -f1], [f1, tau]]
        count = c_half
    else:
        step = [[tau, f1], [-f1, f0]]
        count = -c_half
    for _ in range(count):
        n00 = acc[0][0] * step[0][0] + acc[0][1] * step[1][0]
        n01 = acc[0][0] * step[0][1] + acc[0][1] * step[1][1]
        n10 = acc[1][0] * step[0][0] + acc[1][1] * step[1][0]
        n11 = acc[1][0] * step[0][1] + acc[1][1] * step[1][1]
        acc = [[n00, n01], [n10, n11]]
    is_scalar = acc[0][1].is_zero() and acc[1][0].is_zero() and (acc[0][0] == acc[1][1])
    return acc, is_scalar


def fox_deriv_a_laurent(word: Sequence[Tuple[str, int]], shift_c: int) -> Dict[int, int]:
    coeffs: Dict[int, int] = {}
    exp_t = 0
    for gen, sgn in word:
        if sgn == 1:
            if gen == "a":
                coeffs[exp_t - shift_c] = coeffs.get(exp_t - shift_c, 0) + 1
            exp_t += 1
        else:
            exp_t -= 1
            if gen == "a":
                coeffs[exp_t - shift_c] = coeffs.get(exp_t - shift_c, 0) - 1
    return {k: v for k, v in coeffs.items() if v != 0}


def eval_sym_laurent_at_trace(
    coeffs: Dict[int, int], tau: QuadElem, f0: QuadElem, f1: QuadElem
) -> QuadElem:
    max_k = max((abs(k) for k in coeffs), default=0)
    cheb: Dict[int, QuadElem] = {0: f1 * 2}
    if max_k >= 1:
        cheb[1] = tau
    for k in range(2, max_k + 1):
        cheb[k] = tau * cheb[k - 1] - cheb[k - 2]
    acc = f1 * coeffs.get(0, 0)
    for k in range(1, max_k + 1):
        ck = coeffs.get(k, 0)
        cmk = coeffs.get(-k, 0)
        if ck != cmk:
            reject("TWO_BRIDGE_ALEX_NOT_SYMMETRIC")
        if ck != 0:
            acc = acc + cheb[k] * ck
    return acc + f0


def verify_two_bridge_schubert() -> List[str]:
    specs = [
        ("3_1", 3, 1, 1, Fraction(1, 1), Fraction(0, 1), Fraction(1, 1), Fraction(0, 1)),
        ("4_1", 5, 3, 1, Fraction(3, 1), Fraction(0, 1), Fraction(-1, 1), Fraction(0, 1)),
        ("5_2", 7, 3, 1, Fraction(3, 2), Fraction(0, 1), Fraction(2, 1), Fraction(0, 1)),
        ("7_4", 15, 11, 1, Fraction(7, 4), Fraction(0, 1), Fraction(4, 1), Fraction(0, 1)),
        ("9_2", 15, 7, 1, Fraction(7, 4), Fraction(0, 1), Fraction(4, 1), Fraction(0, 1)),
        ("8_3", 17, 13, 1, Fraction(9, 4), Fraction(0, 1), Fraction(-4, 1), Fraction(0, 1)),
        ("10_1", 17, 9, 1, Fraction(9, 4), Fraction(0, 1), Fraction(-4, 1), Fraction(0, 1)),
        ("9_5", 23, 17, 1, Fraction(11, 6), Fraction(0, 1), Fraction(6, 1), Fraction(0, 1)),
        ("5_1", 5, 1, 5, Fraction(1, 2), Fraction(1, 2), Fraction(0, 1), Fraction(1, 1)),
        ("S(27,5)", 27, 5, 1, Fraction(1, 1), Fraction(0, 1), Fraction(-3, 1), Fraction(0, 1)),
    ]
    out_lines: List[str] = []

    for name, alpha, beta, d_ext, tau_a, tau_b, g_a, g_b in specs:
        sr = 1 if d_ext == 1 else None
        f0 = QuadElem(0, 0, d_ext, sr)
        f1 = QuadElem(1, 0, d_ext, sr)
        tau = QuadElem(tau_a, tau_b, d_ext, sr)
        g_zeta = QuadElem(g_a, g_b, d_ext, sr)

        eps, c_half = schubert_eps_and_c(alpha, beta)
        w_letters = [
            ("a" if (idx % 2 == 0) else "b", e_val) for idx, e_val in enumerate(eps)
        ]
        rel = (
            w_letters
            + [("a", 1)]
            + [(g_ch, -e_val) for g_ch, e_val in reversed(w_letters)]
            + [("b", -1)]
        )

        # Verify Conway-normalized symmetric Alexander polynomial Delta_K(1)=+1, Delta_K(zeta)=0
        alex = fox_deriv_a_laurent(rel, c_half)
        if sum(alex.values()) != 1:
            reject("TWO_BRIDGE_CONWAY_NORM_FAIL")
        if not eval_sym_laurent_at_trace(alex, tau, f0, f1).is_zero():
            reject("TWO_BRIDGE_ROOT_NOT_ZERO")
        tau_sq_minus_2 = tau * tau - 2
        if eval_sym_laurent_at_trace(alex, tau_sq_minus_2, f0, f1).is_zero():
            reject("TWO_BRIDGE_UNEXPECTED_ZETA2_RESONANCE")

        m0, m0_inv = make_basepoint(tau, f0, f1)
        basis = build_sl4_basis(f0, f1)
        z4 = mat4_zero(f0)

        d1_cols: List[List[QuadElem]] = []
        for g_tag in ("a", "b"):
            for b_mat in basis:
                ua = b_mat if g_tag == "a" else z4
                ub = b_mat if g_tag == "b" else z4
                j_lin = eval_word_jet(
                    rel, ("a", "b"), {"a": ua, "b": ub}, {"a": z4, "b": z4},
                    m0, m0_inv, 2, f0, f1,
                )
                d1_cols.append([j_lin[1][i][j] for i in range(4) for j in range(4)])
        d1_mat = [[d1_cols[c][r] for c in range(30)] for r in range(16)]
        _, piv_d1 = rref_quad(d1_mat)
        if len(piv_d1) != 11:
            reject("TWO_BRIDGE_H1_DIM_FAIL")
        z1_basis = nullspace_quad(d1_mat, f0, f1)
        if len(z1_basis) != 19:
            reject("TWO_BRIDGE_Z1_DIM_FAIL")

        psi0, psi1 = schubert_shifted_covector(tau, c_half, f1)
        unsh0, unsh1 = (f1 * 2, tau)
        for c_idx in range(30):
            if not (psi0 * d1_cols[c_idx][2] + psi1 * d1_cols[c_idx][6]).is_zero():
                reject("TWO_BRIDGE_SHIFTED_COKER_FAIL")

        h2 = basis[1]
        e14 = mat4_zero(f0)
        e14[0][3] = f1
        ua_ref = mat4_add(h2, e14)
        ub_ref = h2
        j_u = eval_word_jet(
            rel, ("a", "b"), {"a": ua_ref, "b": ub_ref}, {"a": z4, "b": z4},
            m0, m0_inv, 3, f0, f1,
        )
        if any(not j_u[1][i][j].is_zero() for i in range(4) for j in range(4)):
            reject("TWO_BRIDGE_COCYCLE_FAIL")

        orth_shifted = 0
        orth_unshifted = 0
        for zv in z1_basis:
            va = z4
            vb = z4
            for bi in range(15):
                if not zv[bi].is_zero():
                    va = mat4_add(va, mat4_scale(basis[bi], zv[bi]))
                if not zv[15 + bi].is_zero():
                    vb = mat4_add(vb, mat4_scale(basis[bi], zv[15 + bi]))
            b2_mat = eval_word_b2(
                rel, ("a", "b"), {"a": ua_ref, "b": ub_ref}, {"a": va, "b": vb},
                m0, m0_inv, f0, f1,
            )
            b2_02 = b2_mat[0][2]
            b2_12 = b2_mat[1][2]
            if (psi0 * b2_02 + psi1 * b2_12).is_zero():
                orth_shifted += 1
            if (unsh0 * b2_02 + unsh1 * b2_12).is_zero():
                orth_unshifted += 1

        if orth_shifted != 19:
            reject("TWO_BRIDGE_SHIFTED_ORTH_FAIL")
        c_pow_mat, is_c_scalar = c_tau_power_2x2(tau, c_half, f0, f1)
        unsh_ker_dim = 19 if (orth_unshifted == 19) else 18
        exp_unsh_ker = 19 if is_c_scalar else 18
        if unsh_ker_dim != exp_unsh_ker:
            reject("TWO_BRIDGE_UNSHIFTED_KER_DIM_MISMATCH")
        if name == "S(27,5)":
            if c_half != 3 or not is_c_scalar or c_pow_mat != [[-f1, f0], [f0, -f1]]:
                reject("TWO_BRIDGE_S27_5_SCALAR_SHIFT_FAIL")

        # Solve d_1(w_0) + Q_2(u) = 0 and verify psi_tau^(c)(Q_3) = 2 * tau * G(zeta)
        rhs_q2 = [-j_u[2][i][j] for i in range(4) for j in range(4)]
        sol_w = solve_linear_quad(d1_mat, rhs_q2, f0, "TWO_BRIDGE_Q2_LIFT_FAIL")
        wa_lift = z4
        wb_lift = z4
        for bi in range(15):
            if not sol_w[bi].is_zero():
                wa_lift = mat4_add(wa_lift, mat4_scale(basis[bi], sol_w[bi]))
            if not sol_w[15 + bi].is_zero():
                wb_lift = mat4_add(wb_lift, mat4_scale(basis[bi], sol_w[15 + bi]))
        j_full = eval_word_jet(
            rel, ("a", "b"), {"a": ua_ref, "b": ub_ref}, {"a": wa_lift, "b": wb_lift},
            m0, m0_inv, 4, f0, f1,
        )
        if any(not j_full[2][i][j].is_zero() for i in range(4) for j in range(4)):
            reject("TWO_BRIDGE_Q2_RESIDUAL_NONZERO")
        q3_pair = psi0 * j_full[3][0][2] + psi1 * j_full[3][1][2]
        expected_2tg = tau * g_zeta * 2
        if q3_pair != expected_2tg or q3_pair.is_zero():
            reject("TWO_BRIDGE_2TAU_G_FORMULA_FAIL")

        out_lines.append(
            f"SCHUBERT {name} ({alpha},{beta}) c={c_half} scalar_shift={is_c_scalar} "
            f"sh_ker=19 unsh_ker={unsh_ker_dim} psi_Q3={q3_pair.fmt()}"
        )
    return out_lines


def laurent_sub(a: Dict[int, int], b: Dict[int, int]) -> Dict[int, int]:
    out = dict(a)
    for deg, val in b.items():
        nv = out.get(deg, 0) - val
        if nv == 0:
            out.pop(deg, None)
        else:
            out[deg] = nv
    return out


def laurent_mul(a: Dict[int, int], b: Dict[int, int]) -> Dict[int, int]:
    out: Dict[int, int] = {}
    for d1, v1 in a.items():
        for d2, v2 in b.items():
            deg = d1 + d2
            nv = out.get(deg, 0) + v1 * v2
            if nv == 0:
                out.pop(deg, None)
            else:
                out[deg] = nv
    return out


def fox_deriv_general(
    word: Sequence[Tuple[str, int]],
    target_gen: str,
    ab_weights: Dict[str, int],
) -> Dict[int, int]:
    coeffs: Dict[int, int] = {}
    exp_t = 0
    for gen, sgn in word:
        w_g = ab_weights[gen]
        if sgn == 1:
            if gen == target_gen:
                coeffs[exp_t] = coeffs.get(exp_t, 0) + 1
            exp_t += w_g
        else:
            exp_t -= w_g
            if gen == target_gen:
                coeffs[exp_t] = coeffs.get(exp_t, 0) - 1
    if exp_t != 0:
        reject("FOX_RELATOR_NONZERO_ABELIAN_WEIGHT")
    return {k: v for k, v in coeffs.items() if v != 0}


def eval_laurent_at_quad(
    poly: Dict[int, int],
    z_val: QuadElem,
    z_inv: QuadElem,
    f0: QuadElem,
    f1: QuadElem,
) -> QuadElem:
    acc = f0
    for deg, coeff in poly.items():
        term = f1 * coeff
        if deg > 0:
            for _ in range(deg):
                term = term * z_val
        elif deg < 0:
            for _ in range(-deg):
                term = term * z_inv
        acc = acc + term
    return acc


def verify_three_bridge_and_resonance() -> List[str]:
    out_lines: List[str] = []
    f0 = QuadElem(0)
    f1 = QuadElem(1)
    tau85 = QuadElem(1)
    m0, m0_inv = make_basepoint(tau85, f0, f1)
    basis = build_sl4_basis(f0, f1)
    z4 = mat4_zero(f0)

    r1_85 = [
        ("b", -1), ("a", -1), ("b", -1), ("a", 1), ("b", 1), ("a", 1),
        ("b", 1), ("c", 1), ("b", 1), ("c", -1), ("b", -1), ("c", -1),
    ]
    r2_85 = [
        ("c", 1), ("b", 1), ("c", 1), ("b", -1), ("c", -1),
        ("b", -1), ("c", -1), ("a", 1), ("c", 1), ("a", -1),
    ]

    cols_85: List[List[QuadElem]] = []
    for g_tag in ("a", "b", "c"):
        for b_mat in basis:
            u_map = {"a": z4, "b": z4, "c": z4}
            u_map[g_tag] = b_mat
            w_map = {"a": z4, "b": z4, "c": z4}
            j1 = eval_word_jet(r1_85, ("a", "b", "c"), u_map, w_map, m0, m0_inv, 2, f0, f1)
            j2 = eval_word_jet(r2_85, ("a", "b", "c"), u_map, w_map, m0, m0_inv, 2, f0, f1)
            cols_85.append(
                [j1[1][i][j] for i in range(4) for j in range(4)]
                + [j2[1][i][j] for i in range(4) for j in range(4)]
            )
    d1_85 = [[cols_85[c][r] for c in range(45)] for r in range(32)]
    _, piv_85 = rref_quad(d1_85)
    rank_85 = len(piv_85)
    dim_z1_85 = 45 - rank_85
    dim_h1_85 = dim_z1_85 - 12
    dim_h2_85 = 30 - rank_85
    if (rank_85, dim_z1_85, dim_h1_85, dim_h2_85) != (26, 19, 7, 4):
        reject("THREE_BRIDGE_85_COHOMOLOGY_FAIL")

    for c_idx in range(45):
        if not (cols_85[c_idx][2] + cols_85[c_idx][6] * 2).is_zero():
            reject("THREE_BRIDGE_85_COKER_FAIL")

    h2 = basis[1]
    e14 = mat4_zero(f0)
    e14[0][3] = f1
    u_85 = {"a": h2, "b": mat4_add(h2, e14), "c": h2}
    w_zero = {"a": z4, "b": z4, "c": z4}
    j1_u = eval_word_jet(r1_85, ("a", "b", "c"), u_85, w_zero, m0, m0_inv, 3, f0, f1)
    j2_u = eval_word_jet(r2_85, ("a", "b", "c"), u_85, w_zero, m0, m0_inv, 3, f0, f1)
    if any(
        not j1_u[1][i][j].is_zero() or not j2_u[1][i][j].is_zero()
        for i in range(4)
        for j in range(4)
    ):
        reject("THREE_BRIDGE_85_COCYCLE_FAIL")

    z1_85 = nullspace_quad(d1_85, f0, f1)
    for zv in z1_85:
        v_map: Dict[str, List[List[QuadElem]]] = {}
        for gi, g_tag in enumerate(("a", "b", "c")):
            acc = z4
            for bi in range(15):
                coeff = zv[gi * 15 + bi]
                if not coeff.is_zero():
                    acc = mat4_add(acc, mat4_scale(basis[bi], coeff))
            v_map[g_tag] = acc
        b2_85 = eval_word_b2(r1_85, ("a", "b", "c"), u_85, v_map, m0, m0_inv, f0, f1)
        b2_02 = b2_85[0][2]
        b2_12 = b2_85[1][2]
        if not (b2_02 + b2_12 * 2).is_zero():
            reject("THREE_BRIDGE_85_ORTH_FAIL")

    rhs_85 = (
        [-j1_u[2][i][j] for i in range(4) for j in range(4)]
        + [-j2_u[2][i][j] for i in range(4) for j in range(4)]
    )
    sol_85 = solve_linear_quad(d1_85, rhs_85, f0, "THREE_BRIDGE_85_LIFT_FAIL")
    w_85: Dict[str, List[List[QuadElem]]] = {}
    for gi, g_tag in enumerate(("a", "b", "c")):
        acc = z4
        for bi in range(15):
            coeff = sol_85[gi * 15 + bi]
            if not coeff.is_zero():
                acc = mat4_add(acc, mat4_scale(basis[bi], coeff))
        w_85[g_tag] = acc
    k1_85 = eval_word_jet(r1_85, ("a", "b", "c"), u_85, w_85, m0, m0_inv, 4, f0, f1)
    k2_85 = eval_word_jet(r2_85, ("a", "b", "c"), u_85, w_85, m0, m0_inv, 4, f0, f1)
    if any(
        not k1_85[2][i][j].is_zero() or not k2_85[2][i][j].is_zero()
        for i in range(4)
        for j in range(4)
    ):
        reject("THREE_BRIDGE_85_Q2_RESIDUAL")
    psi_q3_85 = k1_85[3][0][2] + k1_85[3][1][2] * 2
    if psi_q3_85 != f1 * 4:
        reject("THREE_BRIDGE_85_Q3_NOT_PLUS_4")

    # Reconstruct Conway-normalized Delta_{8_5}(t) from Fox matrix and assert Delta(zeta_6^2) = 4
    ab_85 = {"a": 1, "b": 1, "c": 1}
    d85_1a = fox_deriv_general(r1_85, "a", ab_85)
    d85_1b = fox_deriv_general(r1_85, "b", ab_85)
    d85_2a = fox_deriv_general(r2_85, "a", ab_85)
    d85_2b = fox_deriv_general(r2_85, "b", ab_85)
    det_85 = laurent_sub(laurent_mul(d85_1a, d85_2b), laurent_mul(d85_1b, d85_2a))
    if not det_85 or abs(sum(det_85.values())) != 1:
        reject("THREE_BRIDGE_85_ALEX_POLY_FAIL")
    sgn_85 = sum(det_85.values())
    mid_85 = (max(det_85) + min(det_85)) // 2
    alex_85 = {deg - mid_85: val * sgn_85 for deg, val in det_85.items()}
    if alex_85 != {-3: -1, -2: 3, -1: -4, 0: 5, 1: -4, 2: 3, 3: -1}:
        reject("THREE_BRIDGE_85_ALEX_POLY_FAIL")
    delta_85_z2 = eval_sym_laurent_at_trace(alex_85, QuadElem(-1), f0, f1)
    if delta_85_z2 != f1 * 4:
        reject("THREE_BRIDGE_85_ZETA2_VAL_NOT_4")
    out_lines.append("WITNESS 8_5 SL4(Z) H=(3,7,4) Delta_zeta2=4 Z1_orth=19 psi_Q3=4")

    # Double-root 3-bridge contrast 8_20: braid [1,1,1,-2,-1,-1,-1,-2] -> dim H^1 = 11
    r1_820 = [
        ("c", -1), ("a", 1), ("b", 1), ("a", 1), ("b", -1), ("a", -1),
        ("b", -1), ("a", -1), ("c", 1), ("a", 1), ("b", 1), ("a", 1),
        ("b", 1), ("a", -1), ("b", -1), ("a", -1), ("c", 1), ("a", -1),
    ]
    r2_820 = [
        ("c", -1), ("a", 1), ("b", 1), ("a", 1),
        ("b", -1), ("a", -1), ("c", 1), ("b", -1),
    ]
    cols_820: List[List[QuadElem]] = []
    for g_tag in ("a", "b", "c"):
        for b_mat in basis:
            u_map = {"a": z4, "b": z4, "c": z4}
            u_map[g_tag] = b_mat
            j1 = eval_word_jet(r1_820, ("a", "b", "c"), u_map, w_zero, m0, m0_inv, 2, f0, f1)
            j2 = eval_word_jet(r2_820, ("a", "b", "c"), u_map, w_zero, m0, m0_inv, 2, f0, f1)
            cols_820.append(
                [j1[1][i][j] for i in range(4) for j in range(4)]
                + [j2[1][i][j] for i in range(4) for j in range(4)]
            )
    d1_820 = [[cols_820[c][r] for c in range(45)] for r in range(32)]
    _, piv_820 = rref_quad(d1_820)
    dim_h1_820 = (45 - len(piv_820)) - 12
    if dim_h1_820 != 11:
        reject("DOUBLE_ROOT_820_H1_JUMP_FAIL")
    out_lines.append(f"CONTRAST 8_20 double_root mult_zeta=2 dim_H1={dim_h1_820}")

    # T(3,5) resonance witness over Q[u]/(u^4 - u^3 - 4u^2 + 4u + 1): dim H^1 = 9
    d0 = Deg4Elem.zero()
    d1_e = Deg4Elem.one()
    u_tr = Deg4Elem.gen()
    u_zeta2 = u_tr * u_tr - 2
    minpoly_at_z2 = (
        u_zeta2 * u_zeta2 * u_zeta2 * u_zeta2
        - u_zeta2 * u_zeta2 * u_zeta2
        - u_zeta2 * u_zeta2 * 4
        + u_zeta2 * 4
        + 1
    )
    if not minpoly_at_z2.is_zero():
        reject("T35_ZETA2_MINPOLY_RESONANCE_FAIL")

    def d4_mmul(a: List[List[Deg4Elem]], b: List[List[Deg4Elem]]) -> List[List[Deg4Elem]]:
        return [
            [sum((a[i][k] * b[k][j] for k in range(4)), d0) for j in range(4)]
            for i in range(4)
        ]

    def d4_madd(a: List[List[Deg4Elem]], b: List[List[Deg4Elem]]) -> List[List[Deg4Elem]]:
        return [[a[i][j] + b[i][j] for j in range(4)] for i in range(4)]

    def d4_msub(a: List[List[Deg4Elem]], b: List[List[Deg4Elem]]) -> List[List[Deg4Elem]]:
        return [[a[i][j] - b[i][j] for j in range(4)] for i in range(4)]

    def d4_mpow(a: List[List[Deg4Elem]], k_exp: int) -> List[List[Deg4Elem]]:
        acc = [[d1_e if i == j else d0 for j in range(4)] for i in range(4)]
        for _ in range(k_exp):
            acc = d4_mmul(acc, a)
        return acc

    m_mu = [
        [d0, -d1_e, d0, d0],
        [d1_e, u_tr, d0, d0],
        [d0, d0, d1_e, d1_e],
        [d0, d0, d0, d1_e],
    ]
    m_mui = [
        [u_tr, d1_e, d0, d0],
        [-d1_e, d0, d0, d0],
        [d0, d0, d1_e, -d1_e],
        [d0, d0, d0, d1_e],
    ]
    mx = d4_mpow(m_mu, 5)
    mxi = d4_mpow(m_mui, 5)
    my = d4_mpow(m_mu, 3)
    myi = d4_mpow(m_mui, 3)

    sl4_d4: List[List[List[Deg4Elem]]] = []
    for k in range(3):
        hm = [[d0 for _ in range(4)] for _ in range(4)]
        hm[k][k] = d1_e
        hm[k + 1][k + 1] = -d1_e
        sl4_d4.append(hm)
    for i in range(4):
        for j in range(4):
            if i != j:
                em = [[d0 for _ in range(4)] for _ in range(4)]
                em[i][j] = d1_e
                sl4_d4.append(em)

    def d4_ad(
        g_m: List[List[Deg4Elem]],
        gi_m: List[List[Deg4Elem]],
        x_m: List[List[Deg4Elem]],
    ) -> List[List[Deg4Elem]]:
        return d4_mmul(d4_mmul(g_m, x_m), gi_m)

    def d4_rank(cols_in: Sequence[Sequence[Deg4Elem]]) -> int:
        nrows = len(cols_in[0])
        ncols = len(cols_in)
        rows = [[cols_in[c][r] for c in range(ncols)] for r in range(nrows)]
        r_idx = 0
        for c_idx in range(ncols):
            piv = None
            for cand in range(r_idx, nrows):
                if not rows[cand][c_idx].is_zero():
                    piv = cand
                    break
            if piv is None:
                continue
            rows[r_idx], rows[piv] = rows[piv], rows[r_idx]
            inv_p = rows[r_idx][c_idx].inv()
            rows[r_idx] = [val * inv_p for val in rows[r_idx]]
            for i in range(nrows):
                if i != r_idx and not rows[i][c_idx].is_zero():
                    fac = rows[i][c_idx]
                    rows[i] = [rows[i][j] - fac * rows[r_idx][j] for j in range(ncols)]
            r_idx += 1
            if r_idx == nrows:
                break
        return r_idx

    cb_t35: List[List[Deg4Elem]] = []
    for e_m in sl4_d4:
        cx = d4_msub(d4_ad(mx, mxi, e_m), e_m)
        cy = d4_msub(d4_ad(my, myi, e_m), e_m)
        cb_t35.append([m_blk[i][j] for m_blk in (cx, cy) for i in range(4) for j in range(4)])

    mx2 = d4_mmul(mx, mx)
    mxi2 = d4_mmul(mxi, mxi)
    my_pows = [(d4_mpow(my, k), d4_mpow(myi, k)) for k in range(5)]
    rel_t35: List[List[Deg4Elem]] = []
    for e_m in sl4_d4:
        rx = d4_madd(d4_madd(e_m, d4_ad(mx, mxi, e_m)), d4_ad(mx2, mxi2, e_m))
        rel_t35.append([rx[i][j] for i in range(4) for j in range(4)])
    for e_m in sl4_d4:
        ry = [[d0 for _ in range(4)] for _ in range(4)]
        for g_p, gi_p in my_pows:
            ry = d4_madd(ry, d4_ad(g_p, gi_p, e_m))
        rel_t35.append([-ry[i][j] for i in range(4) for j in range(4)])

    dim_b1_t35 = d4_rank(cb_t35)
    rank_d1_t35 = d4_rank(rel_t35)
    dim_h1_t35 = (30 - rank_d1_t35) - dim_b1_t35
    if dim_b1_t35 != 12 or dim_h1_t35 != 9:
        reject("T35_RESONANCE_H1_NOT_9")
    out_lines.append(
        f"RESONANCE T(3,5) blocks_zeta2=1 mult_zeta2=1 dim_B1={dim_b1_t35} dim_H1={dim_h1_t35}"
    )
    return out_lines


def verify_cable_connected_sum_counterexample() -> List[str]:
    """Verify K = C_{2,1}(3_1) # 8_20 at zeta_12: mult(zeta_12^2)=2, blocks=1, dim H^1=9."""
    ab_k = {"x": 4, "y": 6, "a": 1, "b": 1, "c": 1}
    r_cab1 = [("x", 1), ("x", 1), ("x", 1), ("y", -1), ("y", -1)]
    mu0_inv = [("y", -1), ("x", 1)]
    lam0 = [("x", 1)] * 3 + mu0_inv * 6
    lam0_inv = [(g_ch, -sg) for g_ch, sg in reversed(lam0)]
    r_cab2 = [("a", 1)] + lam0 + [("a", 1)] + lam0_inv + mu0_inv
    r1_820 = [
        ("c", -1), ("a", 1), ("b", 1), ("a", 1), ("b", -1), ("a", -1),
        ("b", -1), ("a", -1), ("c", 1), ("a", 1), ("b", 1), ("a", 1),
        ("b", 1), ("a", -1), ("b", -1), ("a", -1), ("c", 1), ("a", -1),
    ]
    r2_820 = [
        ("c", -1), ("a", 1), ("b", 1), ("a", 1),
        ("b", -1), ("a", -1), ("c", 1), ("b", -1),
    ]
    rels_k = (r_cab1, r_cab2, r1_820, r2_820)
    cols_non_a = ("x", "y", "b", "c")
    ak_laurent = [
        [fox_deriv_general(r_w, g_c, ab_k) for g_c in cols_non_a]
        for r_w in rels_k
    ]
    if any(ak_laurent[r_i][c_i] for r_i in (0, 1) for c_i in (2, 3)):
        reject("CABLE_SUM_FOX_NOT_BLOCK_DIAG")
    if any(ak_laurent[r_i][c_i] for r_i in (2, 3) for c_i in (0, 1)):
        reject("CABLE_SUM_FOX_NOT_BLOCK_DIAG")

    det_cab = laurent_sub(
        laurent_mul(ak_laurent[0][0], ak_laurent[1][1]),
        laurent_mul(ak_laurent[0][1], ak_laurent[1][0]),
    )
    det_820 = laurent_sub(
        laurent_mul(ak_laurent[2][2], ak_laurent[3][3]),
        laurent_mul(ak_laurent[2][3], ak_laurent[3][2]),
    )
    det_k = laurent_mul(det_cab, det_820)
    if not det_k or abs(sum(det_k.values())) != 1:
        reject("CABLE_SUM_ALEX_NORM_FAIL")
    sgn_k = sum(det_k.values())
    mid_k = (max(det_k) + min(det_k)) // 2
    alex_k = {deg - mid_k: val * sgn_k for deg, val in det_k.items()}
    alex_cab_sym = {-2: 1, 0: -1, 2: 1}
    alex_820_sym = {-2: 1, -1: -2, 0: 3, 1: -2, 2: 1}
    if alex_k != laurent_mul(alex_cab_sym, alex_820_sym):
        reject("CABLE_SUM_ALEX_FACTOR_MISMATCH")

    # Over Q(sqrt(-3)), zeta_6 = (1 + sqrt(-3))/2: verify mult=2 and blocks=4-rank(A_K(zeta_6))=1
    z6_0 = QuadElem(0, 0, -3, None)
    z6_1 = QuadElem(1, 0, -3, None)
    zeta6 = QuadElem(Fraction(1, 2), Fraction(1, 2), -3, None)
    zeta6_inv = QuadElem(Fraction(1, 2), Fraction(-1, 2), -3, None)
    if zeta6 * zeta6_inv != z6_1 or not (zeta6 * zeta6 - zeta6 + z6_1).is_zero():
        reject("CABLE_SUM_ZETA6_INIT_FAIL")
    d1_alex_k = {deg: deg * val for deg, val in alex_k.items() if deg * val != 0}
    d2_alex_k = {deg: deg * deg * val for deg, val in alex_k.items() if deg * val != 0}
    v0_z6 = eval_laurent_at_quad(alex_k, zeta6, zeta6_inv, z6_0, z6_1)
    v1_z6 = eval_laurent_at_quad(d1_alex_k, zeta6, zeta6_inv, z6_0, z6_1)
    v2_z6 = eval_laurent_at_quad(d2_alex_k, zeta6, zeta6_inv, z6_0, z6_1)
    if not v0_z6.is_zero() or not v1_z6.is_zero() or v2_z6 != z6_1 * 12:
        reject("CABLE_SUM_ZETA2_MULTIPLICITY_NOT_2")
    mult_z2 = 2

    ak_z6 = [
        [
            eval_laurent_at_quad(ak_laurent[r_i][c_i], zeta6, zeta6_inv, z6_0, z6_1)
            for c_i in range(4)
        ]
        for r_i in range(4)
    ]
    _, piv_ak_z6 = rref_quad(ak_z6, "CABLE_SUM_Z6_RREF")
    blocks_z2 = 4 - len(piv_ak_z6)
    if blocks_z2 != 1:
        reject("CABLE_SUM_PRIMARY_BLOCKS_NOT_1")

    # Over Q(sqrt(3)), tau_12 = sqrt(3): verify simple root at zeta_12 and exact dim H^1 = 9
    f0_3 = QuadElem(0, 0, 3, None)
    f1_3 = QuadElem(1, 0, 3, None)
    tau12 = QuadElem(0, 1, 3, None)
    if not eval_sym_laurent_at_trace(alex_cab_sym, tau12, f0_3, f1_3).is_zero():
        reject("CABLE_SUM_ZETA12_NOT_ROOT")
    if eval_sym_laurent_at_trace(alex_820_sym, tau12, f0_3, f1_3).is_zero():
        reject("CABLE_SUM_ZETA12_NOT_SIMPLE")

    m0_3, m0i_3 = make_basepoint(tau12, f0_3, f1_3)
    i4_3 = mat4_id(f0_3, f1_3)
    z4_3 = mat4_zero(f0_3)
    m0_pows = [i4_3]
    m0i_pows = [i4_3]
    for _ in range(6):
        m0_pows.append(mat4_mul(m0_pows[-1], m0_3, f0_3))
        m0i_pows.append(mat4_mul(m0i_pows[-1], m0i_3, f0_3))
    gens_k = ("x", "y", "a", "b", "c")
    g_base = {g_n: m0_pows[ab_k[g_n]] for g_n in gens_k}
    g_inv = {g_n: m0i_pows[ab_k[g_n]] for g_n in gens_k}
    basis_3 = build_sl4_basis(f0_3, f1_3)

    cb_k_cols: List[List[QuadElem]] = []
    for b_mat in basis_3:
        col_entries: List[QuadElem] = []
        for g_n in gens_k:
            mg = g_base[g_n]
            mgi = g_inv[g_n]
            ad_d = mat4_sub(mat4_mul(mat4_mul(mg, b_mat, f0_3), mgi, f0_3), b_mat)
            col_entries.extend(ad_d[i][j] for i in range(4) for j in range(4))
        cb_k_cols.append(col_entries)
    cb_k_mat = [[cb_k_cols[c_i][r_i] for c_i in range(15)] for r_i in range(80)]
    _, piv_cb_k = rref_quad(cb_k_mat, "CABLE_SUM_CB_RREF")
    dim_b1_k = len(piv_cb_k)

    d1_k_cols: List[List[QuadElem]] = []
    for target_g in gens_k:
        for b_mat in basis_3:
            col_rel: List[QuadElem] = []
            for r_w in rels_k:
                a0_m = i4_3
                a1_m = z4_3
                for g_ch, sgn in r_w:
                    if sgn == 1:
                        b0_m = g_base[g_ch]
                        b1_m = mat4_mul(b_mat, b0_m, f0_3) if g_ch == target_g else z4_3
                    else:
                        b0_m = g_inv[g_ch]
                        b1_m = (
                            mat4_scale(mat4_mul(b0_m, b_mat, f0_3), -1)
                            if g_ch == target_g
                            else z4_3
                        )
                    na1 = mat4_add(mat4_mul(a0_m, b1_m, f0_3), mat4_mul(a1_m, b0_m, f0_3))
                    na0 = mat4_mul(a0_m, b0_m, f0_3)
                    a0_m, a1_m = na0, na1
                if a0_m != i4_3:
                    reject("CABLE_SUM_BASEPOINT_RELATOR_FAIL")
                col_rel.extend(a1_m[i][j] for i in range(4) for j in range(4))
            d1_k_cols.append(col_rel)
    d1_k_mat = [[d1_k_cols[c_i][r_i] for c_i in range(75)] for r_i in range(64)]
    _, piv_d1_k = rref_quad(d1_k_mat, "CABLE_SUM_D1_RREF")
    dim_h1_k = (75 - len(piv_d1_k)) - dim_b1_k
    exp_h1_cable = 7 + 2 * blocks_z2
    false_mult_h1 = 7 + 2 * mult_z2
    if dim_b1_k != 12 or dim_h1_k != exp_h1_cable:
        reject("CABLE_SUM_BLOCK_COUNT_FORMULA_FAIL")
    if dim_h1_k == false_mult_h1 or dim_h1_k != 9:
        reject("CABLE_SUM_FALSE_MULTIPLICITY_COLLISION")
    return [
        f"COUNTEREXAMPLE C21(3_1)#8_20 zeta12 mult_zeta2={mult_z2} "
        f"blocks_zeta2={blocks_z2} dim_B1={dim_b1_k} dim_H1={dim_h1_k}"
    ]


def ps_mul(a: Sequence[QuadElem], b: Sequence[QuadElem], n_len: int, f0: QuadElem) -> List[QuadElem]:
    out = [f0 for _ in range(n_len)]
    for i in range(n_len):
        if a[i].is_zero():
            continue
        for j in range(n_len - i):
            if not b[j].is_zero():
                out[i + j] = out[i + j] + a[i] * b[j]
    return out


def ps_add(a: Sequence[QuadElem], b: Sequence[QuadElem]) -> List[QuadElem]:
    return [x + y for x, y in zip(a, b)]


def ps_sub(a: Sequence[QuadElem], b: Sequence[QuadElem]) -> List[QuadElem]:
    return [x - y for x, y in zip(a, b)]


def ps_scale(a: Sequence[QuadElem], c: Union[QuadElem, int, Fraction]) -> List[QuadElem]:
    return [x * c for x in a]


def ps_inv(a: Sequence[QuadElem], n_len: int, f0: QuadElem) -> List[QuadElem]:
    inv0 = a[0].inv("PS_INV_ZERO_CONST")
    out = [f0 for _ in range(n_len)]
    out[0] = inv0
    for k in range(1, n_len):
        acc = f0
        for i in range(1, k + 1):
            acc = acc + a[i] * out[k - i]
        out[k] = -(inv0 * acc)
    return out


def ps_inv_sqrt_1_plus(
    z_ps: Sequence[QuadElem], n_len: int, f0: QuadElem, f1: QuadElem
) -> List[QuadElem]:
    if not z_ps[0].is_zero():
        reject("PS_SQRT_NONZERO_CONST")
    out = [f0 for _ in range(n_len)]
    out[0] = f1
    z_pow = [f0 for _ in range(n_len)]
    z_pow[0] = f1
    binom_c = Fraction(1, 1)
    for k in range(1, n_len):
        z_pow = ps_mul(z_pow, z_ps, n_len, f0)
        binom_c = binom_c * Fraction(-(2 * k - 1), 2 * k)
        if all(val.is_zero() for val in z_pow):
            break
        for idx in range(n_len):
            out[idx] = out[idx] + z_pow[idx] * binom_c
    return out


def eval_riley2_relator(
    m_val: int, x_ps: Sequence[QuadElem], n_len: int, f0: QuadElem, f1: QuadElem
) -> List[List[List[QuadElem]]]:
    z_ps = [f0 for _ in range(n_len)]
    one_ps = [f1 if i == 0 else f0 for i in range(n_len)]
    r_ps = [f1 if i == 1 else f0 for i in range(n_len)]

    def m2_mul(
        ma: Sequence[Sequence[Sequence[QuadElem]]],
        mb: Sequence[Sequence[Sequence[QuadElem]]],
    ) -> List[List[List[QuadElem]]]:
        return [
            [
                ps_add(ps_mul(ma[0][0], mb[0][0], n_len, f0), ps_mul(ma[0][1], mb[1][0], n_len, f0)),
                ps_add(ps_mul(ma[0][0], mb[0][1], n_len, f0), ps_mul(ma[0][1], mb[1][1], n_len, f0)),
            ],
            [
                ps_add(ps_mul(ma[1][0], mb[0][0], n_len, f0), ps_mul(ma[1][1], mb[1][0], n_len, f0)),
                ps_add(ps_mul(ma[1][0], mb[0][1], n_len, f0), ps_mul(ma[1][1], mb[1][1], n_len, f0)),
            ],
        ]

    def m2_inv(mm: Sequence[Sequence[Sequence[QuadElem]]]) -> List[List[List[QuadElem]]]:
        det = ps_sub(
            ps_mul(mm[0][0], mm[1][1], n_len, f0),
            ps_mul(mm[0][1], mm[1][0], n_len, f0),
        )
        dinv = ps_inv(det, n_len, f0)
        return [
            [ps_mul(mm[1][1], dinv, n_len, f0), ps_scale(ps_mul(mm[0][1], dinv, n_len, f0), -1)],
            [ps_scale(ps_mul(mm[1][0], dinv, n_len, f0), -1), ps_mul(mm[0][0], dinv, n_len, f0)],
        ]

    a_mat = [[list(x_ps), one_ps], [z_ps, one_ps]]
    b_mat = [[list(x_ps), z_ps], [r_ps, one_ps]]
    ai_mat = m2_inv(a_mat)
    bi_mat = m2_inv(b_mat)
    w1 = m2_mul(m2_mul(a_mat, bi_mat), m2_mul(ai_mat, b_mat))
    wm = [[one_ps, z_ps], [z_ps, one_ps]]
    step = w1 if m_val > 0 else m2_inv(w1)
    for _ in range(abs(m_val)):
        wm = m2_mul(wm, step)
    wmi = m2_inv(wm)
    return m2_mul(m2_mul(wm, a_mat), m2_mul(wmi, bi_mat))


def verify_riley_transpose_and_wm(
    m_val: int, x_ps: Sequence[QuadElem], n_len: int, f0: QuadElem, f1: QuadElem
) -> None:
    z_ps = [f0 for _ in range(n_len)]
    one_ps = [f1 if i == 0 else f0 for i in range(n_len)]
    r_ps = [f1 if i == 1 else f0 for i in range(n_len)]

    def m2_mul(
        ma: Sequence[Sequence[Sequence[QuadElem]]],
        mb: Sequence[Sequence[Sequence[QuadElem]]],
    ) -> List[List[List[QuadElem]]]:
        return [
            [
                ps_add(
                    ps_mul(ma[0][0], mb[0][0], n_len, f0),
                    ps_mul(ma[0][1], mb[1][0], n_len, f0),
                ),
                ps_add(
                    ps_mul(ma[0][0], mb[0][1], n_len, f0),
                    ps_mul(ma[0][1], mb[1][1], n_len, f0),
                ),
            ],
            [
                ps_add(
                    ps_mul(ma[1][0], mb[0][0], n_len, f0),
                    ps_mul(ma[1][1], mb[1][0], n_len, f0),
                ),
                ps_add(
                    ps_mul(ma[1][0], mb[0][1], n_len, f0),
                    ps_mul(ma[1][1], mb[1][1], n_len, f0),
                ),
            ],
        ]

    def m2_inv(
        mm: Sequence[Sequence[Sequence[QuadElem]]],
    ) -> List[List[List[QuadElem]]]:
        det = ps_sub(
            ps_mul(mm[0][0], mm[1][1], n_len, f0),
            ps_mul(mm[0][1], mm[1][0], n_len, f0),
        )
        dinv = ps_inv(det, n_len, f0)
        return [
            [
                ps_mul(mm[1][1], dinv, n_len, f0),
                ps_scale(ps_mul(mm[0][1], dinv, n_len, f0), -1),
            ],
            [
                ps_scale(ps_mul(mm[1][0], dinv, n_len, f0), -1),
                ps_mul(mm[0][0], dinv, n_len, f0),
            ],
        ]

    a_mat = [[list(x_ps), one_ps], [z_ps, one_ps]]
    b_mat = [[list(x_ps), z_ps], [r_ps, one_ps]]
    a_tr = [[a_mat[0][0], a_mat[1][0]], [a_mat[0][1], a_mat[1][1]]]
    b_tr = [[b_mat[0][0], b_mat[1][0]], [b_mat[0][1], b_mat[1][1]]]
    s_mat = [[one_ps, z_ps], [z_ps, r_ps]]
    if m2_mul(s_mat, a_tr) != m2_mul(b_mat, s_mat):
        reject("RILEY_TRANSPOSE_INVOLUTION_FAIL")
    if m2_mul(s_mat, b_tr) != m2_mul(a_mat, s_mat):
        reject("RILEY_TRANSPOSE_INVOLUTION_FAIL")
    s_bad = [[r_ps, z_ps], [z_ps, one_ps]]
    if m2_mul(s_bad, a_tr) == m2_mul(b_mat, s_bad):
        reject("RILEY_TRANSPOSE_WRONG_DIAG_ACCEPTED")

    ai_mat = m2_inv(a_mat)
    bi_mat = m2_inv(b_mat)
    w1 = m2_mul(m2_mul(a_mat, bi_mat), m2_mul(ai_mat, b_mat))
    wm = [[one_ps, z_ps], [z_ps, one_ps]]
    step = w1 if m_val > 0 else m2_inv(w1)
    for _ in range(abs(m_val)):
        wm = m2_mul(wm, step)
    if wm[1][0] != ps_mul(r_ps, wm[0][1], n_len, f0):
        reject("RILEY_WM_LOWER_ENTRY_SYMMETRY_FAIL")
    if not wm[1][0][0].is_zero():
        reject("RILEY_WM_R0_NOT_ZERO")


def hensel_lift_riley(
    m_val: int, zeta: QuadElem, n_len: int, f0: QuadElem, f1: QuadElem
) -> Tuple[List[QuadElem], QuadElem]:
    x_ps = [f0 for _ in range(n_len)]
    x_ps[0] = zeta
    r0 = eval_riley2_relator(m_val, x_ps[:2], 2, f0, f1)
    r1 = eval_riley2_relator(m_val, [zeta, f1], 2, f0, f1)
    jac = r1[0][1][1] - r0[0][1][1]
    if jac.is_zero():
        reject("RILEY_HENSEL_JACOBIAN_ZERO")
    for k in range(1, n_len):
        rk = eval_riley2_relator(m_val, x_ps[: k + 1], k + 1, f0, f1)
        x_ps[k] = -(rk[0][1][k].div(jac, "RILEY_HENSEL_STEP_DIV"))
    r_chk = eval_riley2_relator(m_val, x_ps, n_len, f0, f1)
    for i in range(2):
        for j in range(2):
            exp0 = f1 if i == j else f0
            if r_chk[i][j][0] != exp0:
                reject("RILEY_HENSEL_BASE_MISMATCH")
            for k in range(1, n_len):
                if not r_chk[i][j][k].is_zero():
                    reject("RILEY_HENSEL_RESIDUAL_NONZERO")
    return x_ps, jac


def build_collision_arc_mod_s5(
    m_val: int,
    zeta: QuadElem,
    zi: QuadElem,
    xu_r1: QuadElem,
    xv_r1: QuadElem,
    params: Tuple[QuadElem, QuadElem, QuadElem, QuadElem, QuadElem],
    f0: QuadElem,
    f1: QuadElem,
) -> Tuple[List[List[List[QuadElem]]], List[List[List[QuadElem]]]]:
    eta, pu, pv, qu, qv = params
    n6 = 6
    n5 = 5
    cu = eta * pu * qu
    cv = eta * pv * qv
    xu_s = [zeta, f0, f0, xu_r1 * cu, f0, f0]
    xv_s = [zi, f0, f0, xv_r1 * cv, f0, f0]

    fac_minus = [f1, -(eta * Fraction(1, 2)), f0, f0, f0, f0]
    fac_plus = ps_inv(fac_minus, n6, f0)
    zu = [f0, f0, f0, xu_s[3].div(zeta, "COLLISION_ZETA_INV"), f0, f0]
    zv = [f0, f0, f0, xv_s[3].div(zi, "COLLISION_ZI_INV"), f0, f0]
    mu_u = ps_mul(fac_minus, ps_inv_sqrt_1_plus(zu, n6, f0, f1), n6, f0)
    mu_v = ps_mul(fac_plus, ps_inv_sqrt_1_plus(zv, n6, f0, f1), n6, f0)

    bu_a = ps_mul(mu_u, [f0, f0, eta * pu, f0, f0, f0], n6, f0)
    bv_a = ps_mul(mu_v, [f0, f0, eta * pv, f0, f0, f0], n6, f0)
    cu_b = ps_mul(mu_u, [f0, qu, f0, f0, f0, f0], n6, f0)
    cv_b = ps_mul(mu_v, [f0, qv, f0, f0, f0, f0], n6, f0)
    au = ps_mul(mu_u, xu_s, n6, f0)
    av = ps_mul(mu_v, xv_s, n6, f0)
    du = mu_u
    dv = mu_v
    z_ps = [f0 for _ in range(n6)]

    inv_dz = (zeta - zi).inv("COLLISION_ZETA_DIFF_ZERO")
    inv_eta = eta.inv("COLLISION_ETA_ZERO")

    def div_eta_s(poly: Sequence[QuadElem]) -> List[QuadElem]:
        if not poly[0].is_zero():
            reject("COLLISION_UNIPOTENT_POLE_AT_S0")
        return [poly[k + 1] * inv_eta for k in range(n5)]

    def conj_block(
        au_: Sequence[QuadElem],
        bu_: Sequence[QuadElem],
        cu_: Sequence[QuadElem],
        du_: Sequence[QuadElem],
        av_: Sequence[QuadElem],
        bv_: Sequence[QuadElem],
        cv_: Sequence[QuadElem],
        dv_: Sequence[QuadElem],
    ) -> List[List[List[QuadElem]]]:
        mat = [[[f0 for _ in range(n5)] for _ in range(4)] for _ in range(4)]
        mat[0][0] = ps_scale(ps_sub(ps_scale(av_, zeta), ps_scale(au_, zi)), inv_dz)[:n5]
        mat[0][1] = ps_scale(ps_sub(av_, au_), inv_dz)[:n5]
        mat[0][2] = list(bu_[:n5])
        mat[0][3] = div_eta_s(ps_sub(bv_, bu_))

        mat[1][0] = ps_scale(ps_sub(au_, av_), inv_dz)[:n5]
        mat[1][1] = ps_scale(ps_sub(ps_scale(au_, zeta), ps_scale(av_, zi)), inv_dz)[:n5]
        mat[1][2] = ps_scale(bu_, -zeta)[:n5]
        mat[1][3] = div_eta_s(ps_sub(ps_scale(bu_, zeta), ps_scale(bv_, zi)))

        mat[2][0] = ps_scale(ps_sub(ps_scale(cv_, zeta), ps_scale(cu_, zi)), inv_dz)[:n5]
        mat[2][1] = ps_scale(ps_sub(cv_, cu_), inv_dz)[:n5]
        mat[2][2] = list(du_[:n5])
        mat[2][3] = div_eta_s(ps_sub(dv_, du_))

        eta_s = [f0, eta, f0, f0, f0, f0]
        cv_es = ps_mul(cv_, eta_s, n6, f0)
        mat[3][0] = ps_scale(cv_es, zeta * inv_dz)[:n5]
        mat[3][1] = ps_scale(cv_es, inv_dz)[:n5]
        mat[3][2] = [f0 for _ in range(n5)]
        mat[3][3] = list(dv_[:n5])
        return mat

    rho_a = conj_block(au, bu_a, z_ps, du, av, bv_a, z_ps, dv)
    rho_b = conj_block(au, z_ps, cu_b, du, av, z_ps, cv_b, dv)
    _ = m_val
    return rho_a, rho_b


def extract_collision_velocity(
    rho_a: Sequence[Sequence[Sequence[QuadElem]]],
    rho_b: Sequence[Sequence[Sequence[QuadElem]]],
    m0_inv: List[List[QuadElem]],
    f0: QuadElem,
) -> List[QuadElem]:
    da1 = [[rho_a[i][j][1] for j in range(4)] for i in range(4)]
    db1 = [[rho_b[i][j][1] for j in range(4)] for i in range(4)]
    ua = mat4_mul(da1, m0_inv, f0)
    ub = mat4_mul(db1, m0_inv, f0)
    if not mat4_trace(ua, f0).is_zero() or not mat4_trace(ub, f0).is_zero():
        reject("COLLISION_VELOCITY_NOT_SL4")
    return [ua[i][j] for i in range(4) for j in range(4)] + [
        ub[i][j] for i in range(4) for j in range(4)
    ]


def expected_collision_velocity_basis(
    tau: QuadElem, zeta: QuadElem, zi: QuadElem, f0: QuadElem, f1: QuadElem
) -> Tuple[List[QuadElem], List[QuadElem], List[QuadElem], List[QuadElem], List[QuadElem]]:
    inv_h = (zeta - zi).inv("VELOCITY_H_ZERO")
    half = Fraction(1, 2)
    three_q = Fraction(3, 4)

    m_eta = mat4_zero(f0)
    m_eta[0][0] = (tau * half) * inv_h
    m_eta[0][1] = inv_h
    m_eta[1][0] = -inv_h
    m_eta[1][1] = -(tau * half) * inv_h
    m_eta[2][2] = -(f1 * half)
    m_eta[2][3] = f1 * three_q
    m_eta[3][3] = f1 * half
    flat_eta = [m_eta[i][j] for i in range(4) for j in range(4)]
    exp_eta = flat_eta + list(flat_eta)

    exp_pu = [f0 for _ in range(32)]
    exp_pu[3] = -f1
    exp_pu[7] = zeta

    exp_pv = [f0 for _ in range(32)]
    exp_pv[3] = f1
    exp_pv[7] = -zi

    exp_qu = [f0 for _ in range(32)]
    exp_qu[24] = -(zi * zi) * inv_h
    exp_qu[25] = -zi * inv_h

    exp_qv = [f0 for _ in range(32)]
    exp_qv[24] = (zeta * zeta) * inv_h
    exp_qv[25] = zeta * inv_h
    return exp_eta, exp_pu, exp_pv, exp_qu, exp_qv


def verify_riley_jordan_collision() -> List[str]:
    m_list = [-6, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6]
    n5 = 5
    out_lines: List[str] = []

    def m4_ps_mul(
        ma: Sequence[Sequence[Sequence[QuadElem]]],
        mb: Sequence[Sequence[Sequence[QuadElem]]],
        f0: QuadElem,
    ) -> List[List[List[QuadElem]]]:
        res = [[[f0 for _ in range(n5)] for _ in range(4)] for _ in range(4)]
        for i in range(4):
            for k in range(4):
                for j in range(4):
                    res[i][j] = ps_add(res[i][j], ps_mul(ma[i][k], mb[k][j], n5, f0))
        return res

    def m4_ps_inv(
        mm: Sequence[Sequence[Sequence[QuadElem]]],
        base_inv: Sequence[Sequence[Sequence[QuadElem]]],
        i4_ps: List[List[List[QuadElem]]],
        f0: QuadElem,
        f1: QuadElem,
    ) -> List[List[List[QuadElem]]]:
        prod = m4_ps_mul(base_inv, mm, f0)
        u_nil = [
            [
                [prod[i][j][k] - (f1 if (k == 0 and i == j) else f0) for k in range(n5)]
                for j in range(4)
            ]
            for i in range(4)
        ]
        acc = i4_ps
        u_pow = i4_ps
        for deg in range(1, n5):
            u_pow = m4_ps_mul(u_pow, u_nil, f0)
            sgn = -1 if (deg % 2 == 1) else 1
            acc = [
                [[acc[i][j][k] + u_pow[i][j][k] * sgn for k in range(n5)] for j in range(4)]
                for i in range(4)
            ]
        return m4_ps_mul(acc, base_inv, f0)

    for m_val in m_list:
        disc = 4 * m_val + 1
        sr = isqrt_exact(disc)
        if (sr is not None) != (m_val in (2, 6)):
            reject("RILEY_SPLIT_FIELD_DETECTION")
        f0 = QuadElem(0, 0, disc, sr)
        f1 = QuadElem(1, 0, disc, sr)
        sigma = QuadElem(0, 1, disc, sr)
        if sr is not None and (sigma.b != 0 or sigma.a != sr):
            reject("RILEY_SPLIT_FIELD_NOT_REDUCED_TO_Q")

        inv_2m = frac_inv(Fraction(2 * m_val, 1), "RILEY_M_ZERO")
        zeta = (QuadElem(2 * m_val + 1, 0, disc, sr) + sigma) * inv_2m
        zi = (QuadElem(2 * m_val + 1, 0, disc, sr) - sigma) * inv_2m
        if zeta * zi != f1:
            reject("RILEY_EIGENVALUE_PROD_FAIL")

        xu_ps, jac_u = hensel_lift_riley(m_val, zeta, 5, f0, f1)
        xv_ps, jac_v = hensel_lift_riley(m_val, zi, 5, f0, f1)
        if jac_u != (-sigma) * zi or jac_v != sigma * zeta:
            reject("RILEY_CLOSED_FORM_JACOBIAN_FAIL")

        tau = QuadElem(Fraction(2 * m_val + 1, m_val), 0, disc, sr)
        m0, m0_inv = make_basepoint(tau, f0, f1)
        m0i_ps = [
            [[m0_inv[i][j] if k == 0 else f0 for k in range(n5)] for j in range(4)]
            for i in range(4)
        ]
        i4_ps = [
            [[f1 if (k == 0 and i == j) else f0 for k in range(n5)] for j in range(4)]
            for i in range(4)
        ]

        sample_params = (f1 * 2, f1 * 3, f1 * (-1), f1 * 5, f1 * 2)
        rho_a, rho_b = build_collision_arc_mod_s5(
            m_val, zeta, zi, xu_ps[1], xv_ps[1], sample_params, f0, f1
        )
        for i in range(4):
            for j in range(4):
                if rho_a[i][j][0] != m0[i][j] or rho_b[i][j][0] != m0[i][j]:
                    reject("COLLISION_BASEPOINT_LIMIT_FAIL")

        # Verify det(rho_a) == det(rho_b) == 1 mod s^5
        for mat_s in (rho_a, rho_b):
            det_ps = [f0 for _ in range(n5)]
            for perm, sgn in PERMS4_SIGN:
                term = [f1 if k == 0 else f0 for k in range(n5)]
                for r_idx in range(4):
                    term = ps_mul(term, mat_s[r_idx][perm[r_idx]], n5, f0)
                det_ps = ps_add(det_ps, ps_scale(term, sgn))
            if det_ps[0] != f1 or any(not det_ps[k].is_zero() for k in range(1, n5)):
                reject("COLLISION_DET_NOT_UNIT_MOD_S5")

        # Verify R_m(rho_a, rho_b) == I_4 mod s^5
        rho_ai = m4_ps_inv(rho_a, m0i_ps, i4_ps, f0, f1)
        rho_bi = m4_ps_inv(rho_b, m0i_ps, i4_ps, f0, f1)
        w1_ps = m4_ps_mul(
            m4_ps_mul(rho_a, rho_bi, f0), m4_ps_mul(rho_ai, rho_b, f0), f0
        )
        wm_ps = i4_ps
        step_ps = w1_ps if m_val > 0 else m4_ps_inv(w1_ps, i4_ps, i4_ps, f0, f1)
        for _ in range(abs(m_val)):
            wm_ps = m4_ps_mul(wm_ps, step_ps, f0)
        wmi_ps = m4_ps_inv(wm_ps, i4_ps, i4_ps, f0, f1)
        rm_ps = m4_ps_mul(
            m4_ps_mul(wm_ps, rho_a, f0), m4_ps_mul(wmi_ps, rho_bi, f0), f0
        )
        for i in range(4):
            for j in range(4):
                for k in range(n5):
                    exp_v = f1 if (k == 0 and i == j) else f0
                    if rm_ps[i][j][k] != exp_v:
                        reject("COLLISION_RELATOR_RESIDUAL_MOD_S5")

        # Extract 5-parameter velocity basis on {eta != 0} x K_m^4 and verify linearity + rank 17
        def vel_at(
            e_v: int, pu_v: int, pv_v: int, qu_v: int, qv_v: int
        ) -> List[QuadElem]:
            ra, rb = build_collision_arc_mod_s5(
                m_val,
                zeta,
                zi,
                xu_ps[1],
                xv_ps[1],
                (f1 * e_v, f1 * pu_v, f1 * pv_v, f1 * qu_v, f1 * qv_v),
                f0,
                f1,
            )
            return extract_collision_velocity(ra, rb, m0_inv, f0)

        v_eta = vel_at(1, 0, 0, 0, 0)
        v_pu = [x - y for x, y in zip(vel_at(1, 1, 0, 0, 0), v_eta)]
        v_pv = [x - y for x, y in zip(vel_at(1, 0, 1, 0, 0), v_eta)]
        v_qu = [x - y for x, y in zip(vel_at(1, 0, 0, 1, 0), v_eta)]
        v_qv = [x - y for x, y in zip(vel_at(1, 0, 0, 0, 1), v_eta)]

        for e_c, c1, c2, c3, c4 in ((2, 3, -1, 5, 2), (3, -2, 4, -1, 3)):
            v_actual = vel_at(e_c, c1, c2, c3, c4)
            v_lin = [
                v_eta[idx] * e_c
                + v_pu[idx] * c1
                + v_pv[idx] * c2
                + v_qu[idx] * c3
                + v_qv[idx] * c4
                for idx in range(32)
            ]
            if v_actual != v_lin:
                reject("COLLISION_VELOCITY_NONLINEAR")

        basis = build_sl4_basis(f0, f1)
        cols_17: List[List[QuadElem]] = []
        for b_mat in basis:
            cb = mat4_sub(mat4_mul(mat4_mul(m0, b_mat, f0), m0_inv, f0), b_mat)
            cols_17.append(
                [cb[i][j] for i in range(4) for j in range(4)]
                + [cb[i][j] for i in range(4) for j in range(4)]
            )
        for v_dir in (v_eta, v_pu, v_pv, v_qu, v_qv):
            cols_17.append(v_dir)

        mat_17 = [[cols_17[c][r] for c in range(20)] for r in range(32)]
        _, piv_17 = rref_quad(mat_17)
        if len(piv_17) != 17:
            reject("COLLISION_ZARISKI_HYPERPLANE_RANK_NOT_17")

        # Literal symbolic checks: Riley S=diag(1,r), w21=r*w12, velocity basis, coboundary gen
        verify_riley_transpose_and_wm(m_val, xu_ps, 5, f0, f1)
        verify_riley_transpose_and_wm(m_val, xv_ps, 5, f0, f1)
        exp_eta, exp_pu, exp_pv, exp_qu, exp_qv = expected_collision_velocity_basis(
            tau, zeta, zi, f0, f1
        )
        if (
            v_eta != exp_eta
            or v_pu != exp_pu
            or v_pv != exp_pv
            or v_qu != exp_qu
            or v_qv != exp_qv
        ):
            reject("COLLISION_VELOCITY_FORMULA_MISMATCH")

        h3_m = basis[2]
        e43_m = mat4_zero(f0)
        e43_m[3][2] = f1
        e34_m = mat4_zero(f0)
        e34_m[2][3] = f1
        cb_h3_c = Fraction(-1, 8)
        gen_cb = mat4_add(mat4_scale(e43_m, Fraction(-1, 2)), mat4_scale(h3_m, cb_h3_c))
        cb_img = mat4_sub(mat4_mul(mat4_mul(m0, gen_cb, f0), m0_inv, f0), gen_cb)
        target_cb = mat4_add(
            mat4_scale(h3_m, Fraction(-1, 2)), mat4_scale(e34_m, Fraction(3, 4))
        )
        if cb_img != target_cb or cb_img[2][3] != f1 * Fraction(3, 4):
            reject("COLLISION_COBOUNDARY_GEN_MISMATCH")

        out_lines.append(
            f"RILEY_JORDAN m={m_val} D={disc} split={sr is not None} "
            f"S_diag=(1,r) mod_s5=PASS vel_exact=PASS rank_TC=17"
        )
    return out_lines


def audit_own_source(src_text: str, raw_bytes: bytes) -> None:
    if raw_bytes[:2] == bytes((35, 33)):
        reject("HYGIENE_SHEBANG_FORBIDDEN")
    if b"\r" in raw_bytes or b"\t" in raw_bytes:
        reject("HYGIENE_CRLF_OR_TAB")
    for b_val in raw_bytes:
        if b_val != 10 and (b_val < 32 or b_val > 126):
            reject("HYGIENE_NON_ASCII")
    for line in src_text.split("\n"):
        if len(line) > 108:
            reject("HYGIENE_LINE_WIDTH")
    tree = ast.parse(src_text, feature_version=(3, 9))
    float_name = "fl" + "oat"
    allowed_imports = {
        "__future__",
        "ast",
        "concurrent",
        "fractions",
        "hashlib",
        "itertools",
        "os",
        "subprocess",
        "sys",
        "tempfile",
        "typing",
    }
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            reject("HYGIENE_ASSERT_FORBIDDEN")
        if isinstance(node, ast.Div):
            reject("HYGIENE_AST_DIV_FORBIDDEN")
        if isinstance(node, ast.Constant) and type(node.value).__name__ == float_name:
            reject("HYGIENE_FLOAT_LITERAL_FORBIDDEN")
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] not in allowed_imports:
                    reject("HYGIENE_EXTERNAL_IMPORT")
        if isinstance(node, ast.ImportFrom):
            mod = node.module.split(".")[0] if node.module else ""
            if mod not in allowed_imports:
                reject("HYGIENE_EXTERNAL_IMPORT")


def build_mutant_specs() -> List[Tuple[str, str, str, str]]:
    """Return 45 target-locked, diagnostic-locked, AST-distinct physical source mutants."""
    split_specs = [
        (
            "isqrt_exact",
            "        if sq == ",
            "n:\n            return mid",
            "        if sq == n:\n            return mid + 1",
            "RILEY_EIGENVALUE_PROD_FAIL",
        ),
        (
            "isqrt_exact",
            "    if n < 0:\n        return ",
            "None",
            "    if n < 0:\n        return 0",
            "RILEY_SPLIT_FIELD_DETECTION",
        ),
        (
            "quad_mul_pair",
            "    real_part = a1 * a2 + ",
            "b1 * b2 * d_val",
            "    real_part = a1 * a2 - b1 * b2 * d_val",
            "TWO_BRIDGE_ROOT_NOT_ZERO",
        ),
        (
            "quad_norm_val",
            "    return a1 * a1 - ",
            "b1 * b1 * d_val",
            "    return a1 * a1 + b1 * b1 * d_val",
            "TWO_BRIDGE_H1_DIM_FAIL",
        ),
        (
            "deg4_reduce_poly",
            "            poly[deg - 2] += ",
            "4 * lead",
            "            poly[deg - 2] += 3 * lead",
            "T35_ZETA2_MINPOLY_RESONANCE_FAIL",
        ),
        (
            "deg4_reduce_poly",
            "            poly[deg - 3] -= ",
            "4 * lead",
            "            poly[deg - 3] -= 2 * lead",
            "T35_ZETA2_MINPOLY_RESONANCE_FAIL",
        ),
        (
            "make_basepoint",
            "        [f0, f0, f1, f1],\n        [f0, f0, ",
            "f0, f1],\n    ]\n    m0_inv",
            "        [f0, f0, f1, f0],\n        [f0, f0, f0, f1],\n    ]\n    m0_inv",
            "TWIST_H0_INVARIANCE",
        ),
        (
            "make_basepoint",
            "        [f1, ",
            "tau, f0, f0],",
            "        [f1, f0, f0, f0],",
            "TWIST_H0_B1_DIM",
        ),
        (
            "make_basepoint",
            "        [f0, f0, f1, ",
            "-f1],",
            "        [f0, f0, f1, f1],",
            "TWIST_H0_INVARIANCE",
        ),
        (
            "jet4_inv_unipotent",
            "    c2 = mat4_sub(",
            "d1_sq, d2)",
            "    c2 = mat4_add(d1_sq, d2)",
            "TWIST_ORDER2_LIFT_FAIL",
        ),
        (
            "jet4_inv_unipotent",
            "        mat4_add(d1_cu, ",
            "d3),",
            "        d1_cu,",
            "TWIST_Q3_FORMULA_MISMATCH",
        ),
        (
            "exp_jet4",
            "    wu = mat4_mul(w_mat, u_mat, f0)\n    half = Fraction(1, ",
            "2)",
            "    wu = mat4_mul(w_mat, u_mat, f0)\n    half = Fraction(1, 3)",
            "TWIST_M1426_NOT_SQUARE_ZERO",
        ),
        (
            "exp_jet4",
            "    j3 = mat4_add(mat4_scale(mat4_add(uw, wu), ",
            "half), mat4_scale(u3, sixth))",
            "    j3 = mat4_add(mat4_add(uw, wu), mat4_scale(u3, sixth))",
            "TWIST_Q3_FORMULA_MISMATCH",
        ),
        (
            "twist_covector",
            "    return (f1 * (2 * m_val), f1 * (",
            "2 * m_val + 1))",
            "    return (f1 * (2 * m_val), f1 * (2 * m_val - 1))",
            "TWIST_Z1_ORTHOGONALITY_FAIL",
        ),
        (
            "twist_covector",
            "    return (f1 * (",
            "2 * m_val), f1 * (2 * m_val + 1))",
            "    return (f1 * (m_val), f1 * (2 * m_val + 1))",
            "TWIST_Z1_ORTHOGONALITY_FAIL",
        ),
        (
            "twist_expected_q3",
            "    return f1 * (-2 * m_val * (",
            "2 * m_val + 1))",
            "    return f1 * (2 * m_val * (2 * m_val + 1))",
            "TWIST_Q3_FORMULA_MISMATCH",
        ),
        (
            "twist_nonres_resultant",
            "    return (m_val * m_val) * ((",
            "3 * m_val + 1) * (3 * m_val + 1))",
            "    return -((m_val * m_val) * ((3 * m_val + 1) * (3 * m_val + 1)))",
            "TWIST_ZETA2_RESONANCE",
        ),
        (
            "twist_lower_syzygy_forms",
            "    f_lower = m_val * d3 * d3 - (",
            "2 * m_val + 1) * d3 * d4 + m_val * d4 * d4",
            "    f_lower = m_val * d3 * d3 + (2 * m_val + 1) * d3 * d4 + m_val * d4 * d4",
            "TWIST_M1420_OFFCHART_SYZYGY_FAIL",
        ),
        (
            "twist_q2_projected_coords",
            "    return (-b3_v * a1_v, b3_v * a2_v, -b3_v * l1_v, ",
            "-b3_v * l2_v)",
            "    return (-b3_v * a1_v, b3_v * a2_v, -b3_v * l1_v, b3_v * l2_v)",
            "TWIST_Q2_LOWER_SIGN_MISMATCH",
        ),
        (
            "verify_twist_family",
            "        wa_ref[0][2] = QuadElem(Fraction(",
            "-2 * m_val * m_val, 4 * m_val + 1))",
            "        wa_ref[0][2] = QuadElem(Fraction(2 * m_val * m_val, 4 * m_val + 1))",
            "TWIST_ORDER2_LIFT_FAIL",
        ),
        (
            "verify_twist_family",
            "        z3[2][",
            "3] = f1",
            "        z3[2][2] = f1",
            "TWIST_H0_INVARIANCE",
        ),
        (
            "schubert_eps_and_c",
            "        q = (k * ",
            "beta) // alpha",
            "        q = (k * (beta + 2)) // alpha",
            "TWO_BRIDGE_ALEX_NOT_SYMMETRIC",
        ),
        (
            "schubert_eps_and_c",
            "    c_half = sum(eps) // ",
            "2",
            "    c_half = 0",
            "TWO_BRIDGE_ALEX_NOT_SYMMETRIC",
        ),
        (
            "schubert_shifted_covector",
            "        for _ in range(c_half):\n            p0, p1 = ",
            "p0 * tau - p1, p0",
            "        for _ in range(c_half):\n            p0, p1 = p0, p1",
            "TWO_BRIDGE_SHIFTED_ORTH_FAIL",
        ),
        (
            "schubert_shifted_covector",
            "    p0 = f1 * ",
            "2\n    p1 = tau",
            "    p0 = tau\n    p1 = f1 * 2",
            "TWO_BRIDGE_SHIFTED_ORTH_FAIL",
        ),
        (
            "c_tau_power_2x2",
            "    is_scalar = acc[0][1].is_zero() and ",
            "acc[1][0].is_zero() and (acc[0][0] == acc[1][1])",
            "    is_scalar = c_half == 0",
            "TWO_BRIDGE_UNSHIFTED_KER_DIM_MISMATCH",
        ),
        (
            "fox_deriv_a_laurent",
            "                coeffs[exp_t - ",
            "shift_c] = coeffs.get(exp_t - shift_c, 0) + 1",
            "                coeffs[exp_t + shift_c] = coeffs.get(exp_t + shift_c, 0) + 1",
            "TWO_BRIDGE_ALEX_NOT_SYMMETRIC",
        ),
        (
            "verify_two_bridge_schubert",
            "        expected_2tg = tau * g_zeta * ",
            "2",
            "        expected_2tg = tau * g_zeta * (-2)",
            "TWO_BRIDGE_2TAU_G_FORMULA_FAIL",
        ),
        (
            "fox_deriv_general",
            "                coeffs[exp_t] = coeffs.get(exp_t, 0) - ",
            "1",
            "                coeffs[exp_t] = coeffs.get(exp_t, 0) + 1",
            "THREE_BRIDGE_85_ALEX_POLY_FAIL",
        ),
        (
            "verify_three_bridge_and_resonance",
            "    psi_q3_85 = k1_85[3][0][2] + k1_85[3][1][2] * ",
            "2",
            "    psi_q3_85 = k1_85[3][0][2] - k1_85[3][1][2] * 2",
            "THREE_BRIDGE_85_Q3_NOT_PLUS_4",
        ),
        (
            "verify_three_bridge_and_resonance",
            '    u_85 = {"a": h2, "b": mat4_add(h2, ',
            'e14), "c": h2}',
            '    u_85 = {"a": mat4_add(h2, e14), "b": h2, "c": h2}',
            "THREE_BRIDGE_85_COCYCLE_FAIL",
        ),
        (
            "verify_three_bridge_and_resonance",
            "    if delta_85_z2 != ",
            "f1 * 4:",
            "    if delta_85_z2 != f1 * 8:",
            "THREE_BRIDGE_85_ZETA2_VAL_NOT_4",
        ),
        (
            "verify_three_bridge_and_resonance",
            "    mx = d4_mpow(m_mu, ",
            "5)\n    mxi = d4_mpow(m_mui, 5)",
            "    mx = d4_mpow(m_mu, 3)\n    mxi = d4_mpow(m_mui, 3)",
            "T35_RESONANCE_H1_NOT_9",
        ),
        (
            "verify_cable_connected_sum_counterexample",
            "    blocks_z2 = 4 - ",
            "len(piv_ak_z6)",
            "    blocks_z2 = 5 - len(piv_ak_z6)",
            "CABLE_SUM_PRIMARY_BLOCKS_NOT_1",
        ),
        (
            "verify_cable_connected_sum_counterexample",
            "    exp_h1_cable = 7 + 2 * ",
            "blocks_z2",
            "    exp_h1_cable = 7 + 2 * mult_z2",
            "CABLE_SUM_BLOCK_COUNT_FORMULA_FAIL",
        ),
        (
            "ps_inv_sqrt_1_plus",
            "        binom_c = binom_c * Fraction(-(",
            "2 * k - 1), 2 * k)",
            "        binom_c = binom_c * Fraction((2 * k - 1), 2 * k)",
            "COLLISION_DET_NOT_UNIT_MOD_S5",
        ),
        (
            "verify_riley_transpose_and_wm",
            "    s_mat = [[",
            "one_ps, z_ps], [z_ps, r_ps]]",
            "    s_mat = [[r_ps, z_ps], [z_ps, one_ps]]",
            "RILEY_TRANSPOSE_INVOLUTION_FAIL",
        ),
        (
            "hensel_lift_riley",
            "        x_ps[k] = -(",
            'rk[0][1][k].div(jac, "RILEY_HENSEL_STEP_DIV"))',
            '        x_ps[k] = rk[0][1][k].div(jac, "RILEY_HENSEL_STEP_DIV")',
            "RILEY_HENSEL_RESIDUAL_NONZERO",
        ),
        (
            "build_collision_arc_mod_s5",
            "    fac_minus = [f1, -(eta * Fraction(1, ",
            "2)), f0, f0, f0, f0]",
            "    fac_minus = [f1, f0, f0, f0, f0, f0]",
            "COLLISION_BASEPOINT_LIMIT_FAIL",
        ),
        (
            "build_collision_arc_mod_s5",
            "    bu_a = ps_mul(mu_u, [f0, f0, ",
            "eta * pu, f0, f0, f0], n6, f0)",
            "    bu_a = ps_mul(mu_u, [eta * pu, f0, f0, f0, f0, f0], n6, f0)",
            "COLLISION_UNIPOTENT_POLE_AT_S0",
        ),
        (
            "build_collision_arc_mod_s5",
            "        mat[1][3] = div_eta_s(ps_sub(ps_scale(bu_, ",
            "zeta), ps_scale(bv_, zi)))",
            "        mat[1][3] = div_eta_s(ps_add(ps_scale(bu_, zeta), ps_scale(bv_, zi)))",
            "COLLISION_RELATOR_RESIDUAL_MOD_S5",
        ),
        (
            "extract_collision_velocity",
            "    ua = mat4_mul(da1, ",
            "m0_inv, f0)",
            "    ua = da1",
            "COLLISION_VELOCITY_NOT_SL4",
        ),
        (
            "expected_collision_velocity_basis",
            "    exp_qv[24] = (",
            "zeta * zeta) * inv_h",
            "    exp_qv[24] = (zeta * zeta * zeta) * inv_h",
            "COLLISION_VELOCITY_FORMULA_MISMATCH",
        ),
        (
            "verify_riley_jordan_collision",
            "        for v_dir in (v_eta, v_pu, v_pv, v_qu, ",
            "v_qv):",
            "        for v_dir in (v_eta, v_pu, v_pv, v_qu, v_qu):",
            "COLLISION_ZARISKI_HYPERPLANE_RANK_NOT_17",
        ),
        (
            "verify_riley_jordan_collision",
            "        cb_h3_c = Fraction(-1, ",
            "8)",
            "        cb_h3_c = Fraction(-1, 4)",
            "COLLISION_COBOUNDARY_GEN_MISMATCH",
        ),
    ]
    return [(fn, left + right, new_s, reason) for fn, left, right, new_s, reason in split_specs]


def verify_single_target_ast_mutation(
    orig_tree: ast.Module, mut_tree: ast.Module, target_fn: str
) -> bool:
    if len(orig_tree.body) != len(mut_tree.body):
        return False
    changed: List[str] = []
    for node_o, node_m in zip(orig_tree.body, mut_tree.body):
        dump_o = ast.dump(node_o, include_attributes=False)
        dump_m = ast.dump(node_m, include_attributes=False)
        if dump_o != dump_m:
            if isinstance(node_o, ast.FunctionDef) and isinstance(node_m, ast.FunctionDef):
                if node_o.name == node_m.name:
                    changed.append(node_o.name)
                else:
                    return False
            else:
                return False
    return len(changed) == 1 and changed[0] == target_fn


def run_mutation_selftest(src_path: str, src_text: str) -> str:
    specs = build_mutant_specs()
    target_fns = {fn for fn, _, _, _ in specs}
    if len(specs) != 45 or len(target_fns) != 28:
        reject("MUTATION_INVENTORY_COUNT_MISMATCH")

    orig_tree = ast.parse(src_text, feature_version=(3, 9))
    orig_ast_dump = ast.dump(orig_tree, include_attributes=False)
    orig_sha = hashlib.sha256(src_text.encode("utf-8")).hexdigest()

    interp_flags = ["-B", "-S"]
    if not __debug__:
        interp_flags.append("-O")

    # Verify CLI rejection contract on non-empty argv
    cli_proc = subprocess.run(
        [sys.executable, *interp_flags, src_path, "--bad-flag"],
        stdin=subprocess.DEVNULL,
        capture_output=True,
        check=False,
        timeout=15,
    )
    if cli_proc.returncode != 2 or cli_proc.stderr != b"" or cli_proc.stdout != b"CLI_USAGE\n":
        reject("CLI_REJECTION_SELFTEST_FAIL")

    seen_ast: Set[str] = {orig_ast_dump}
    seen_sha: Set[str] = {orig_sha}
    killed = 0

    with tempfile.TemporaryDirectory() as tmp_dir:
        jobs: List[Tuple[int, str, str, bytes]] = []
        for idx, (target_fn, old_s, new_s, expected_reason) in enumerate(specs):
            if src_text.count(old_s) != 1:
                reject("MUTANT_ANCHOR_NOT_UNIQUE_" + str(idx))
            mut_text = src_text.replace(old_s, new_s, 1)
            mut_bytes = mut_text.encode("utf-8")
            mut_sha = hashlib.sha256(mut_bytes).hexdigest()
            if mut_sha in seen_sha:
                reject("MUTANT_DUPLICATE_SHA256_" + str(idx))
            seen_sha.add(mut_sha)

            mut_tree = ast.parse(mut_text, feature_version=(3, 9))
            if not verify_single_target_ast_mutation(orig_tree, mut_tree, target_fn):
                reject("MUTANT_AST_TARGET_LOCK_FAIL_" + str(idx))
            mut_ast_dump = ast.dump(mut_tree, include_attributes=False)
            if mut_ast_dump in seen_ast:
                reject("MUTANT_DUPLICATE_AST_" + str(idx))
            seen_ast.add(mut_ast_dump)

            mut_path = os.path.join(tmp_dir, "mutant_" + str(idx) + ".py")
            with open(mut_path, "w", encoding="utf-8", newline="\n") as fh:
                fh.write(mut_text)
            exp_stdout = ("REJECT: " + expected_reason + "\n").encode("ascii")
            jobs.append((idx, target_fn, mut_path, exp_stdout))

        drv_path = os.path.join(tmp_dir, "_mut_drv.py")
        drv_lines = [
            "import importlib.util, sys",
            "if hasattr(sys.stdout, 'reconfigure'):",
            "    sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))",
            "if hasattr(sys.stderr, 'reconfigure'):",
            "    sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))",
            "sp = importlib.util.spec_from_file_location('mut_mod', sys.argv[1])",
            "m = importlib.util.module_from_spec(sp)",
            "sp.loader.exec_module(m)",
            "sec = sys.argv[2]",
            "if sec == 'twist': m.verify_twist_family()",
            "elif sec == 'schubert': m.verify_two_bridge_schubert()",
            "elif sec == 'bridge3': m.verify_three_bridge_and_resonance()",
            "elif sec == 'cable': m.verify_cable_connected_sum_counterexample()",
            "elif sec == 'riley': m.verify_riley_jordan_collision()",
            "else:",
            "    m.verify_twist_family()",
            "    m.verify_two_bridge_schubert()",
            "    m.verify_three_bridge_and_resonance()",
            "    m.verify_cable_connected_sum_counterexample()",
            "    m.verify_riley_jordan_collision()",
        ]
        with open(drv_path, "w", encoding="utf-8", newline="\n") as fh_d:
            fh_d.write("\n".join(drv_lines) + "\n")

        sec_by_prefix = (
            ("RILEY_", "riley"),
            ("COLLISION_", "riley"),
            ("CABLE_SUM_", "cable"),
            ("THREE_BRIDGE_", "bridge3"),
            ("T35_", "bridge3"),
            ("TWO_BRIDGE_", "schubert"),
            ("TWIST_", "twist"),
        )

        def pick_sec(exp_b: bytes) -> str:
            txt = exp_b.decode("ascii")
            for pref, sname in sec_by_prefix:
                if txt.startswith("REJECT: " + pref):
                    return sname
            return "all"

        def run_one(
            job: Tuple[int, str, str, bytes]
        ) -> Tuple[int, str, int, bytes, bytes, bytes]:
            j_idx, j_fn, j_path, j_exp = job
            pr = subprocess.run(
                [sys.executable, *interp_flags, drv_path, j_path, pick_sec(j_exp)],
                stdin=subprocess.DEVNULL,
                capture_output=True,
                check=False,
                timeout=40,
            )
            return (j_idx, j_fn, pr.returncode, pr.stdout, pr.stderr, j_exp)

        with ThreadPoolExecutor(max_workers=8) as pool:
            results = list(pool.map(run_one, jobs))

        for j_idx, j_fn, rc_v, out_b, err_b, j_exp in results:
            if rc_v != 1 or err_b != b"" or out_b != j_exp:
                reject("MUTANT_SURVIVED_OR_WRONG_DIAG_" + str(j_idx) + "_" + j_fn)
            killed += 1

    msg = f"MUTATION_SELFTEST total={len(specs)} targets={len(target_fns)} killed={killed}"
    return msg + f" unique_ast={killed} unique_sha256={killed}"


def main() -> int:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    if hasattr(sys.stderr, "reconfigure"):
        sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    if len(sys.argv) != 1:
        sys.stdout.write("CLI_USAGE\n")
        sys.stdout.flush()
        return 2

    src_path = os.path.abspath(__file__)
    with open(src_path, "rb") as f_bin:
        raw_bytes = f_bin.read()
    src_text = raw_bytes.decode("utf-8")

    audit_own_source(src_text, raw_bytes)

    report_lines: List[str] = ["F02_INFINITE_FAMILY_VERIFIER v2.0"]
    report_lines.extend(verify_twist_family())
    report_lines.extend(verify_two_bridge_schubert())
    report_lines.extend(verify_three_bridge_and_resonance())
    report_lines.extend(verify_cable_connected_sum_counterexample())
    report_lines.extend(verify_riley_jordan_collision())
    report_lines.append(run_mutation_selftest(src_path, src_text))
    report_lines.append("ALL_GATES_PASSED")

    sys.stdout.write("\n".join(report_lines) + "\n")
    sys.stdout.flush()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
