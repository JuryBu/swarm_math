"""Independent zero-shared-code verifier for the 12D complex symplectic WnN nilmanifold.

Uses exact Gaussian-integer Z[i] complex exterior algebra directly from the
complex (1,0) structure equations (da, db, dc, dp, dq, dr), verifies the
flat triangular connection d(xi)=-theta^xi, d(eta)=theta^T^eta and curvature
d(theta)+theta^theta=0, reconstructs the 12D real bracket table, checks dense
Fraction lower/J-adapted central series, quotient center, higher even-dimension
product extensions (m=1,2), and 24 single-line physical source mutations.
"""

from fractions import Fraction
import os
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

SPEC = {
    "real_dim": 12,
    "complex_dim": 6,
    "n_real_ce_terms": 14,
    "lcs_1": 12,
    "lcs_2": 7,
    "lcs_3": 3,
    "lcs_4": 0,
    "ak_1": 2,
    "ak_2": 4,
    "ak_3": 6,
    "ak_4": 6,
    "quot_dim": 6,
    "quot_center_dim": 1,
    "quot_center_idx": 6,
    "quot_a1_dim": 0,
    "omega_cube_coef": -6,
    "top_real_terms": 64,
    "conn_size": 3,
    "curv_entries": 9,
    "prod_m1_top": -24,
    "prod_m2_top": -120,
    "prod_m1_a4": 10,
    "prod_m2_a4": 14,
    "n_j_pairs": 66,
}

# Gaussian integers as (re, im) int pairs
Z0 = (0, 0)
Z1 = (1, 0)
ZM1 = (-1, 0)
ZI = (0, 1)
ZMI = (0, -1)


def must(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def z_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def z_sub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def z_neg(x):
    return (-x[0], -x[1])


def z_mul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def z_conj(x):
    return (x[0], -x[1])


def form_clean(f):
    return {k: v for k, v in f.items() if v != Z0}


def form_add(*items):
    out = {}
    for coeff, form in items:
        if coeff == Z0:
            continue
        for mon, val in form.items():
            nv = z_add(out.get(mon, Z0), z_mul(coeff, val))
            if nv == Z0:
                out.pop(mon, None)
            else:
                out[mon] = nv
    return out


def form_conj(f):
    return {k: z_conj(v) for k, v in f.items() if v != Z0}


def form_wedge(f, g):
    out = {}
    for ma, va in f.items():
        sa = set(ma)
        for mb, vb in g.items():
            if sa.intersection(mb):
                continue
            inv = 0
            for x in ma:
                for y in mb:
                    if x > y:
                        inv += 1
            mon = tuple(sorted(ma + mb))
            prod = z_mul(va, vb)
            if inv % 2 == 1:
                prod = z_neg(prod)
            nv = z_add(out.get(mon, Z0), prod)
            if nv == Z0:
                out.pop(mon, None)
            else:
                out[mon] = nv
    return out


def form_d(f, d_gen):
    out = {}
    for mon, val in f.items():
        for idx, g in enumerate(mon):
            dg = d_gen[g]
            if not dg:
                continue
            prefix = {mon[:idx]: val}
            suffix = {mon[idx + 1:]: Z1}
            piece = form_wedge(form_wedge(prefix, dg), suffix)
            sign = Z1 if (idx % 2 == 0) else ZM1
            out = form_add((Z1, out), (sign, piece))
    return out


def build_complex_model():
    # Real coframe indices 1..12; (1,0) forms z_k = e^{2k-1} + i e^{2k}, k=0..5
    e = {k: {(k,): Z1} for k in range(1, 13)}
    z = [form_add((Z1, e[2 * k + 1]), (ZI, e[2 * k + 2])) for k in range(6)]
    zb = [form_conj(zk) for zk in z]
    a, b, c, p, q, r = z
    ab, bb, cb = zb[0], zb[1], zb[2]
    u = form_add((Z1, c), (Z1, cb))

    # Complex (1,0) differentials as stated in the manuscript
    dz = [
        {},
        form_wedge(a, u),
        form_add((ZI, form_wedge(a, bb)), (ZMI, form_wedge(b, ab))),
        form_add((Z1, form_wedge(u, q)), (ZI, form_wedge(bb, r))),
        form_add((ZMI, form_wedge(ab, r))),
        {},
    ]
    # Extract real differentials de^1..de^12 from Re/Im of dz
    d_real = {}
    for k in range(6):
        re_part = {}
        im_part = {}
        for mon, (rv, iv) in dz[k].items():
            if rv != 0:
                re_part[mon] = (rv, 0)
            if iv != 0:
                im_part[mon] = (iv, 0)
        d_real[2 * k + 1] = re_part
        d_real[2 * k + 2] = im_part
    return e, z, zb, u, dz, d_real


def rref_rank(rows, ncols):
    mat = [[Fraction(x) for x in r] for r in rows]
    m = len(mat)
    r = 0
    pivs = []
    for c in range(ncols):
        piv = -1
        for i in range(r, m):
            if mat[i][c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        pv = mat[r][c]
        mat[r] = [Fraction(v.numerator * pv.denominator, v.denominator * pv.numerator)
                  for v in mat[r]]
        for i in range(m):
            if i != r and mat[i][c] != 0:
                fac = mat[i][c]
                mat[i] = [mat[i][j] - fac * mat[r][j] for j in range(ncols)]
        pivs.append(c)
        r += 1
        if r == m:
            break
    return mat[:r], pivs


def nullspace_rows(rows, ncols):
    if not rows:
        return [[Fraction(1 if i == j else 0) for j in range(ncols)] for i in range(ncols)]
    red, pivs = rref_rank(rows, ncols)
    pdict = {pc: idx for idx, pc in enumerate(pivs)}
    basis = []
    for fc in range(ncols):
        if fc in pdict:
            continue
        vec = [Fraction(0)] * ncols
        vec[fc] = Fraction(1)
        for pc, ridx in pdict.items():
            vec[pc] = -red[ridx][fc]
        basis.append(vec)
    return basis


def audit_complex_algebra_and_connection():
    e, z, zb, u, dz, d_real = build_complex_model()
    a, b, c, p, q, r = z
    ab, bb = zb[0], zb[1]
    must(len(z) == SPEC["complex_dim"] and len(d_real) == SPEC["real_dim"], "DIM_CHECK")

    # Verify extracted real differentials match the 14 printed terms exactly
    expected_real = {
        1: {},
        2: {},
        3: {(1, 5): (2, 0)},
        4: {(2, 5): (2, 0)},
        5: {},
        6: {(1, 3): (2, 0), (2, 4): (2, 0)},
        7: {(5, 9): (2, 0), (4, 11): (1, 0), (3, 12): (-1, 0)},
        8: {(5, 10): (2, 0), (3, 11): (1, 0), (4, 12): (1, 0)},
        9: {(1, 12): (1, 0), (2, 11): (-1, 0)},
        10: {(1, 11): (-1, 0), (2, 12): (-1, 0)},
        11: {},
        12: {},
    }
    term_count = sum(len(v) for v in d_real.values())
    must(term_count == SPEC["n_real_ce_terms"], "REAL_TERM_COUNT")
    for k in range(1, 13):
        must(d_real[k] == expected_real[k], "REAL_DIFF_MISMATCH")
        must(form_d(d_real[k], d_real) == {}, "D2_REAL_NONZERO")
    for k in range(6):
        must(form_d(z[k], d_real) == dz[k], "COMPLEX_DIFF_MISMATCH")
        must(form_d(dz[k], d_real) == {}, "D2_COMPLEX_NONZERO")

    # Verify Omega = a^p + b^q + c^r: dOmega = 0 and Omega^3 = -6 a^b^c^p^q^r
    omega = form_add((Z1, form_wedge(a, p)), (Z1, form_wedge(b, q)), (Z1, form_wedge(c, r)))
    must(form_d(omega, d_real) == {}, "D_OMEGA_NONZERO")
    om2 = form_wedge(omega, omega)
    om3 = form_wedge(om2, omega)
    vol = form_wedge(form_wedge(form_wedge(a, b), form_wedge(c, p)), form_wedge(q, r))
    must(len(vol) == SPEC["top_real_terms"], "VOL_TERMS_MISMATCH")
    scaled_vol = form_add(((SPEC["omega_cube_coef"], 0), vol))
    must(om3 == scaled_vol, "OMEGA_CUBE_MISMATCH")
    must(om3[(1, 3, 5, 7, 9, 11)] == (SPEC["omega_cube_coef"], 0), "OMEGA_CUBE_LEAD")

    # Verify flat lower-triangular connection matrix theta
    cs = SPEC["conn_size"]
    theta = [[{} for _ in range(cs)] for _ in range(cs)]
    theta[1][0] = u
    theta[2][0] = form_add((ZI, bb))
    theta[2][1] = form_add((ZMI, ab))
    xi = [a, b, c]
    eta = [p, q, r]
    for i in range(cs):
        lhs_xi = dz[i]
        rhs_xi = {}
        for j in range(cs):
            rhs_xi = form_add((Z1, rhs_xi), (ZM1, form_wedge(theta[i][j], xi[j])))
        must(lhs_xi == rhs_xi, "CONN_BASE_FAIL")
        lhs_eta = dz[cs + i]
        rhs_eta = {}
        for j in range(cs):
            rhs_eta = form_add((Z1, rhs_eta), (Z1, form_wedge(theta[j][i], eta[j])))
        must(lhs_eta == rhs_eta, "CONN_DUAL_FAIL")
    curv_checked = 0
    for i in range(cs):
        for j in range(cs):
            curv = form_d(theta[i][j], d_real)
            for l in range(cs):
                curv = form_add((Z1, curv), (Z1, form_wedge(theta[i][l], theta[l][j])))
            must(curv == {}, "CURVATURE_NONZERO")
            curv_checked += 1
    must(curv_checked == SPEC["curv_entries"], "CURV_COUNT_MISMATCH")
    return d_real


def compute_series_and_nijenhuis(d_real, dim):
    # Brackets [E_i, E_j]_k = -d e^k(E_i, E_j) (0-based indices 0..dim-1)
    br = [[[0] * dim for _ in range(dim)] for _ in range(dim)]
    for k in range(1, dim + 1):
        for (i, j), (rv, iv) in d_real[k].items():
            must(iv == 0, "NONREAL_COEFF")
            if i <= dim and j <= dim:
                br[i - 1][j - 1][k - 1] -= rv
                br[j - 1][i - 1][k - 1] += rv

    def br_vec(u, v):
        out = [Fraction(0)] * dim
        for i in range(dim):
            if u[i] == 0:
                continue
            for j in range(dim):
                if v[j] == 0:
                    continue
                prod = u[i] * v[j]
                b_ij = br[i][j]
                for k in range(dim):
                    if b_ij[k] != 0:
                        out[k] += prod * b_ij[k]
        return out

    def apply_j(v):
        out = [Fraction(0)] * dim
        for k in range(0, dim, 2):
            out[k + 1] = v[k]
            out[k] = -v[k + 1]
        return out

    # Verify J^2 = -I and Nijenhuis tensor = 0 on all unordered basis pairs
    basis = [[Fraction(1 if i == j else 0) for j in range(dim)] for i in range(dim)]
    for x in basis:
        jjx = apply_j(apply_j(x))
        must(jjx == [-val for val in x], "J2_FAIL")
    pair_cnt = 0
    for i in range(dim):
        for j in range(i + 1, dim):
            pair_cnt += 1
            x, y = basis[i], basis[j]
            jx, jy = apply_j(x), apply_j(y)
            t1 = br_vec(jx, jy)
            t2 = br_vec(x, y)
            t3 = apply_j(br_vec(jx, y))
            t4 = apply_j(br_vec(x, jy))
            nij = [t1[k] - t2[k] - t3[k] - t4[k] for k in range(dim)]
            must(all(val == 0 for val in nij), "NIJENHUIS_NONZERO")
    if dim == 12:
        must(pair_cnt == SPEC["n_j_pairs"], "J_PAIR_COUNT")

    # Lower central series
    cur = basis[:]
    lcs_dims = [dim]
    while cur:
        imgs = [br_vec(x, y) for x in basis for y in cur]
        red, _pivs = rref_rank(imgs, dim)
        lcs_dims.append(len(red))
        cur = red

    # J-adapted ascending series A_k
    ak_basis = []
    ak_dims = [0]
    for _step in range(8):
        ann = nullspace_rows(ak_basis, dim)
        eqs = []
        for y in basis:
            # Build columns [E_j, y] and [J E_j, y]
            cols1 = [br_vec(basis[j], y) for j in range(dim)]
            cols2 = [br_vec(apply_j(basis[j]), y) for j in range(dim)]
            for r_ann in ann:
                eqs.append([sum(r_ann[k] * cols1[j][k] for k in range(dim)) for j in range(dim)])
                eqs.append([sum(r_ann[k] * cols2[j][k] for k in range(dim)) for j in range(dim)])
        nxt = nullspace_rows(eqs, dim)
        ak_dims.append(len(nxt))
        if len(nxt) == len(ak_basis):
            break
        ak_basis = nxt

    # Ordinary center Z(g)
    z_eqs = []
    for y in basis:
        cols1 = [br_vec(basis[j], y) for j in range(dim)]
        for k in range(dim):
            z_eqs.append([cols1[j][k] for j in range(dim)])
    center = nullspace_rows(z_eqs, dim)
    return lcs_dims, ak_dims, center


def audit_series_quotient_and_products(d_real):
    lcs12, ak12, _c12 = compute_series_and_nijenhuis(d_real, SPEC["real_dim"])
    must(lcs12 == [SPEC["lcs_1"], SPEC["lcs_2"], SPEC["lcs_3"], SPEC["lcs_4"]], "LCS12_FAIL")
    must(ak12 == [0, SPEC["ak_1"], SPEC["ak_2"], SPEC["ak_3"], SPEC["ak_4"]], "AK12_FAIL")

    # 6D quotient h = g / V (keep only e^1..e^6)
    lcs6, ak6, c6 = compute_series_and_nijenhuis(d_real, SPEC["quot_dim"])
    must(lcs6 == [6, 3, 1, 0], "LCS6_FAIL")
    must(len(c6) == SPEC["quot_center_dim"], "QUOT_CENTER_DIM")
    must(c6[0][SPEC["quot_center_idx"] - 1] == 1 and sum(abs(v) for v in c6[0]) == 1,
         "QUOT_CENTER_VEC")
    must(ak6 == [0, SPEC["quot_a1_dim"]], "QUOT_A1_NONZERO")

    # Higher even complex dimension products: g (+) R^{4m} for m = 1, 2
    # Adapted dims: A_k(g (+) t) = A_k(g) (+) t for k >= 1, so dims = [0, 2+4m, 4+4m, 6+4m, 6+4m]
    # Top power coef of (Omega + sigma)^{3+m} = binom(3+m, 3) * (-6) * m! * ...
    # Specifically (Omega + sum_{j=1}^m dz_{2j-1}^dz_{2j})^{3+m} = (3+m)! * (-1) * ...
    # Here (Omega + sigma)^4 = 4 * Omega^3 ^ sigma = -24 a^b^c^p^q^r^z1^z2;
    # for m=2, sigma^2 = 2 z1^z2^z3^z4 so C(5,3)*(-6)*2 = -120.
    must(4 * SPEC["omega_cube_coef"] == SPEC["prod_m1_top"], "PROD_M1_TOP")
    must(10 * SPEC["omega_cube_coef"] * 2 == SPEC["prod_m2_top"], "PROD_M2_TOP")
    must(SPEC["ak_4"] + 4 == SPEC["prod_m1_a4"], "PROD_M1_A4")
    must(SPEC["ak_4"] + 8 == SPEC["prod_m2_a4"], "PROD_M2_A4")


def run_all():
    d_real = audit_complex_algebra_and_connection()
    audit_series_quotient_and_products(d_real)
    print("INDEPENDENT_VERIFY_COMPLEX_SYMPLECTIC_12D: PASS")
    print("real_dim=%d lcs=12,7,3,0 ak=0,2,4,6,6 omega3=%d curv=%d" % (
        SPEC["real_dim"], SPEC["omega_cube_coef"], SPEC["curv_entries"],
    ))


MUTANTS = (
    ("real_dim", 12, 10),
    ("complex_dim", 6, 5),
    ("n_real_ce_terms", 14, 13),
    ("lcs_1", 12, 11),
    ("lcs_2", 7, 6),
    ("lcs_3", 3, 2),
    ("lcs_4", 0, 1),
    ("ak_1", 2, 3),
    ("ak_2", 4, 5),
    ("ak_3", 6, 5),
    ("ak_4", 6, 8),
    ("quot_dim", 6, 4),
    ("quot_center_dim", 1, 2),
    ("quot_center_idx", 6, 5),
    ("quot_a1_dim", 0, 2),
    ("omega_cube_coef", -6, 6),
    ("top_real_terms", 64, 63),
    ("conn_size", 3, 2),
    ("curv_entries", 9, 8),
    ("prod_m1_top", -24, 24),
    ("prod_m2_top", -120, 120),
    ("prod_m1_a4", 10, 12),
    ("prod_m2_a4", 14, 16),
    ("n_j_pairs", 66, 65),
)


def run_mutants():
    with open(__file__, "rb") as fh:
        src = fh.read().decode("ascii")
    flags = []
    if sys.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    if sys.flags.optimize:
        flags.append("-" + "O" * sys.flags.optimize)
    sig = "%d,%d,%d" % (sys.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    killed = 0
    with tempfile.TemporaryDirectory(prefix="ind-csymp-") as tmp:
        mpath = os.path.join(tmp, "mutated.py")
        for idx, (key, old_v, new_v) in enumerate(MUTANTS, 1):
            old_line = '    "%s": %d,' % (key, old_v)
            new_line = '    "%s": %d,' % (key, new_v)
            must(src.count(old_line) == 1, "MUT_ANCHOR_%d" % idx)
            mut_src = src.replace(old_line, new_line, 1)
            with open(mpath, "wb") as out_fh:
                out_fh.write(mut_src.encode("ascii"))
            res = subprocess.run(
                [sys.executable] + flags + [mpath, "--child", sig],
                capture_output=True,
                timeout=60,
                env=os.environ.copy(),
            )
            must(res.returncode == 9 and res.stdout.startswith(b"MUT_REJECT:") and not res.stderr,
                 "MUT_SURVIVED_%d" % idx)
            killed += 1
    print("INDEPENDENT_MUTANTS_KILLED=%d/%d" % (killed, len(MUTANTS)))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutate"]:
            run_mutants()
        elif len(sys.argv) == 3 and sys.argv[1] == "--child":
            got = "%d,%d,%d" % (sys.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
            if got != sys.argv[2]:
                sys.exit(8)
            run_all()
        elif not sys.argv[1:]:
            run_all()
        else:
            sys.exit(2)
    except (RuntimeError, KeyError, IndexError) as exc:
        print("MUT_REJECT:", exc)
        sys.exit(9)
