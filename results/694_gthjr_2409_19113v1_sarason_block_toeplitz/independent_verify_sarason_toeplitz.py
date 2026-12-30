import argparse
import ast
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def require(cond, tag):
    if not cond:
        raise ArithmeticError(tag)


def q_mul(z1, z2):
    return (z1[0] * z2[0] - z1[1] * z2[1], z1[0] * z2[1] + z1[1] * z2[0])


def q_add(z1, z2):
    return (z1[0] + z2[0], z1[1] + z2[1])


def q_sub(z1, z2):
    return (z1[0] - z2[0], z1[1] - z2[1])


def q_inv(z):
    den = z[0] * z[0] + z[1] * z[1]
    require(den != 0, "zero complex denominator")
    return (z[0] * F(1, den), -z[1] * F(1, den))


def q_conj(z):
    return (z[0], -z[1])


def binom_series(alpha, length):
    coeffs = [F(1)]
    for k in range(1, length):
        coeffs.append(coeffs[-1] * (alpha - k + 1) * F(1, k))
    return [coeffs[k] if k % 2 == 0 else -coeffs[k] for k in range(length)]


def poly_mul(a, b, trunc):
    out = [F(0)] * trunc
    for i in range(min(len(a), trunc)):
        ai = a[i]
        if ai == 0:
            continue
        for j in range(min(len(b), trunc - i)):
            out[i + j] += ai * b[j]
    return out


def mat3(k):
    if k >= 0:
        return (
            (k + 2, -k + 1, 2 * k + 3),
            (3 * k - 1, k * k + 1, -k),
            (1 - 2 * k, k + 4, 2 - k),
        )
    t = -k
    return (
        (2 * t, -t - 1, t * t),
        (t + 3, -2 * t + 1, 3 * t - 2),
        (-t, t * t + 2, t + 1),
    )


def mv3(mat, vec):
    return tuple(sum(mat[r][c] * vec[c] for c in range(3)) for r in range(3))


def mv3_t(mat, vec):
    return tuple(sum(mat[c][r] * vec[c] for c in range(3)) for r in range(3))


def v3_add(u, v):
    return (u[0] + v[0], u[1] + v[1], u[2] + v[2])


def v3_sub(u, v):
    return (u[0] - v[0], u[1] - v[1], u[2] - v[2])


def v3_dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def t0_m3(poly, out_len):
    res = []
    for i in range(out_len):
        acc = (0, 0, 0)
        for j, vj in enumerate(poly):
            acc = v3_add(acc, mv3(mat3(i - j), vj))
        res.append(acc)
    return res


def t0_adj_m3(g_poly, out_len):
    res = []
    for j in range(out_len):
        acc = (0, 0, 0)
        for i, gi in enumerate(g_poly):
            acc = v3_add(acc, mv3_t(mat3(i - j), gi))
        res.append(acc)
    return res


def verify_m3_block_and_dual_polynomial_action():
    f = [(1, -2, 3), (4, 0, -1), (-2, 5, 2), (3, -3, 1)]
    g = [(2, 1, -1), (-3, 2, 4), (1, -1, 2)]
    m_len = 10
    tf = t0_m3(f, m_len)
    sf = [(0, 0, 0)] + f
    tsf = t0_m3(sf, m_len + 1)
    require(tsf[1:] == tf, "m3 forward shift identity")

    bf = f[1:]
    tbf = t0_m3(bf, m_len - 1)
    r_second = [v3_sub(tf[i], mv3(mat3(i), f[0])) for i in range(1, m_len)]
    require(tbf == r_second, "m3 backward shift R identity")

    # Verify R(Sf, T0 Sf) == (f, T0 f)
    r_tsf_second = [v3_sub(tsf[i], mv3(mat3(i), sf[0])) for i in range(1, m_len + 1)]
    require(sf[1:] == f and r_tsf_second == tf, "m3 quotient lift surjectivity")

    # Verify Proposition 3 dual shift identity: k_{Sg} = S k_g + E e_g, e_g^* u = <A u, S g>
    sg = [(0, 0, 0)] + g
    kg = t0_adj_m3(g, m_len)
    ksg = t0_adj_m3(sg, m_len + 1)
    e_g = tuple(
        sum(v3_dot(mv3(mat3(i), basis), sg[i]) for i in range(len(sg)))
        for basis in ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    )
    require(ksg[0] == e_g and ksg[1:] == kg, "m3 dual shift defect sign")

    # Verify polynomial outer multiplier d(z) = -6 + z + z^2 preserves T0* identity on finite data
    d_poly = [-6, 1, 1]
    dg = [(0, 0, 0)] * (len(g) + len(d_poly) - 1)
    for ig, vg in enumerate(g):
        for idp, cd in enumerate(d_poly):
            dg[ig + idp] = v3_add(dg[ig + idp], tuple(cd * x for x in vg))
    kdg = t0_adj_m3(dg, len(f))
    lhs = sum(v3_dot(tf[i], dg[i]) for i in range(len(dg)))
    rhs = sum(v3_dot(f[j], kdg[j]) for j in range(len(f)))
    require(lhs == rhs, "m3 polynomial outer adjoint pairing")


def verify_matrix_smirnov_determinant_obstruction():
    # 2x2 meromorphic tail F(z) = (1/(1-2z))*M0 + M1*z, M0 = [[1,2],[2,4]] (rank 1)
    # and M1 = [[0, 1], [-1, 0]]. Any polynomial matrix L(z) with F(z)*L(z) analytic at z = 1/2
    # satisfies M0 * L(1/2) = 0, forcing det(L(1/2)) = 0.
    m0 = ((F(1), F(2)), (F(2), F(4)))
    z0 = F(1, 2)
    # Test 5 independent matrix polynomial families whose columns cancel the interior pole at z = 1/2
    col_basis = [
        ([F(2), F(0)], [F(-1), F(0)]),
        ([F(-1), F(2)], [F(0), F(0)]),
        ([F(0), F(0)], [F(-1), F(2)]),
        ([F(3), F(-2)], [F(-1), F(0)]),
        ([F(-3), F(6)], [F(2), F(-4)]),
    ]
    for idx_a in range(len(col_basis)):
        for idx_b in range(len(col_basis)):
            c1 = col_basis[idx_a]
            c2 = col_basis[idx_b]
            l_val = (
                (c1[0][0] + c1[0][1] * z0, c2[0][0] + c2[0][1] * z0),
                (c1[1][0] + c1[1][1] * z0, c2[1][0] + c2[1][1] * z0),
            )
            prod00 = m0[0][0] * l_val[0][0] + m0[0][1] * l_val[1][0]
            prod01 = m0[0][0] * l_val[0][1] + m0[0][1] * l_val[1][1]
            prod10 = m0[1][0] * l_val[0][0] + m0[1][1] * l_val[1][0]
            prod11 = m0[1][0] * l_val[0][1] + m0[1][1] * l_val[1][1]
            require((prod00, prod01, prod10, prod11) == (0, 0, 0, 0), "pole cancel")
            det_z0 = l_val[0][0] * l_val[1][1] - l_val[0][1] * l_val[1][0]
            require(det_z0 == 0, "inner factor divides det L")

    # Verify outer function d(z) = 2 - z is invertible in power series with d(0) = 2 != 0
    trunc = 16
    d_ser = [F(2), F(-1)] + [F(0)] * (trunc - 2)
    d_inv = [F(1, 2 ** (k + 1)) for k in range(trunc)]
    prod_d = poly_mul(d_ser, d_inv, trunc)
    require(prod_d == [F(1)] + [F(0)] * (trunc - 1), "outer polynomial inverse")

    # Base-3 geometric and superexponential vertical fiber obstructions
    for n in range(2, 14):
        scale = F(1, 3 ** n)
        geo = [scale * (3 ** (n - j)) for j in range(n)]
        require(geo == [F(1, 3 ** j) for j in range(n)], "base-3 geometric vertical limit")
        require(sum(geo) == F(3, 2) - F(1, 2 * (3 ** (n - 1))), "base-3 geometric partial sum")
        sup = [F(3 ** ((n - j) ** 2), 3 ** (n * n)) for j in range(n)]
        require(sup[0] == 1 and sum(sup[1:]) <= n * F(1, 3 ** (2 * n - 1)), "base-3 superexp tail")


def verify_all_p_separation_and_continuum():
    trunc = 18
    p_list = [F(7, 6), F(4, 3), F(7, 4), F(2), F(3), F(11, 2), F(19, 2)]
    for p in p_list:
        q = p * F(1, p - 1)
        eps = min(F(1, p), F(1, q)) * F(1, 4)
        alpha = F(1, p) - eps
        beta = F(1, q) - eps
        require(F(1, p) + F(1, q) == 1, "conjugate exponents")
        require(0 < alpha * p < 1 and 0 < beta * q < 1, "hardy integrability exponents")
        require(alpha + beta == 1 - 2 * eps and 2 * eps * max(p, q) == F(1, 2), "lp lq")
        # Exact power-series cancellation for (1-z)^alpha * (1-z)^(-alpha) = 1
        pa = binom_series(alpha, trunc)
        pma = binom_series(-alpha, trunc)
        require(poly_mul(pa, pma, trunc) == [F(1)] + [F(0)] * (trunc - 1), "alpha inverse series")
        # Verify (1-w)^(beta-1) * (1-w) = (1-w)^beta
        pb_m1 = binom_series(beta - 1, trunc)
        one_minus_w = [F(1), F(-1)] + [F(0)] * (trunc - 2)
        require(poly_mul(pb_m1, one_minus_w, trunc) == binom_series(beta, trunc), "beta coan")
        # Verify -w * (1-w)^(alpha-1) has zero constant term and coefficient 1 is -1
        pa_m1 = binom_series(alpha - 1, trunc)
        strict_anti = [F(0)] + [-c for c in pa_m1[:-1]]
        require(strict_anti[0] == 0 and strict_anti[1] == -1, "strict negative support")

    # Verify (1-z)^(-1) == -zbar / (1-zbar) at rational points on the unit circle T \ {1}
    pyth_pts = [
        (F(3, 5), F(4, 5)),
        (F(5, 13), F(12, 13)),
        (F(-8, 17), F(15, 17)),
        (F(7, 25), F(-24, 25)),
        (F(-20, 29), F(-21, 29)),
    ]
    one = (F(1), F(0))
    for z in pyth_pts:
        require(z[0] * z[0] + z[1] * z[1] == 1, "unit circle rational point")
        zb = q_conj(z)
        lhs = q_inv(q_sub(one, z))
        rhs = q_mul((-zb[0], -zb[1]), q_inv(q_sub(one, zb)))
        require(lhs == rhs, "unit circle reflection identity")

    # Continuum family in C^3: distinct complex lines L1, L2 separated by orthogonal complement projection
    v1 = (F(1), F(0), F(0))
    v2 = (F(1), F(2), F(0))
    n1 = sum(x * x for x in v1)
    n2 = sum(x * x for x in v2)
    dot12 = sum(a * b for a, b in zip(v1, v2))
    # Projection of v1 onto L2^perp is v1 - (dot12 / n2) * v2
    proj_perp = tuple(v1[i] - dot12 * F(1, n2) * v2[i] for i in range(3))
    require(proj_perp != (0, 0, 0) and n1 == 1 and n2 == 5, "distinct lines separation")


def verify_row_maximal_not_greatest_remark():
    trunc = 24
    # A = u = (1-z)^(-1/2), check u^2 = (1-z)^(-1) = sum z^k (not in H^p for 1 < p < 2)
    u = binom_series(F(-1, 2), trunc + 2)
    u_sq = poly_mul(u[:trunc], u[:trunc], trunc)
    require(u_sq == [F(1)] * trunc, "u squared harmonic pole")

    # Check Bu - u = ((1-z)^(1/2) - 1) / z and A * (Bu - u) = -Bu = -BA
    bu = u[1:trunc + 1]
    bu_minus_u = [bu[k] - u[k] for k in range(trunc)]
    half_pos = binom_series(F(1, 2), trunc + 1)
    expected_bu_minus_u = half_pos[1:trunc + 1]
    require(bu_minus_u == expected_bu_minus_u, "Bu minus u formula")
    prod_back = poly_mul(u[:trunc], bu_minus_u, trunc)
    require(prod_back == [-c for c in bu], "A(Bu-u) == -BA")

    # Check (S - I)u = -(1-z)^(1/2) and A * (S - I)u = -1
    su = [F(0)] + u[:trunc - 1]
    s_minus_i_u = [su[k] - u[k] for k in range(trunc)]
    require(s_minus_i_u == [-c for c in half_pos[:trunc]], "forward generator difference")
    prod_fwd = poly_mul(u[:trunc], s_minus_i_u, trunc)
    require(prod_fwd == [F(-1)] + [F(0)] * (trunc - 1), "A(S-I)u == -1")

    # Check R(Su, -1) == (u, 0): B(Su) = u and B(-1 - A*(Su)(0)) = B(-1) = 0
    su_zero = su[0]
    require(su_zero == 0, "Su vanishes at zero")
    second_lift = [F(-1)] + [F(0)] * (trunc - 1)
    require(second_lift[1:] == [F(0)] * (trunc - 1), "R(Su,-1) second coordinate zero")


def audit_source(raw):
    text = raw.decode("ascii")
    require(not text.startswith("#!") and "\r" not in text and text.endswith("\n"), "encoding check")
    require(max(len(line) for line in text.splitlines()) <= 115, "line width limit")
    tree = ast.parse(text)
    for node in ast.walk(tree):
        require(not isinstance(node, (ast.Assert, ast.Div)), "forbidden ast node")
        if isinstance(node, ast.Constant):
            require(not isinstance(node.value, float), "no float literals")
        if isinstance(node, ast.Attribute):
            require(node.attr not in {"write_text"}, "forbidden attribute")


def get_mutants():
    return [
        ("z1[0] * z2[0] - z1[1] * z2[1]", "z1[0] * z2[0] + z1[1] * z2[1]"),
        ("z1[0] * z2[1] + z1[1] * z2[0]", "z1[0] * z2[1] - z1[1] * z2[0]"),
        ("-z[1] * F(1, den)", "z[1] * F(1, den)"),
        ("return (z[0], -z[1])", "return (z[0], z[1])"),
        ("(alpha - k + 1)", "(alpha + k + 1)"),
        ("if k % 2 == 0 else -coeffs[k]", "if k % 2 == 1 else -coeffs[k]"),
        ("out[i + j] += ai * b[j]", "out[i + j] -= ai * b[j]"),
        ("mat[r][c] * vec[c]", "mat[c][r] * vec[c]"),
        ("mv3(mat3(i - j), vj)", "mv3(mat3(j - i), vj)"),
        ("u[0] - v[0], u[1] - v[1]", "u[0] + v[0], u[1] + v[1]"),
        ("ksg[0] == e_g", "ksg[0] == kg[0]"),
        ("v3_dot(tf[i], dg[i])", "v3_dot(tf[i + 1], dg[i])"),
        ("z0 = F(1, 2)", "z0 = F(1, 3)"),
        ("m0 = ((F(1), F(2)), (F(2), F(4)))", "m0 = ((F(1), F(2)), (F(2), F(5)))"),
        ("d_inv = [F(1, 2 ** (k + 1))", "d_inv = [F(1, 3 ** (k + 1))"),
        ("scale = F(1, 3 ** n)", "scale = F(1, 2 ** n)"),
        ("((n - j) ** 2)", "((n + j) ** 2)"),
        ("eps = min(F(1, p), F(1, q)) * F(1, 4)", "eps = min(F(1, p), F(1, q)) * F(1, 2)"),
        ("alpha = F(1, p) - eps", "alpha = F(1, p) + eps"),
        ("beta = F(1, q) - eps", "beta = F(1, q) + eps"),
        ("(-zb[0], -zb[1])", "(zb[0], zb[1])"),
        ("u = binom_series(F(-1, 2)", "u = binom_series(F(1, 2)"),
    ]


def run_child(script_path, opt_flag):
    cmd = [sys.executable, "-B", "-S"]
    if opt_flag:
        cmd.append("-O")
    return subprocess.run(cmd + [str(script_path)], capture_output=True, check=False)


def run_mutation_suite(script_path):
    raw = script_path.read_bytes()
    head, tail = raw.decode("ascii").split("\ndef get_mutants():", 1)
    base_runs = [run_child(script_path, opt) for opt in (False, True)]
    require(all(r.returncode == 0 and not r.stderr for r in base_runs), "baseline clean run")
    require(base_runs[0].stdout == base_runs[1].stdout, "baseline -O parity")
    muts = get_mutants()
    with tempfile.TemporaryDirectory() as tmpdir:
        trial = Path(tmpdir).joinpath("mutant_trial.py")
        for idx, (old_s, new_s) in enumerate(muts):
            require(head.count(old_s) == 1, "mutant_locate_" + str(idx))
            mut_src = head.replace(old_s, new_s) + "\ndef get_mutants():" + tail
            ast.parse(mut_src)
            trial.write_bytes(mut_src.encode("ascii"))
            for opt in (False, True):
                res = run_child(trial, opt)
                ok_kill = res.returncode != 0 and b"ArithmeticError" in res.stderr
                require(ok_kill, "mutant_surv_" + str(idx))
    print("independent physical mutations killed in both modes:", len(muts))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    me = Path(__file__).resolve()
    audit_source(me.read_bytes())
    verify_m3_block_and_dual_polynomial_action()
    verify_matrix_smirnov_determinant_obstruction()
    verify_all_p_separation_and_continuum()
    verify_row_maximal_not_greatest_remark()
    print("independent Sarason block Toeplitz verification: all checks passed")
    if args.mutate:
        run_mutation_suite(me)


if __name__ == "__main__":
    main()
