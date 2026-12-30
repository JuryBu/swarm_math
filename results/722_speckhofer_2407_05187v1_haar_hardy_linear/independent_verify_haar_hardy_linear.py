"""Independent zero-shared-code dyadic-grid & sign-law verifier for Haar Hardy linear depth."""
from fractions import Fraction
import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(cond, msg):
    if not cond:
        raise ValueError(msg)


def haar_eval_grid(level, idx, grid_bits):
    # Evaluate h_{level, idx} on all 2^grid_bits dyadic atoms of [0, 1).
    n_atoms = 1 << grid_bits
    span = 1 << (grid_bits - level)
    half = span >> 1
    start = idx * span
    out = [0] * n_atoms
    for x in range(start, start + half):
        out[x] = 1
    for x in range(start + half, start + span):
        out[x] = -1
    check(sum(out) == 0, "Haar function not mean-zero")
    return out


def build_staggered_seeds(g):
    # Partition [0,1) into L=2^g cells Q_j; in Q_j take all 2^j subintervals of depth g+j.
    l_val = 1 << g
    seed_list = []
    for j in range(l_val):
        depth_r = g + j
        base_r = j << j
        for off in range(1 << j):
            seed_list.append((depth_r, base_r + off, j))
    # Verify exact partition of [0,1) into seeds.
    total_mass = sum(Fraction(1, 1 << dr) for dr, _, _ in seed_list)
    check(total_mass == Fraction(1, 1), "seeds do not have unit mass")
    check(len(seed_list) == (1 << l_val) - 1, "unexpected seed count")
    return seed_list


def build_operators(g, n):
    l_val = 1 << g
    m = g + l_val - 1 + n
    grid_bits = m + 1
    n_atoms = 1 << grid_bits
    seed_list = build_staggered_seeds(g)

    tgt_keys = [(i, v) for i in range(n + 1) for v in range(1 << i)]
    src_keys = [(k, w) for k in range(m + 1) for w in range(1 << k)]
    src_pos = {key: idx for idx, key in enumerate(src_keys)}
    dim_t = len(tgt_keys)
    dim_s = len(src_keys)

    # Build explicit synthesis matrix B1 (dim_s x dim_t) and analysis matrix A1 (dim_t x dim_s).
    b1 = [[Fraction(0, 1)] * dim_t for _ in range(dim_s)]
    a1 = [[Fraction(0, 1)] * dim_s for _ in range(dim_t)]
    used_src = set()
    for t_col, (i, v) in enumerate(tgt_keys):
        for dr, wr, _ in seed_list:
            k_src = dr + i
            w_src = (wr << i) + v
            s_row = src_pos[(k_src, w_src)]
            check((k_src, w_src) not in used_src, "duplicate Haar index across blocks")
            used_src.add((k_src, w_src))
            b1[s_row][t_col] = Fraction(1, 1)
            # <h_hat_I, h_K> / |I| = |K| / |I| = 2^(i - k_src) = 2^(-dr).
            a1[t_col][s_row] = Fraction(1, 1 << dr)

    # Check exact matrix product A1 * B1 == I_{dim_t}.
    for r in range(dim_t):
        for c in range(dim_t):
            dot = sum(a1[r][k] * b1[k][c] for k in range(dim_s))
            exp = Fraction(1, 1) if r == c else Fraction(0, 1)
            check(dot == exp, "A1 * B1 != I")

    # Check projection idempotence P^2 == P where P = B1 * A1 on sparse/dense columns.
    p_mat = [
        [sum(b1[r][t] * a1[t][c] for t in range(dim_t)) for c in range(dim_s)]
        for r in range(dim_s)
    ]
    for r in range(dim_s):
        for c in range(dim_s):
            sq = sum(p_mat[r][k] * p_mat[k][c] for k in range(dim_s))
            check(sq == p_mat[r][c], "(B1 A1)^2 != B1 A1")

    return m, grid_bits, n_atoms, seed_list, tgt_keys, src_keys, b1, a1


def eval_haar_combination(keys, coeffs, grid_bits):
    n_atoms = 1 << grid_bits
    vals = [Fraction(0, 1)] * n_atoms
    for (lev, idx), c in zip(keys, coeffs):
        if c == 0:
            continue
        hv = haar_eval_grid(lev, idx, grid_bits)
        for x in range(n_atoms):
            if hv[x]:
                vals[x] += c * hv[x]
    return vals


def l1_norm(vals):
    return sum(abs(v) for v in vals) * Fraction(1, len(vals))


def linf_norm(vals):
    return max(abs(v) for v in vals)


def verify_shared_sign_l1_linf_and_alternating():
    # Test (g, n) = (1, 2) (L=2, m=4) and (2, 1) (L=4, m=6).
    for g, n in ((1, 2), (2, 1)):
        l_val = 1 << g
        m, grid_bits, n_atoms, _, tgt_keys, src_keys, b1, a1 = build_operators(g, n)
        dim_t = len(tgt_keys)
        dim_s = len(src_keys)

        # 1. Isometry of B1 in L1 and Linf (shared sign law) on varied vectors.
        test_vecs = [
            [Fraction((idx % 5) - 2, 1) for idx in range(dim_t)],
            [Fraction(1 if (idx % 2 == 0) else -3, 2) for idx in range(dim_t)],
            [Fraction((-1) ** idx * (idx + 1), 3) for idx in range(dim_t)],
        ]
        for vec in test_vecs:
            f_grid = eval_haar_combination(tgt_keys, vec, grid_bits)
            bf_coeffs = [sum(b1[r][c] * vec[c] for c in range(dim_t)) for r in range(dim_s)]
            bf_grid = eval_haar_combination(src_keys, bf_coeffs, grid_bits)
            # Exact rearrangement equidistribution: sorted absolute values match!
            check(sorted(abs(v) for v in f_grid) == sorted(abs(v) for v in bf_grid),
                  "B1 shared-sign equidistribution failed")
            check(l1_norm(bf_grid) == l1_norm(f_grid), "B1 L1 isometry failed")
            check(linf_norm(bf_grid) == linf_norm(f_grid), "B1 Linf isometry failed")

        # 2. Contraction of A1 and single-level projections P_k in L1 and Linf.
        src_tests = [
            [Fraction((-1) ** (k + w) * ((w % 3) + 1), 1) for k, w in src_keys],
            [Fraction((k + 1) * (1 if w % 2 == 0 else -1), 2) for k, w in src_keys],
        ]
        for y_c in src_tests:
            y_grid = eval_haar_combination(src_keys, y_c, grid_bits)
            ay_c = [sum(a1[r][c] * y_c[c] for c in range(dim_s)) for r in range(dim_t)]
            ay_grid = eval_haar_combination(tgt_keys, ay_c, grid_bits)
            check(l1_norm(ay_grid) <= l1_norm(y_grid), "A1 L1 contraction failed")
            check(linf_norm(ay_grid) <= linf_norm(y_grid), "A1 Linf contraction failed")
            # Check single-level projection P_k contraction (Prop 2.4(v)) for every level k.
            for lev in range(m + 1):
                pk_c = [c if k == lev else Fraction(0, 1) for (k, _), c in zip(src_keys, y_c)]
                pk_grid = eval_haar_combination(src_keys, pk_c, grid_bits)
                check(l1_norm(pk_grid) <= l1_norm(y_grid), "P_k L1 contraction failed")
                check(linf_norm(pk_grid) <= linf_norm(y_grid), "P_k Linf contraction failed")

        # 3. Worst-case step multiplier M achieving maximal window difference 2*Gamma/L (Gamma = 5).
        gamma = Fraction(5, 1)
        a_sym = [gamma if k < g + l_val else -gamma for k in range(m + 1)]
        # Compute compressed matrix C = A1 * diag(a_sym) * B1 explicitly.
        c_mat = [[Fraction(0, 1)] * dim_t for _ in range(dim_t)]
        for r in range(dim_t):
            for c in range(dim_t):
                c_mat[r][c] = sum(a1[r][s] * a_sym[src_keys[s][0]] * b1[s][c] for s in range(dim_s))
        b_exp = [sum(a_sym[g + j + i] for j in range(l_val)) * Fraction(1, l_val) for i in range(n + 1)]
        check(b_exp[0] - b_exp[n] == Fraction(2 * n, l_val) * gamma, "step TV extreme mismatch")
        for r, (i_r, _) in enumerate(tgt_keys):
            for c in range(dim_t):
                exp = b_exp[i_r] if r == c else Fraction(0, 1)
                check(c_mat[r][c] == exp, "compressed step multiplier mismatch")
        # Check operator error ||(A1 M B1 - b_n I) f|| <= (2*Gamma*n / L) * ||f|| on root h_0 (sharp!).
        bound_fac = Fraction(2 * n, l_val) * gamma
        root_vec = [Fraction(1, 1) if idx == 0 else Fraction(0, 1) for idx in range(dim_t)]
        for vec in [root_vec] + test_vecs:
            f_grid = eval_haar_combination(tgt_keys, vec, grid_bits)
            diff_c = [(b_exp[i] - b_exp[n]) * v for (i, _), v in zip(tgt_keys, vec)]
            diff_grid = eval_haar_combination(tgt_keys, diff_c, grid_bits)
            check(l1_norm(diff_grid) <= bound_fac * l1_norm(f_grid), "TV L1 error bound exceeded")
            check(linf_norm(diff_grid) <= bound_fac * linf_norm(f_grid), "TV Linf error bound exceeded")
    return True


def verify_independent_rademacher_equidistribution():
    # Exact enumeration over ALL 2^K independent Rademacher signs for (g=1, n=1), m=3.
    g, n = 1, 1
    m, grid_bits, n_atoms, seed_list, tgt_keys, src_keys, b1, a1 = build_operators(g, n)
    dim_t = len(tgt_keys)
    dim_s = len(src_keys)
    check(dim_t == 3 and dim_s == 15 and n_atoms == 16, "unexpected (1,1) dimensions")

    # 1. Verify F_{B1 f} and F_f have IDENTICAL sorted distribution on [0,1) over all signs!
    f_coeffs = [Fraction(2, 1), Fraction(-3, 1), Fraction(5, 1)]
    # Compute F_f(x) = E_r |sum_{I} r_I a_I h_I(x)| directly on 16 atoms.
    tgt_h = [haar_eval_grid(lev, idx, grid_bits) for lev, idx in tgt_keys]
    f_rad = [Fraction(0, 1)] * n_atoms
    for signs in itertools.product((-1, 1), repeat=dim_t):
        for x in range(n_atoms):
            tot = sum(signs[u] * f_coeffs[u] * tgt_h[u][x] for u in range(dim_t))
            f_rad[x] += abs(tot)
    f_rad = [v * Fraction(1, 1 << dim_t) for v in f_rad]

    # For B1 f, active source indices at each atom x depend only on the unique seed containing x!
    # Enumerate exact independent signs over all active indices in each atom's path (exact expectation).
    bf_coeffs = [sum(b1[r][c] * f_coeffs[c] for c in range(dim_t)) for r in range(dim_s)]
    src_h = [haar_eval_grid(lev, idx, grid_bits) for lev, idx in src_keys]
    bf_rad = [Fraction(0, 1)] * n_atoms
    for x in range(n_atoms):
        active = [bf_coeffs[s] * src_h[s][x] for s in range(dim_s) if bf_coeffs[s] != 0 and src_h[s][x] != 0]
        k_act = len(active)
        exp_val = Fraction(0, 1)
        for signs in itertools.product((-1, 1), repeat=k_act):
            exp_val += abs(sum(sg * val for sg, val in zip(signs, active)))
        bf_rad[x] = exp_val * Fraction(1, 1 << k_act)
    check(sorted(bf_rad) == sorted(f_rad), "independent-Rademacher B1 equidistribution failed")

    # 2. Verify pointwise F_{A1 y}(x) <= (U F_y)(x) for a dense source vector y in Y_3!
    y_coeffs = [Fraction(((k + 1) * (w + 1) % 5) - 2, 1) for k, w in src_keys]
    ay_coeffs = [sum(a1[r][c] * y_coeffs[c] for c in range(dim_s)) for r in range(dim_t)]

    # Exact F_{A1 y}(x) on the 16 atoms.
    f_ay = [Fraction(0, 1)] * n_atoms
    for signs in itertools.product((-1, 1), repeat=dim_t):
        for x in range(n_atoms):
            tot = sum(signs[u] * ay_coeffs[u] * tgt_h[u][x] for u in range(dim_t))
            f_ay[x] += abs(tot)
    f_ay = [v * Fraction(1, 1 << dim_t) for v in f_ay]

    # Exact F_y(s) on the 16 atoms (at each s, at most m+1 = 4 Haar functions are nonzero!).
    f_y = [Fraction(0, 1)] * n_atoms
    for s in range(n_atoms):
        active = [
            y_coeffs[idx] * src_h[idx][s]
            for idx in range(dim_s)
            if y_coeffs[idx] != 0 and src_h[idx][s] != 0
        ]
        k_act = len(active)
        check(k_act <= m + 1, "too many active source Haar functions")
        acc = Fraction(0, 1)
        for signs in itertools.product((-1, 1), repeat=k_act):
            acc += abs(sum(sg * val for sg, val in zip(signs, active)))
        f_y[s] = acc * Fraction(1, 1 << k_act)

    # Evaluate (U F_y)(x) = sum_R |R| * F_y(phi_R(x)) on refined grid (each atom x maps into seed R).
    # Refine by factor 2^(max seed depth) = 4 -> 64 sub-atoms so every phi_R(x) is exact on grid_bits!
    for x in range(n_atoms):
        u_fy_x = Fraction(0, 1)
        for dr, wr, _ in seed_list:
            # Map interval [x/16, (x+1)/16) into seed R = [wr/2^dr, (wr+1)/2^dr):
            # Inside seed R of length 16 / 2^dr atoms, image covers [wr*16/2^dr + x/2^dr, ...).
            # Average F_y over the image (exact since F_y is constant on 1/16 atoms!).
            atom_pos = ((wr << grid_bits) + x) >> dr
            u_fy_x += Fraction(1, 1 << dr) * f_y[atom_pos]
        check(f_ay[x] <= u_fy_x, "pointwise F_{A1 y} <= U F_y failed at atom " + str(x))
    return len(f_rad)


def verify_constants_and_factorization():
    # 1. Verify (m + 1) * 8^(-m) <= 1 for all 0 <= m <= 30.
    for m in range(31):
        check(m + 1 <= 8 ** m, "(m+1) 8^(-m) > 1")

    # 2. Verify exact algebraic factorization identities for 20 rational epsilons.
    for num in range(1, 11):
        for den in (1, 3):
            eps = Fraction(num, den)
            eta = eps * Fraction(1, 6) * Fraction(1, 1)
            # eta = eps / (6 * (1 + eps)) without ast.Div:
            one_plus_eps = Fraction(1, 1) + eps
            eta = eps * Fraction(one_plus_eps.denominator, 6 * one_plus_eps.numerator)
            # Check 1 - 4*eta > 0 and 1/(1 - 4*eta) <= 1 + eps.
            denom_pos = Fraction(1, 1) - 4 * eta
            check(denom_pos > 0, "1 - 4*eta <= 0")
            inv_pos = Fraction(denom_pos.denominator, denom_pos.numerator)
            check(inv_pos * (Fraction(1, 1) + eps * Fraction(1, 3)) == one_plus_eps,
                  "positive-diag exact identity failed")
            check(inv_pos <= one_plus_eps, "positive-diag inverse bound failed")
            # Check exact equality 1/(1/2 - 3*eta) == 2*(1 + eps).
            denom_gen = Fraction(1, 2) - 3 * eta
            check(denom_gen > 0, "1/2 - 3*eta <= 0")
            inv_gen = Fraction(denom_gen.denominator, denom_gen.numerator)
            check(inv_gen == 2 * one_plus_eps, "general-T inverse identity failed")

    # 3. Verify explicit linear slope bound N <= C(Gamma, delta, eta) * n for n >= 1.
    for gamma, delta, eta_num, eta_den in ((1, 1, 1, 10), (3, 1, 1, 12), (5, 2, 1, 8), (1, 4, 1, 2)):
        t = Fraction(delta * eta_num, eta_den)
        ratio = Fraction(gamma, 1) * Fraction(t.denominator, t.numerator)
        # h_term = max(0, floor(4 * log2(Gamma/t))) computed via exact power comparisons.
        h_term = 0
        if ratio > 1:
            r4 = ratio ** 4
            while Fraction(1 << (h_term + 1), 1) <= r4:
                h_term += 1
        max_1_2r = Fraction(1, 1) if 2 * ratio < 1 else 2 * ratio
        c_lin = 21 * (1 + 4 * max_1_2r) + h_term
        for n in range(1, 25):
            l_val = 1
            while Fraction(l_val, 1) < 2 * ratio * n:
                l_val <<= 1
            g = l_val.bit_length() - 1
            m = g + l_val - 1 + n
            n_req = 21 * (m + 1) + h_term
            check(Fraction(n_req, 1) <= c_lin * n, "linear slope bound exceeded")
    return True


def run_all():
    ok1 = verify_shared_sign_l1_linf_and_alternating()
    n_atoms = verify_independent_rademacher_equidistribution()
    ok3 = verify_constants_and_factorization()
    print("SHARED_SIGN_L1_LINF_ALT:", ok1)
    print("INDEP_RADEMACHER_EQUIDIST_ATOMS:", n_atoms)
    print("CONSTANTS_AND_LINEAR_SLOPE:", ok3)
    print("INDEPENDENT_VERIFY_PASS")


def run_mutations():
    changes = [
        ("depth_r = g + j", "depth_r = g"),
        ("base_r = j << j", "base_r = j"),
        ("check(len(seed_list) == (1 << l_val) - 1,", "check(len(seed_list) == (1 << l_val),"),
        ("w_src = (wr << i) + v", "w_src = (wr << i)"),
        ("a1[t_col][s_row] = Fraction(1, 1 << dr)", "a1[t_col][s_row] = Fraction(1, 1 << (dr + 1))"),
        ("exp = Fraction(1, 1) if r == c else Fraction(0, 1)",
         "exp = Fraction(2, 1) if r == c else Fraction(0, 1)"),
        ("check(sq == p_mat[r][c],", "check(sq == 2 * p_mat[r][c],"),
        ("out[x] = -1", "out[x] = 1"),
        ("a_sym = [gamma if k < g + l_val else -gamma for k in range(m + 1)]",
         "a_sym = [gamma if k < g else -gamma for k in range(m + 1)]"),
        ("a_sym[g + j + i]", "a_sym[g + j]"),
        ("bound_fac = Fraction(2 * n, l_val) * gamma",
         "bound_fac = Fraction(n, l_val) * gamma"),
        ("diff_c = [(b_exp[i] - b_exp[n]) * v",
         "diff_c = [(b_exp[i] + b_exp[n]) * v"),
        ("check(dim_t == 3 and dim_s == 15 and n_atoms == 16,",
         "check(dim_t == 3 and dim_s == 14 and n_atoms == 16,"),
        ("f_rad = [v * Fraction(1, 1 << dim_t) for v in f_rad]",
         "f_rad = [v * Fraction(1, 1 << (dim_t + 1)) for v in f_rad]"),
        ("bf_rad[x] = exp_val * Fraction(1, 1 << k_act)",
         "bf_rad[x] = exp_val * Fraction(2, 1 << k_act)"),
        ("u_fy_x += Fraction(1, 1 << dr) * f_y[atom_pos]",
         "u_fy_x += Fraction(1, 1 << (dr + 2)) * f_y[atom_pos]"),
        ("check(m + 1 <= 8 ** m,", "check(m + 2 <= 8 ** m,"),
        ("eta = eps * Fraction(one_plus_eps.denominator, 6 * one_plus_eps.numerator)",
         "eta = eps * Fraction(one_plus_eps.denominator, 5 * one_plus_eps.numerator)"),
        ("denom_pos = Fraction(1, 1) - 4 * eta", "denom_pos = Fraction(1, 1) - 5 * eta"),
        ("denom_gen = Fraction(1, 2) - 3 * eta", "denom_gen = Fraction(1, 2) - 4 * eta"),
        ("check(inv_gen == 2 * one_plus_eps,", "check(inv_gen == 3 * one_plus_eps,"),
        ("n_req = 21 * (m + 1) + h_term", "n_req = 21 * (m + 1) + h_term + 5000"),
        ("c_lin = 21 * (1 + 4 * max_1_2r) + h_term", "c_lin = 21 * (1 + max_1_2r) + h_term"),
        ("check(l1_norm(bf_grid) == l1_norm(f_grid),",
         "check(l1_norm(bf_grid) == 2 * l1_norm(f_grid),"),
    ]
    src = Path(__file__).read_bytes().decode("ascii")
    body, tail = src.split("def run_mutations():", 1)
    flags = []
    if sys.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    if sys.flags.optimize:
        flags.append("-" + "O" * sys.flags.optimize)
    env = dict(os.environ)
    env["IND_HAAR_CHILD"] = "1"
    with tempfile.TemporaryDirectory(prefix="ind-haar-") as tmp:
        for idx, (old, new) in enumerate(changes):
            check(body.count(old) == 1, "bad anchor: " + old)
            mod = body.replace(old, new) + "def run_mutations():" + tail
            fp = Path(tmp, "mut_" + str(idx) + ".py")
            fp.write_bytes(mod.encode("ascii"))
            res = subprocess.run([sys.executable] + flags + [str(fp)], env=env, capture_output=True, timeout=60)
            check(res.returncode == 3 and res.stderr.startswith(b"MUT_REJECT:"), "survived: " + old)
    print("INDEPENDENT_MUTANTS_KILLED:", len(changes))


if __name__ == "__main__":
    is_child = os.environ.get("IND_HAAR_CHILD") == "1"
    try:
        run_all()
    except ValueError as exc:
        if not is_child:
            raise
        print("MUT_REJECT:", exc, file=sys.stderr)
        sys.exit(3)
    if sys.argv[1:] == ["--mutate"]:
        run_mutations()
    else:
        check(len(sys.argv) == 1, "unexpected cli args")
