import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction


def require(cond, label):
    if not cond:
        raise RuntimeError("CHECK_FAILED:" + label)


def fdiv(a, b):
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def fpow(x, e):
    res = Fraction(1, 1)
    for _ in range(e):
        res = res * x
    return res


def mat_mul(a, b):
    n = len(a)
    out = []
    for i in range(n):
        row = []
        for j in range(n):
            acc = Fraction(0, 1)
            for k in range(n):
                acc = acc + a[i][k] * b[k][j]
            row.append(acc)
        out.append(row)
    return out


def core_checks():
    # 1. Exact sharpness of spanning-tree factor 4 on 2-state chain
    p2_sym = [
        [Fraction(3, 4), Fraction(1, 4)],
        [Fraction(1, 4), Fraction(3, 4)],
    ]
    pi2_sym = [Fraction(1, 2), Fraction(1, 2)]
    m2 = mat_mul(p2_sym, p2_sym)
    c2 = pi2_sym[0] * m2[0][1]
    require(c2 == Fraction(3, 16), "two_state_c")
    f_vec = [Fraction(1, 1), Fraction(-1, 1)]
    var2 = pi2_sym[0] * pi2_sym[1] * (f_vec[0] - f_vec[1]) * (f_vec[0] - f_vec[1])
    dir2 = c2 * (f_vec[0] - f_vec[1]) * (f_vec[0] - f_vec[1])
    gap2 = fdiv(dir2, var2)
    require(gap2 == Fraction(3, 4), "two_state_exact_gap")
    require(gap2 == 4 * c2, "two_state_factor_four_sharp")

    # 2. 3-state symmetric chain energy over variance and Poincare bound
    p3_sym = [
        [Fraction(3, 4), Fraction(1, 4), Fraction(0, 1)],
        [Fraction(1, 4), Fraction(1, 2), Fraction(1, 4)],
        [Fraction(0, 1), Fraction(1, 4), Fraction(3, 4)],
    ]
    pi3_sym = [Fraction(1, 3), Fraction(1, 3), Fraction(1, 3)]
    m3 = mat_mul(p3_sym, p3_sym)
    q3_01 = pi3_sym[0] * m3[0][1]
    q3_12 = pi3_sym[1] * m3[1][2]
    q3_02 = pi3_sym[0] * m3[0][2]
    require(q3_01 == Fraction(5, 48), "sym3_q01")
    require(q3_12 == Fraction(5, 48), "sym3_q12")
    require(q3_02 == Fraction(1, 48), "sym3_q02")
    c3 = min(q3_01, q3_12, q3_02)
    require(c3 == Fraction(1, 48), "sym3_cmin")
    bound3 = fdiv(4 * c3, Fraction(2, 1))
    require(bound3 == Fraction(1, 24), "sym3_tree_bound")
    # Exact eigenvector (1, 0, -1) for eigenvalue 3 over 4 of P => 9 over 16 of M => gap 7 over 16
    g_vec = [Fraction(1, 1), Fraction(0, 1), Fraction(-1, 1)]
    var3 = Fraction(0, 1)
    dir3 = Fraction(0, 1)
    for i in range(3):
        for j in range(i + 1, 3):
            diff = g_vec[i] - g_vec[j]
            sq = diff * diff
            var3 = var3 + pi3_sym[i] * pi3_sym[j] * sq
            dir3 = dir3 + pi3_sym[i] * m3[i][j] * sq
    gap3 = fdiv(dir3, var3)
    require(gap3 == Fraction(7, 16), "sym3_exact_gap")
    require(gap3 >= bound3, "sym3_poincare_holds")

    # 3. Asymmetric 2-state chain: exact Doob cancellation & 1,250,000x ratio
    p2 = [
        [Fraction(1, 5), Fraction(4, 5)],
        [Fraction(1, 3), Fraction(2, 3)],
    ]
    pi2 = [Fraction(5, 17), Fraction(12, 17)]
    for j in range(2):
        lhs = pi2[0] * p2[0][j] + pi2[1] * p2[1][j]
        require(lhs == pi2[j], "asym2_stationary")
    q_asym2 = Fraction(0, 1)
    for z in range(2):
        num = pi2[0] * p2[0][z] * pi2[1] * p2[1][z]
        q_asym2 = q_asym2 + fdiv(num, pi2[z])
    require(q_asym2 == Fraction(52, 255), "asym2_qm01")
    b2 = Fraction(1, 5)
    flow_lb2 = fdiv(fpow(b2, 5), Fraction(2, 1))
    require(q_asym2 >= flow_lb2, "asym2_flow_lb")
    gap_lb2 = fdiv(2 * fpow(b2, 5), Fraction(2, 1))
    cp_lb2 = fdiv(fpow(b2, 12), Fraction(16, 1))
    require(fdiv(gap_lb2, cp_lb2) == Fraction(1250000, 1), "asym2_ratio")

    # 4. Non-reversible 3-state chain: Doob cancellation & 196,608x ratio
    p3 = [
        [Fraction(1, 2), Fraction(1, 2), Fraction(0, 1)],
        [Fraction(0, 1), Fraction(0, 1), Fraction(1, 1)],
        [Fraction(1, 1), Fraction(0, 1), Fraction(0, 1)],
    ]
    pi3 = [Fraction(1, 2), Fraction(1, 4), Fraction(1, 4)]
    for j in range(3):
        lhs = sum(pi3[i] * p3[i][j] for i in range(3))
        require(lhs == pi3[j], "nonrev3_stationary")
    require(pi3[0] * p3[0][1] != pi3[1] * p3[1][0], "nonrev3_truly_nonrev")
    p3_sq = mat_mul(p3, p3)
    qm = {}
    for x in range(3):
        for y in range(x + 1, 3):
            acc = Fraction(0, 1)
            for z in range(3):
                num = pi3[x] * p3_sq[x][z] * pi3[y] * p3_sq[y][z]
                acc = acc + fdiv(num, pi3[z])
            qm[(x, y)] = acc
    require(qm[(0, 1)] == Fraction(1, 16), "nonrev3_q01")
    require(qm[(0, 2)] == Fraction(3, 32), "nonrev3_q02")
    require(qm[(1, 2)] == Fraction(1, 16), "nonrev3_q12")
    b3 = Fraction(1, 2)
    flow_lb3 = fdiv(fpow(b3, 10), Fraction(3, 1))
    require(min(qm.values()) >= flow_lb3, "nonrev3_flow_lb")
    gap_lb3 = fdiv(2 * fpow(b3, 10), Fraction(12, 1))
    cp_lb3 = fdiv(fpow(b3, 24), Fraction(72, 1))
    require(fdiv(gap_lb3, cp_lb3) == Fraction(196608, 1), "nonrev3_ratio")

    # 5. Exponent strict dominance across (n, k, t) grid
    for n_val, k_val, t_val in [(2, 1, 1), (3, 2, 2), (4, 3, 2), (10, 6, 5)]:
        kp = min(k_val, n_val - 1)
        require(3 * kp + 2 * t_val < 8 * k_val + 4 * t_val, "exp_general")
        require(3 * k_val + 2 * t_val < 8 * k_val + 4 * t_val, "exp_general_raw")
        require(5 * n_val - 5 < 5 * n_val - 2, "exp_kprime_tighter")
        require(5 * n_val - 2 < 12 * n_val, "exp_n_only")
        require(9 * k_val < 18 * k_val, "exp_k_only")


# MUTATION_HARNESS_BEGIN

MUTATIONS = [
    ("c2 == Fraction(3, 16)", "c2 == Fraction(5, 16)"),
    ("gap2 == 4 * c2", "gap2 == 2 * c2"),
    ("bound3 == Fraction(1, 24)", "bound3 == Fraction(1, 12)"),
    ("gap3 == Fraction(7, 16)", "gap3 == Fraction(5, 16)"),
    ("q_asym2 == Fraction(52, 255)", "q_asym2 == Fraction(53, 255)"),
    ("Fraction(1250000, 1)", "Fraction(1250001, 1)"),
    ("qm[(0, 2)] == Fraction(3, 32)", "qm[(0, 2)] == Fraction(1, 16)"),
    ("Fraction(196608, 1)", "Fraction(196609, 1)"),
]


def run_mutations():
    src = pathlib.Path(__file__).read_text(encoding="utf-8")
    head, marker, tail = src.partition("# MUTATION_HARNESS_BEGIN")
    require(marker != "", "mutation_marker")
    killed = 0
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="mut_cp_"))
    try:
        for idx, (old, new) in enumerate(MUTATIONS):
            require(head.count(old) == 1, "unique_anchor_" + str(idx))
            mut_src = head.replace(old, new, 1) + marker + tail
            mfile = pathlib.Path(os.path.join(str(tmp), "m_" + str(idx) + ".py"))
            mfile.write_bytes(mut_src.encode("utf-8"))
            p = subprocess.run(
                [sys.executable, "-B", "-S", str(mfile), "--probe"],
                capture_output=True,
                timeout=30,
            )
            require(p.returncode != 0, "mutant_must_fail_" + str(idx))
            err_txt = p.stderr.decode("utf-8", "replace")
            require("CHECK_FAILED:" in err_txt, "mutant_semantic_" + str(idx))
            killed = killed + 1
    finally:
        for child in tmp.iterdir():
            child.unlink()
        tmp.rmdir()
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    core_checks()
    if "--probe" in sys.argv[1:]:
        print("PROBE_OK")
        return
    killed = run_mutations()
    require(killed == len(MUTATIONS), "all_mutants_killed")
    print("COLES_PAVLOV_2611_10951_VERIFIED mutations=" + str(killed))


if __name__ == "__main__":
    main()
