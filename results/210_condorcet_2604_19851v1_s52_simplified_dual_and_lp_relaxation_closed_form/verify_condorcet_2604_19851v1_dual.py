import itertools
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction


def require(cond, label):
    if not cond:
        raise RuntimeError("CHECK_FAILED:" + label)


def beats_committee(rank_pos, c, comm):
    pc = rank_pos[c]
    for w in comm:
        if pc >= rank_pos[w]:
            return False
    return True


def core_checks():
    for m in range(2, 7):
        perms = list(itertools.permutations(range(m)))
        pos_list = []
        for p in perms:
            pos = [0] * m
            for idx, cand in enumerate(p):
                pos[cand] = idx
            pos_list.append(pos)
        for k in range(1, m):
            comms = list(itertools.combinations(range(m), k))
            legal_pairs = []
            for w in comms:
                wset = set(w)
                for c in range(m):
                    if c not in wset:
                        legal_pairs.append((w, c))
            total_pairs = len(legal_pairs)
            h = m - k
            require(total_pairs == len(comms) * h, "pair_count")
            expected_u = Fraction(1, k + 1)
            n_perms = len(pos_list)
            x_unif = Fraction(1, n_perms)
            y_unif = Fraction(1, h)
            gamma_unif = Fraction(1, total_pairs)
            require(x_unif * n_perms == Fraction(1, 1), "primal_x_simplex")
            require(y_unif * h == Fraction(1, 1), "primal_y_simplex")
            pair_wins = {}
            for pair in legal_pairs:
                pair_wins[pair] = 0
            for pos in pos_list:
                wins = 0
                for pair in legal_pairs:
                    w, c = pair
                    if beats_committee(pos, c, w):
                        wins = wins + 1
                        pair_wins[pair] = pair_wins[pair] + 1
                cov = Fraction(wins, total_pairs)
                require(cov == expected_u, "uniform_cov_" + str(m) + "_" + str(k))
            for q_num in (0, 1, 5):
                q_val = Fraction(q_num, 1)
                opt_formula = expected_u + q_val * (Fraction(1, 1) - Fraction(1, h))
                primal_rhs_min = None
                for pair in legal_pairs:
                    win_prob = x_unif * pair_wins[pair]
                    rhs = win_prob + q_val * (Fraction(1, 1) - y_unif)
                    if primal_rhs_min is None or rhs < primal_rhs_min:
                        primal_rhs_min = rhs
                primal_val = primal_rhs_min
                beta_w = -q_val * gamma_unif
                require(beta_w + q_val * gamma_unif >= Fraction(0, 1), "dual_feas_beta")
                dual_val = (
                    expected_u
                    + beta_w * len(comms)
                    + q_val * gamma_unif * total_pairs
                )
                require(primal_val == opt_formula, "primal_opt")
                require(dual_val == opt_formula, "dual_opt")
                require(primal_val == dual_val, "zero_duality_gap")
                if h == 1:
                    require(dual_val == expected_u, "h1_no_q_growth")
                elif q_num > 0:
                    require(dual_val > expected_u, "hge2_strict_q_growth")

    for p in itertools.permutations(range(4)):
        pos = [0] * 4
        for idx, cand in enumerate(p):
            pos[cand] = idx
        require(not beats_committee(pos, 0, (0, 1)), "internal_never_beats")

    cyc = [(0, 1, 2), (1, 2, 0), (2, 0, 1)]
    cyc_pos = []
    for p in cyc:
        pos = [0, 0, 0]
        for idx, cand in enumerate(p):
            pos[cand] = idx
        cyc_pos.append(pos)
    worst = Fraction(1, 1)
    for w_cand in range(3):
        best_c = Fraction(0, 1)
        for c in range(3):
            if c == w_cand:
                continue
            wins = sum(1 for pos in cyc_pos if beats_committee(pos, c, (w_cand,)))
            prob = Fraction(wins, len(cyc_pos))
            if prob > best_c:
                best_c = prob
        if best_c < worst:
            worst = best_c
    require(worst == Fraction(2, 3), "m3_k1_exact_two_thirds")
    require(worst > Fraction(1, 2), "m3_k1_breaks_simplified_dual")
    arcs = [(0, 1), (1, 2), (2, 0)]
    for p in itertools.permutations(range(3)):
        pos = [0, 0, 0]
        for idx, cand in enumerate(p):
            pos[cand] = idx
        sat = sum(1 for u, v in arcs if pos[u] < pos[v])
        require(sat <= 2, "dir_cycle_cap_two")


# MUTATION_HARNESS_BEGIN

MUTATIONS = [
    ("expected_u = Fraction(1, k + 1)", "expected_u = Fraction(1, k + 2)"),
    ("y_unif = Fraction(1, h)", "y_unif = Fraction(1, h + 1)"),
    ("beta_w = -q_val * gamma_unif", "beta_w = -q_val * gamma_unif * 2"),
    ("rhs = win_prob + q_val * (Fraction(1, 1) - y_unif)", "rhs = win_prob + q_val * y_unif"),
    ("dual_val == expected_u", "dual_val > expected_u"),
    ("not beats_committee(pos, 0, (0, 1))", "beats_committee(pos, 0, (0, 1))"),
    ("worst == Fraction(2, 3)", "worst == Fraction(1, 2)"),
    ("worst > Fraction(1, 2)", "worst <= Fraction(1, 2)"),
    ("sat <= 2", "sat <= 1"),
]


def run_mutations():
    src = pathlib.Path(__file__).read_text(encoding="utf-8")
    head, marker, tail = src.partition("# MUTATION_HARNESS_BEGIN")
    require(marker != "", "mutation_marker")
    killed = 0
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="mut_cond_"))
    try:
        for idx, (old, new) in enumerate(MUTATIONS):
            require(head.count(old) == 1, "unique_anchor_" + str(idx))
            mut_src = head.replace(old, new, 1) + marker + tail
            mfile = pathlib.Path(os.path.join(str(tmp), "m_" + str(idx) + ".py"))
            mfile.write_bytes(mut_src.encode("utf-8"))
            flags = ["-B", "-S", "-O"] if sys.flags.optimize else ["-B", "-S"]
            p = subprocess.run(
                [sys.executable] + flags + [str(mfile), "--probe"],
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
    print("CONDORCET_2604_19851V1_VERIFIED mutations=" + str(killed))


if __name__ == "__main__":
    main()
