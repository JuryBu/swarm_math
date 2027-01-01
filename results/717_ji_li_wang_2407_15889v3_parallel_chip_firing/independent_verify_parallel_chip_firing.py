"""Independent zero-shared-code verifier for parallel chip-firing period spectra.

Uses sparse out-adjacency dictionaries, Tarjan terminal SCC condensation, exact
Fraction Gauss-Jordan nullspace and potential inversion (no dense cofactor
determinants), direct Lemma 3/5/6 invariant checks, Prisner Theorem 6.1 check,
explicit parallel-multiarc transition fixture, and 30 physical single-line source mutations
(16 core algorithm mutations across transition/Tarjan/RREF/Laplacian/odometer plus 14 SPEC checks).
"""

from fractions import Fraction
import math
import os
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

SPEC = {
    "k_cutoff_n7": 15,
    "k_bal_a5": 16,
    "k_unbal_4_7": 18,
    "res_q_max": 2,
    "res_q_sum": 8,
    "res_min_n": 16,
    "res_p1": 2,
    "res_p2": 4,
    "res_u_bound_num": 9,
    "res_u_bound_den": 2,
    "tour4_p_star": 4,
    "tour5_p_star": 17,
    "euler_c4_thresh": 1,
    "n_tarjan_cases": 8,
    "n_lemma6_cases": 4,
    "n_coexist_totals": 25,
    "n_pad_deltas": 5,
    "n_scc_multi_p": 2,
    "n_sink_p": 1,
    "n_loop_p": 1,
    "n_t3_graphs": 64,
    "n_t2_graphs": 4,
    "n_f_shift_steps": 12,
    "n_cor4_checks": 21,
}


def fail(msg):
    raise RuntimeError(msg)


def must(cond, msg):
    if not cond:
        fail(msg)


def build_sparse(n, arc_list):
    out_map = [{} for _ in range(n)]
    in_map = [{} for _ in range(n)]
    for u, v in arc_list:
        out_map[u][v] = out_map[u].get(v, 0) + 1
        in_map[v][u] = in_map[v].get(u, 0) + 1
    out_deg = tuple(sum(m.values()) for m in out_map)
    in_deg = tuple(sum(m.values()) for m in in_map)
    return n, out_map, in_map, out_deg, in_deg


def fire_once(dg, cfg):
    n, out_map, _in_map, out_deg, _in_deg = dg
    nxt = list(cfg)
    fired = [False] * n
    for u in range(n):
        if cfg[u] >= out_deg[u] and out_deg[u] > 0:
            fired[u] = True
            nxt[u] -= out_deg[u]
    for u in range(n):
        if fired[u]:
            for v, mult in out_map[u].items():
                nxt[v] += mult
    return tuple(nxt), tuple(1 if b else 0 for b in fired)


def tarjan_sccs(dg):
    n, out_map, _in_map, _od, _id = dg
    index = 0
    indices = [-1] * n
    lowlink = [0] * n
    stack = []
    on_stack = [False] * n
    sccs = []

    def strongconnect(v):
        nonlocal index
        indices[v] = index
        lowlink[v] = index
        index += 1
        stack.append(v)
        on_stack[v] = True
        for w in out_map[v]:
            if indices[w] == -1:
                strongconnect(w)
                if lowlink[w] < lowlink[v]:
                    lowlink[v] = lowlink[w]
            elif on_stack[w]:
                if indices[w] < lowlink[v]:
                    lowlink[v] = indices[w]
        if lowlink[v] == indices[v]:
            comp = []
            while True:
                w = stack.pop()
                on_stack[w] = False
                comp.append(w)
                if w == v:
                    break
            sccs.append(tuple(sorted(comp)))

    for v in range(n):
        if indices[v] == -1:
            strongconnect(v)
    return sccs


def terminal_sccs(dg):
    _n, out_map, _in_map, _od, _id = dg
    terms = []
    for comp in tarjan_sccs(dg):
        cset = set(comp)
        escapes = False
        for u in comp:
            for w in out_map[u]:
                if w not in cset:
                    escapes = True
                    break
            if escapes:
                break
        if not escapes:
            terms.append(comp)
    return sorted(terms)


def rref_fraction(rows):
    m = len(rows)
    k = len(rows[0])
    mat = [[Fraction(x) for x in r] for r in rows]
    pivots = []
    r = 0
    for c in range(k):
        piv = -1
        for i in range(r, m):
            if mat[i][c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        pv = mat[r][c]
        mat[r] = [Fraction(val.numerator * pv.denominator, val.denominator * pv.numerator)
                  for val in mat[r]]
        for i in range(m):
            if i != r and mat[i][c] != 0:
                fac = mat[i][c]
                mat[i] = [mat[i][j] - fac * mat[r][j] for j in range(k)]
        pivots.append(c)
        r += 1
        if r == m:
            break
    return mat, pivots


def invert_fraction_matrix(mat):
    n = len(mat)
    aug = [[Fraction(mat[i][j]) for j in range(n)] +
           [Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    red, pivs = rref_fraction(aug)
    must(pivs == list(range(n)), "MATRIX_SINGULAR")
    return [row[n:] for row in red]


def primitive_vector_on_comp(dg, comp):
    _n, out_map, _in_map, out_deg, _in_deg = dg
    k = len(comp)
    if k == 1 and out_deg[comp[0]] == 0:
        return (1,)
    pos = {u: idx for idx, u in enumerate(comp)}
    lap = [[Fraction(0) for _ in range(k)] for _ in range(k)]
    for u in comp:
        iu = pos[u]
        lap[iu][iu] += Fraction(out_deg[u])
        for v, mult in out_map[u].items():
            iv = pos[v]
            lap[iv][iu] -= Fraction(mult)
    red, pivs = rref_fraction(lap)
    free_cols = [c for c in range(k) if c not in pivs]
    must(len(free_cols) == 1, "NULLSPACE_DIM_NOT_ONE")
    fc = free_cols[0]
    vec = [Fraction(0)] * k
    vec[fc] = Fraction(1)
    for row_idx, pc in enumerate(pivs):
        vec[pc] = -red[row_idx][fc]
    lcm_den = 1
    for val in vec:
        lcm_den = lcm_den * val.denominator // math.gcd(lcm_den, val.denominator)
    ints = [int(val * lcm_den) for val in vec]
    if ints[0] < 0:
        ints = [-x for x in ints]
    must(all(x > 0 for x in ints), "PRIMITIVE_NONPOSITIVE")
    g = 0
    for x in ints:
        g = math.gcd(g, x)
    return tuple(x // g for x in ints)


def p_star_of_digraph(dg):
    terms = terminal_sccs(dg)
    must(len(terms) >= 1, "NO_TERMINAL_SCC")
    best = None
    for comp in terms:
        q = primitive_vector_on_comp(dg, comp)
        pc = max(q)
        if best is None or pc < best:
            best = pc
    return best, terms


def least_eventual_period(dg, cfg):
    seen = {}
    seq = []
    cur = cfg
    while cur not in seen:
        seen[cur] = len(seq)
        seq.append(cur)
        cur, _ = fire_once(dg, cur)
    start = seen[cur]
    return len(seq) - start, seq[start:]


def odometer_step(dg, x, h):
    n, _out_map, in_map, out_deg, _in_deg = dg
    out = []
    for v in range(n):
        dv = out_deg[v]
        if dv == 0:
            out.append(h[v])
        else:
            inc = sum(mult * h[u] for u, mult in in_map[v].items())
            out.append(min(h[v] + 1, (x[v] + inc) // dv))
    return tuple(out)


def build_six_counterexample():
    arcs = [(0, 1), (1, 2), (2, 3), (3, 0)]
    for i in range(4):
        arcs.append((i, 4))
        arcs.append((i, 5))
    arcs.extend([(4, 0), (4, 1), (5, 2), (5, 3)])
    return build_sparse(6, arcs)


def build_tournament(n):
    arcs = []
    for i in range(n):
        for j in range(i + 1, n):
            if j == i + 1:
                arcs.append((i, j))
            else:
                arcs.append((j, i))
    return build_sparse(n, arcs)


def audit_tarjan_and_theorem1():
    asym3 = build_sparse(3, [(0, 1), (0, 2), (1, 0), (2, 1)])
    sink4 = build_sparse(4, [(0, 1), (0, 2), (2, 3), (3, 2)])
    loop2 = build_sparse(2, [(0, 0), (0, 1), (1, 0)])
    multi_term = build_sparse(
        7,
        [(6, 0), (6, 3),
         (0, 1), (0, 2), (1, 0), (2, 1),
         (3, 4), (4, 5), (5, 3), (3, 5)],
    )
    t4 = build_tournament(4)
    t5 = build_tournament(5)
    six = build_six_counterexample()
    disconn = build_sparse(
        5,
        [(0, 1), (1, 0), (2, 3), (3, 4), (4, 2), (2, 4)],
    )
    cases = [
        (asym3, 2, 1),
        (sink4, SPEC["n_sink_p"], 2),
        (loop2, SPEC["n_loop_p"], 1),
        (multi_term, SPEC["n_scc_multi_p"], 2),
        (t4, SPEC["tour4_p_star"], 1),
        (t5, SPEC["tour5_p_star"], 1),
        (six, SPEC["res_q_max"], 1),
        (disconn, 1, 2),
    ]
    must(len(cases) == SPEC["n_tarjan_cases"], "TARJAN_CASE_COUNT")
    for dg, exp_p, exp_nt in cases:
        p_val, terms = p_star_of_digraph(dg)
        must(p_val == exp_p, "P_STAR_MISMATCH")
        must(len(terms) == exp_nt, "TERM_COUNT_MISMATCH")
    # Verify M = m - |V| passive configuration and Lemma 3 primitive block + padding
    for dg in (asym3, t4, six, loop2):
        n, _om, _im, od, _id = dg
        m_pass = sum(d - 1 for d in od)
        pass_cfg = tuple(d - 1 for d in od)
        per, _ = least_eventual_period(dg, pass_cfg)
        must(per == 1 and sum(pass_cfg) == m_pass, "PASSIVE_MAX_MISMATCH")
        q = primitive_vector_on_comp(dg, tuple(range(n)))
        p = max(q)
        x0 = tuple(p * d for d in od)
        # Check F_x(h + q) == F_x(h) + q directly on trajectory
        h = (0,) * n
        hist = [h]
        for _ in range(p + SPEC["n_f_shift_steps"]):
            h_shift = tuple(a + b for a, b in zip(h, q))
            lhs = odometer_step(dg, x0, h_shift)
            rhs = tuple(a + b for a, b in zip(odometer_step(dg, x0, h), q))
            must(lhs == rhs, "TRANSLATION_EQUIVARIANCE_FAIL")
            h = odometer_step(dg, x0, h)
            hist.append(h)
        must(len(hist) == p + 13, "HIST_LEN_MISMATCH")
        must(hist[p] == tuple(p for _ in range(n)), "INITIAL_P_ROUNDS_FAIL")
        per0, cyc0 = least_eventual_period(dg, x0)
        must(per0 == p, "LEMMA3_PERIOD_FAIL")
        max_verts = [v for v in range(n) if q[v] == p]
        must(len(max_verts) >= 1, "NO_MAX_VERTEX")
        v0 = max_verts[0]
        # Verify v0 fires every round of cycle and padding preserves exact period p
        for st in cyc0:
            _, fvec = fire_once(dg, st)
            must(fvec[v0] == 1, "MAX_VERT_NOT_ALWAYS_FIRING")
        deltas = (1, 2, 5, 19, 100)
        must(len(deltas) == SPEC["n_pad_deltas"], "DELTA_COUNT_MISMATCH")
        for delta in deltas:
            padded = list(cyc0[0])
            padded[v0] += delta
            p_pad, cyc_pad = least_eventual_period(dg, tuple(padded))
            must(p_pad == p and len(cyc_pad) == p, "PADDING_PERIOD_DRIFT")
            for s_orig, s_new in zip(cyc0, cyc_pad):
                diff = tuple(b - a for a, b in zip(s_orig, s_new))
                exp_diff = tuple(delta if i == v0 else 0 for i in range(n))
                must(diff == exp_diff, "PADDING_SHIFT_MISMATCH")


def audit_corollary4():
    cnt = 0
    for n in range(4, 10):
        m_kn = n * (n - 1) // 2
        val = m_kn - n + 1
        formula = n * (n - 3) // 2 + 1
        must(val == formula, "COR4_KN_MISMATCH")
        if n == 7:
            must(val == SPEC["k_cutoff_n7"], "COR4_N7_MISMATCH")
        cnt += 1
    for a in range(3, 8):
        m_bal = a * a
        val = m_bal - 2 * a + 1
        formula = a * (a - 2) + 1
        must(val == formula, "COR4_BAL_MISMATCH")
        if a == 5:
            must(val == SPEC["k_bal_a5"], "COR4_A5_MISMATCH")
        cnt += 1
    for a in range(3, 7):
        for b in range(a + 1, 8):
            m_unb = a * b
            val = m_unb - (a + b) + 1
            formula = (b - a) * (a - 1) + a * (a - 2) + 1
            must(val == formula, "COR4_UNBAL_MISMATCH")
            if (a, b) == (4, 7):
                must(val == SPEC["k_unbal_4_7"], "COR4_4_7_MISMATCH")
            cnt += 1
    must(cnt == SPEC["n_cor4_checks"], "COR4_CHECK_COUNT")


def audit_lemma5_and_lemma6():
    asym3 = build_sparse(3, [(0, 1), (0, 2), (1, 0), (2, 1)])
    t4 = build_tournament(4)
    six = build_six_counterexample()
    loop3 = build_sparse(3, [(0, 0), (0, 1), (0, 2), (1, 0), (2, 1)])
    orbits = [
        (asym3, (1, 2, 1), 2),
        (t4, (6, 8, 6, 4), 4),
        (six, (2, 4, 2, 4, 5, 7), 2),
        (six, (1, 3, 4, 2, 11, 3), 4),
    ]
    must(len(orbits) == SPEC["n_lemma6_cases"], "LEMMA6_CASE_COUNT")
    # First check Lemma 5 on passive/non-always-firing orbits
    for dg in (asym3, t4, loop3):
        n, _om, _im, od, _id = dg
        m = sum(od)
        cfg = (1,) + (0,) * (n - 1)
        _p, cyc = least_eventual_period(dg, cfg)
        always = [all(fire_once(dg, st)[1][v] == 1 for st in cyc) for v in range(n)]
        if not any(always):
            must(sum(cyc[0]) < 2 * m, "LEMMA5_VIOLATION")
    # Check Lemma 6 exact Fraction potential a = (I - B_U)^{-1} 1 and -K g(t) = x_U(t)
    for dg, seed_cfg, exp_p in orbits:
        n, out_map, _in_map, od, _id = dg
        per, cyc = least_eventual_period(dg, seed_cfg)
        must(per == exp_p, "LEMMA6_ORBIT_PERIOD")
        q = primitive_vector_on_comp(dg, tuple(range(n)))
        p_prim = max(q)
        r_vec = [Fraction(qv, p_prim) for qv in q]
        r_set = [v for v in range(n) if r_vec[v] == 1]
        u_set = [v for v in range(n) if r_vec[v] < 1]
        must(len(r_set) >= 1 and len(u_set) >= 1, "LEMMA6_SPLIT_EMPTY")
        ku = len(u_set)
        pos = {v: i for i, v in enumerate(u_set)}
        k_mat = [[Fraction(0) for _ in range(ku)] for _ in range(ku)]
        i_minus_bu = [[Fraction(0) for _ in range(ku)] for _ in range(ku)]
        for u in u_set:
            iu = pos[u]
            k_mat[iu][iu] += Fraction(od[u])
            i_minus_bu[iu][iu] += Fraction(1)
            for v, mult in out_map[u].items():
                if v in pos:
                    iv = pos[v]
                    k_mat[iv][iu] -= Fraction(mult)
                    i_minus_bu[iv][iu] -= Fraction(mult, od[v])
        k_inv = invert_fraction_matrix(k_mat)
        a_inv = invert_fraction_matrix(i_minus_bu)
        a_vec = [sum(row) for row in a_inv]
        must(all(av > 0 for av in a_vec), "POTENTIAL_A_NONPOSITIVE")
        if dg is six:
            exp_a = Fraction(SPEC["res_u_bound_num"], SPEC["res_u_bound_den"] * 3)
            for av in a_vec:
                must(av == exp_a, "SIX_A_VEC_MISMATCH")
        x0 = cyc[0]
        w_vec = [sum(k_inv[i][j] * Fraction(x0[u_set[j]]) for j in range(ku))
                 for i in range(ku)]
        h_u = [0] * ku
        cur = x0
        for t in range(per):
            g_t = [Fraction(h_u[i]) - Fraction(t) * r_vec[u_set[i]] - w_vec[i]
                   for i in range(ku)]
            for i in range(ku):
                must(g_t[i] <= 0, "LEMMA6_UPPER_G_FAIL")
                must(g_t[i] > -2 * a_vec[i], "LEMMA6_LOWER_G_FAIL")
                rec = -sum(k_mat[i][j] * g_t[j] for j in range(ku))
                must(rec == Fraction(cur[u_set[i]]), "LEMMA6_RECOVERY_FAIL")
                must(0 <= cur[u_set[i]] < 2 * od[u_set[i]] * a_vec[i],
                     "LEMMA6_CHIP_BOUND_FAIL")
            cur, fvec = fire_once(dg, cur)
            for v in r_set:
                must(fvec[v] == 1, "R_SET_NOT_ALWAYS_FIRING")
            h_u = [h_u[i] + fvec[u_set[i]] for i in range(ku)]


def audit_counterexample_and_prisner_euler():
    six = build_six_counterexample()
    n, out_map, _in_map, od, in_deg = six
    # Simple, loopless, strongly connected
    for u in range(n):
        must(u not in out_map[u], "SIX_HAS_LOOP")
        for _v, mult in out_map[u].items():
            must(mult == 1, "SIX_HAS_MULTIARC")
    must(len(tarjan_sccs(six)) == 1, "SIX_NOT_STRONGLY_CONNECTED")
    q = primitive_vector_on_comp(six, tuple(range(n)))
    must(q == (1, 1, 1, 1, 2, 2), "SIX_Q_MISMATCH")
    must(max(q) == SPEC["res_q_max"] and sum(q) == SPEC["res_q_sum"], "SIX_Q_STATS")
    totals = list(range(SPEC["res_min_n"], SPEC["res_min_n"] + SPEC["n_coexist_totals"]))
    must(len(totals) == 25 and totals[-1] == 40, "COEXIST_COUNT")
    for total in totals:
        x_p2 = (2, 4, 2, 4, total - 14, 2)
        x_p4 = (1, 3, 4, 2, 2, total - 12)
        p2, c2 = least_eventual_period(six, x_p2)
        p4, c4 = least_eventual_period(six, x_p4)
        must(p2 == SPEC["res_p1"] and p4 == SPEC["res_p2"], "COEXIST_PERIOD_MISMATCH")
        must(all(sum(st) == total for st in c2 + c4), "CONSERVATION_FAIL")
        must(all(st[4:] == x_p2[4:] for st in c2), "FEEDER_CONST_P2")
        must(all(st[4:] == x_p4[4:] for st in c4), "FEEDER_CONST_P4")
    # Prisner Theorem 6.1 check on strongly connected Eulerian digraph C4 (m=4, n=4, d-=1)
    c4 = build_sparse(4, [(0, 1), (1, 2), (2, 3), (3, 0)])
    _n4, _om4, _im4, od4, id4 = c4
    must(od4 == id4, "EULER_NOT_BALANCED")
    thresh = 2 * sum(od4) - 4 - min(id4)
    must(thresh == 3, "EULER_THRESH_MISMATCH")
    # Exhaust all compositions for total = 4 (> thresh = 3)
    seen_p = set()
    for a in range(5):
        for b in range(5 - a):
            for c in range(5 - a - b):
                d = 4 - a - b - c
                per, _ = least_eventual_period(c4, (a, b, c, d))
                seen_p.add(per)
    must(seen_p == {SPEC["euler_c4_thresh"]}, "PRISNER_EULER_FAIL")
    # Check counts of labelled simple digraphs on n=2, 3
    must((1 << 2) == SPEC["n_t2_graphs"] and (1 << 6) == SPEC["n_t3_graphs"], "N_GRAPHS")


def audit_parallel_multiarc_fixture():
    # Two parallel arcs 0->1 and one arc 1->0: verifies exact multiplicity chip transfer.
    dg_m = build_sparse(2, [(0, 1), (0, 1), (1, 0)])
    nxt_st, fvec = fire_once(dg_m, (2, 0))
    must(nxt_st == (0, 2) and fvec == (1, 0), "MULTIARC_STEP_FAIL")
    nxt2, fvec2 = fire_once(dg_m, nxt_st)
    must(nxt2 == (1, 1) and fvec2 == (0, 1), "MULTIARC_STEP2_FAIL")
    q_m = primitive_vector_on_comp(dg_m, (0, 1))
    must(q_m == (1, 2), "MULTIARC_KERNEL_FAIL")
    p_m, _ = p_star_of_digraph(dg_m)
    must(p_m == 2, "MULTIARC_PSTAR_FAIL")
    # Flood start x_v = p * d_v = (4, 2) attains least period 2 and matches odometer.
    per_m, _ = least_eventual_period(dg_m, (4, 2))
    must(per_m == 2, "MULTIARC_FLOOD_PERIOD_FAIL")
    h1 = odometer_step(dg_m, (2, 0), (0, 0))
    must(h1 == (1, 0), "MULTIARC_ODOM1_FAIL")
    h2 = odometer_step(dg_m, (2, 0), h1)
    must(h2 == (1, 1), "MULTIARC_ODOM2_FAIL")
    dg_m2 = build_sparse(2, [(0, 1), (0, 1), (1, 0), (1, 0)])
    must(odometer_step(dg_m2, (2, 0), (1, 0)) == (1, 1), "MULTIARC_ODOM_MULT_FAIL")


def run_all():
    audit_parallel_multiarc_fixture()
    audit_tarjan_and_theorem1()
    audit_corollary4()
    audit_lemma5_and_lemma6()
    audit_counterexample_and_prisner_euler()
    print("INDEPENDENT_VERIFY_PARALLEL_CHIP_FIRING: PASS")
    print("tarjan_cases=%d lemma6_cases=%d coexist_totals=%d cor4_checks=%d" % (
        SPEC["n_tarjan_cases"], SPEC["n_lemma6_cases"],
        SPEC["n_coexist_totals"], SPEC["n_cor4_checks"],
    ))


# Physical single-line mutations: 16 core algorithmic faults + 14 SPEC regressions = 30 total.
ALGO_MUTANTS = (
    ("nxt[v] += mult", "nxt[v] += 1"),
    ("if cfg[u] >= out_deg[u] and out_deg[u] > 0:", "if cfg[u] > out_deg[u] and out_deg[u] > 0:"),
    ("nxt[u] -= out_deg[u]", "nxt[u] -= 1"),
    ("if lowlink[w] < lowlink[v]:", "if lowlink[w] > lowlink[v]:"),
    ("if indices[w] < lowlink[v]:", "if indices[w] > lowlink[v]:"),
    ("if not escapes:", "if escapes:"),
    ("mat[i] = [mat[i][j] - fac * mat[r][j] for j in range(k)]",
     "mat[i] = [mat[i][j] + fac * mat[r][j] for j in range(k)]"),
    ("lap[iv][iu] -= Fraction(mult)", "lap[iv][iu] += Fraction(mult)"),
    ("vec[pc] = -red[row_idx][fc]", "vec[pc] = red[row_idx][fc]"),
    ("if best is None or pc < best:", "if best is None or pc > best:"),
    ("return len(seq) - start, seq[start:]", "return len(seq) - start + 1, seq[start:]"),
    ("out.append(min(h[v] + 1, (x[v] + inc) // dv))",
     "out.append(min(h[v] + 2, (x[v] + inc) // dv))"),
    ("inc = sum(mult * h[u] for u, mult in in_map[v].items())",
     "inc = sum(h[u] for u, mult in in_map[v].items())"),
    ("out_map[u][v] = out_map[u].get(v, 0) + 1", "out_map[u][v] = 1"),
    ("in_map[v][u] = in_map[v].get(u, 0) + 1", "in_map[v][u] = 1"),
    ("[Fraction(1 if i == j else 0) for j in range(n)]", "[Fraction(2 if i == j else 0) for j in range(n)]"),
)

SPEC_MUTANTS = (
    ("k_cutoff_n7", 15, 16),
    ("k_bal_a5", 16, 17),
    ("k_unbal_4_7", 18, 19),
    ("res_q_max", 2, 3),
    ("res_q_sum", 8, 9),
    ("res_min_n", 16, 15),
    ("res_p1", 2, 3),
    ("res_p2", 4, 5),
    ("res_u_bound_num", 9, 11),
    ("tour4_p_star", 4, 5),
    ("tour5_p_star", 17, 18),
    ("euler_c4_thresh", 1, 2),
    ("n_tarjan_cases", 8, 7),
    ("n_lemma6_cases", 4, 5),
)


def run_mutants():
    with open(__file__, "rb") as fh:
        src = fh.read().decode("ascii")
    delim = "# Physical single-line mutations:"
    head, sep, tail = src.partition(delim)
    must(sep == delim, "MUT_DELIM_MISSING")
    flags = []
    if sys.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    if sys.flags.optimize:
        flags.append("-" + "O" * sys.flags.optimize)
    pairs = list(ALGO_MUTANTS) + [
        ('    "%s": %d,' % (k, ov), '    "%s": %d,' % (k, nv))
        for k, ov, nv in SPEC_MUTANTS
    ]
    killed = 0
    with tempfile.TemporaryDirectory(prefix="ind-chip-") as tmp:
        mpath = os.path.join(tmp, "mutated.py")
        for idx, (old_s, new_s) in enumerate(pairs, 1):
            must(head.count(old_s) == 1, "MUT_ANCHOR_%d" % idx)
            mut_head = head.replace(old_s, new_s, 1)
            diff_lines = sum(
                a != b for a, b in zip(head.splitlines(), mut_head.splitlines())
            )
            must(diff_lines == 1, "MUT_MULTILINE_%d" % idx)
            mut_src = mut_head + sep + tail
            with open(mpath, "wb") as out_fh:
                out_fh.write(mut_src.encode("ascii"))
            res = subprocess.run(
                [sys.executable] + flags + [mpath],
                capture_output=True,
                timeout=60,
            )
            ok_out = res.stdout.startswith(b"MUT_REJECT:") and res.stdout.count(b"\n") == 1
            must(res.returncode == 9 and ok_out and not res.stderr, "MUT_SURVIVED_%d" % idx)
            killed += 1
    print("INDEPENDENT_MUTANTS_KILLED=%d/%d (algo=%d spec=%d)" % (
        killed, len(pairs), len(ALGO_MUTANTS), len(SPEC_MUTANTS)
    ))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutate"]:
            run_mutants()
        elif not sys.argv[1:]:
            run_all()
        else:
            sys.exit(2)
    except RuntimeError as exc:
        print("MUT_REJECT:", exc)
        sys.exit(9)
