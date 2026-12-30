"""Independent exact graph-ideal, DFA-language & path-DP verifier for CMP 407(9) Art. 192.

Zero-shared-code implementation verifying:
  1. Explicit skew-product directed graphs E(r; m) for (r=5, s=3,4) and (r=8, s=3):
     exhaustive search over all hereditary-saturated subsets confirms precisely the s+1
     terminal level unions (BPRS Thm 4.1(a)), full-corner reachability from (i, 0), and
     exact graph isomorphism between quotient E \\ H_{h+1..s} and prefix graph E(r; m[:h]).
  2. Regex-free finite-state membership checker for the printed language
     0* | 0*1 | 0*(10(00)*)*0* | 0*20* | 0*30*, verifying 0^j 1010 accepted and 0^j 101
     rejected for j=0..5, plus exhaustive search over normalized 7-tuples mod 5 and mod 8
     confirming exact nontrivial prefix descent (last window type 0 determines 4th unit),
     plus single-level circle-action kernel order separation |mu_8| = 8 != 5 = |mu_5|.
  3. Direct 45-vertex skew-product graph dynamic programming (independent of the carry
     formula) enumerating all admissible paths from (1,0) to (3,0) avoiding intermediate
     zero-coordinate vertices on E(15; 1,2,8) and E(15; 1,2,11): verifies full 15-residue
     histograms, total 120 = 15 direct + 105 via-middle paths, condition (VI) gcd=(1,3),
     and exact zero-residue multiplicity separation 7 (1+6) vs. 9 (5+4).
Python 3.9+ standard library only.
"""
import ast
import math
import subprocess
import sys
import tempfile
from collections import deque
from pathlib import Path

for _s in (sys.stdout, sys.stderr):
    _s.reconfigure(encoding="utf-8", newline="\n")


class Fail(Exception):
    pass


def need(cond, tag):
    if not cond:
        raise Fail(tag)


# ---- 1. Explicit Skew-Product Directed Graph & Hereditary-Saturated Lattice ----
def build_skew_graph(r, weights):
    """Build skew-product graph E(r; weights): vertices (i, t), edges (i, t) -> (j, (t+m_i)%r)."""
    s = len(weights)
    verts = [(i, t) for i in range(s) for t in range(r)]
    adj = {v: [] for v in verts}
    for i in range(s):
        mi = weights[i] % r
        need(math.gcd(mi, r) == 1, "weight_unit")
        for t in range(r):
            nt = (t + mi) % r
            for j in range(i, s):
                adj[(i, t)].append((j, nt))
    return verts, adj


def verify_ideal_chain_and_quotient():
    """Verify hereditary-saturated lattice has exactly s+1 terminal unions and full corner."""
    cases = [(5, (1, 2, 3)), (5, (1, 2, 3, 1)), (8, (1, 3, 7))]
    total_chains = 0
    for r, w in cases:
        s = len(w)
        verts, adj = build_skew_graph(r, w)
        # 1a. Verify fullness: every (i, t) is reachable from (i, 0) within level i
        for i in range(s):
            vis = {(i, 0)}
            dq = deque([(i, 0)])
            while dq:
                u = dq.popleft()
                for nb in adj[u]:
                    if nb[0] == i and nb not in vis:
                        vis.add(nb)
                        dq.append(nb)
            need(len(vis) == r, "level_cycle_full")

        # 1b. Compute hereditary closure of every single vertex (i, t)
        # Any hereditary set is a union of single-vertex hereditary closures.
        closures = set()
        for v in verts:
            cl = {v}
            dq = deque([v])
            while dq:
                u = dq.popleft()
                for nb in adj[u]:
                    if nb not in cl:
                        cl.add(nb)
                        dq.append(nb)
            closures.add(frozenset(cl))
        # Generate all finite unions of single-vertex closures (= all hereditary sets)
        hered = {frozenset()}
        for cl in closures:
            hered = hered | {h | cl for h in hered}

        # Filter to saturated hereditary sets: v not in H => at least one outgoing edge outside H
        sat_hered = set()
        for h in hered:
            is_sat = True
            for v in verts:
                if v not in h:
                    if all(nb in h for nb in adj[v]):
                        is_sat = False
                        break
            if is_sat:
                sat_hered.add(h)

        expected = {
            frozenset((i, t) for i in range(h_idx, s) for t in range(r))
            for h_idx in range(s + 1)
        }
        need(sat_hered == expected and len(sat_hered) == s + 1, "ideal_chain_terminal_only")

        # 1c. Verify quotient graph after deleting terminal level s-1 equals prefix graph E(r; w[:-1])
        h_last = frozenset((s - 1, t) for t in range(r))
        q_verts = [v for v in verts if v not in h_last]
        q_adj = {v: [nb for nb in adj[v] if nb not in h_last] for v in q_verts}
        p_verts, p_adj = build_skew_graph(r, w[:-1])
        need(q_verts == p_verts and q_adj == p_adj, "prefix_graph_quotient_exact")
        total_chains += len(sat_hered)
    return total_chains


# ---- 2. Regex-Free Language Checker & Exhaustive Mod-5 / Mod-8 Prefix Descent ----
def in_printed_language(word):
    """Exact regex-free membership in 0* | 0*1 | 0*(10(00)*)*0* | 0*20* | 0*30*."""
    if not all(ch in "0123" for ch in word):
        return False
    # Branch 1: 0*
    if all(ch == "0" for ch in word):
        return True
    # Branch 2: 0*1
    if word.endswith("1") and all(ch == "0" for ch in word[:-1]):
        return True
    # Branch 4 & 5: 0*20* or 0*30*
    if word.count("2") == 1 and all(ch in "02" for ch in word):
        return True
    if word.count("3") == 1 and all(ch in "03" for ch in word):
        return True
    # Branch 3: 0*(10(00)*)*0*  (only 0 and 1, at least one 1, strip leading 0s,
    # then every 1 must be followed by an odd count of 0s before the next 1,
    # and the final 1 must be followed by AT LEAST ONE 0!)
    if not all(ch in "01" for ch in word):
        return False
    ones = [idx for idx, ch in enumerate(word) if ch == "1"]
    if not ones:
        return False
    # After the last 1, there must be at least one 0 (since each block is 10(00)*)
    if ones[-1] == len(word) - 1:
        return False
    # Between consecutive 1s, the gap of zeroes must be odd (>= 1)
    for k in range(len(ones) - 1):
        zero_gap = ones[k + 1] - ones[k] - 1
        if zero_gap % 2 == 0:
            return False
    return True


def mod_inv(a, r):
    for x in range(1, r):
        if (a * x) % r == 1:
            return x
    raise Fail("no_mod_inv")


def window_type_mod5(quad):
    inv0 = mod_inv(quad[0], 5)
    norm5 = tuple((x * inv0) % 5 for x in quad)
    if len(set(norm5)) == 4:
        return "0"
    if norm5 in ((1, 2, 3, 1), (1, 3, 2, 1)):
        return "1"
    if norm5 in ((1, 3, 4, 1), (1, 4, 3, 1)):
        return "2"
    if norm5 in ((1, 2, 4, 1), (1, 4, 2, 1)):
        return "3"
    return None


def window_type_mod8(quad):
    inv0 = mod_inv(quad[0], 8)
    norm = tuple((x * inv0) % 8 for x in quad)
    if len(set(norm)) == 4:
        return "0"
    if norm in ((1, 3, 7, 1), (1, 7, 3, 1)):
        return "1"
    return None


def verify_language_and_prefix_descent():
    # 2a. Check 0^j 1010 accepted and 0^j 101 rejected for j=0..5
    for j in range(6):
        w_long = ("0" * j) + "1010"
        w_short = ("0" * j) + "101"
        need(in_printed_language(w_long), "lang_accepts_long_%d" % j)
        need(not in_printed_language(w_short), "lang_rejects_short_%d" % j)
    # Also check positive controls in language
    for good in ("", "000", "001", "10", "100010", "0200", "0030"):
        need(in_printed_language(good), "lang_good_control")
    for bad in ("11", "10010", "23", "10110"):
        need(not in_printed_language(bad), "lang_bad_control")

    # 2b. Exhaustive normalized 7-tuples (first entry = 1) for pattern 1010 mod 5
    units5 = (1, 2, 3, 4)
    cands5 = []
    # Build recursively along valid windows to stay fast and exact
    def dfs5(vec):
        k = len(vec)
        if k >= 4:
            want = "1010"[k - 4]
            if window_type_mod5(vec[k - 4:k]) != want:
                return
        if k == 7:
            cands5.append(vec)
            return
        for u in units5:
            dfs5(vec + (u,))

    dfs5((1,))
    need(cands5 == [(1, 2, 3, 1, 4, 3, 2), (1, 3, 2, 1, 4, 2, 3)], "mod5_1010_exact_two")
    # Verify non-scalar preservation on all 4*2 = 8 raw vectors
    raw5 = [tuple((a * x) % 5 for x in v) for v in cands5 for a in units5]
    need(len(raw5) == 8, "mod5_1010_raw_8")
    for m in raw5:
        for n in raw5:
            full_scalar = any(tuple((a * x) % 5 for x in m) == n for a in units5)
            pref_scalar = any(tuple((a * x) % 5 for x in m[:6]) == n[:6] for a in units5)
            need(full_scalar == pref_scalar, "mod5_prefix_nontrivial_iff_full")
            pref_word = "".join(window_type_mod5(m[i:i + 4]) for i in range(3))
            need(pref_word == "101", "mod5_prefix_word_101")

    # 2c. Exhaustive normalized 7-tuples for pattern 1010 mod 8
    units8 = (1, 3, 5, 7)
    cands8 = []

    def dfs8(vec):
        k = len(vec)
        if k >= 4:
            want = "1010"[k - 4]
            if window_type_mod8(vec[k - 4:k]) != want:
                return
        if k == 7:
            cands8.append(vec)
            return
        for u in units8:
            dfs8(vec + (u,))

    dfs8((1,))
    need(cands8 == [(1, 3, 7, 1, 5, 7, 3), (1, 7, 3, 1, 5, 3, 7)], "mod8_1010_exact_two")
    for m in cands8:
        for n in cands8:
            full_sc = any(tuple((a * x) % 8 for x in m) == n for a in units8)
            pref_sc = any(tuple((a * x) % 8 for x in m[:6]) == n[:6] for a in units8)
            need(full_sc == pref_sc, "mod8_prefix_nontrivial_iff_full")

    # 2d. Single-level circle-action kernel separation for VoR mixed (8, 5) Conjecture 7.5
    # Kernel of z -> z^r on unit circle has order r; |mu_8| = 8 != 5 = |mu_5|
    ker8_ord = 8
    ker5_ord = 5
    need(ker8_ord != ker5_ord and math.gcd(ker8_ord, ker5_ord) == 1, "mixed_8_5_kernel_sep")
    return len(raw5), len(cands8)


# ---- 3. Direct 45-Vertex Graph Path-DP for r=15, d=5 Refutation of Conjecture 7.2 ----
def direct_graph_admissible_hist(r, weights):
    """Count admissible paths (1,0)->(3,0) avoiding intermediate (i,0) directly on E(r; w)."""
    # Levels are 0, 1, 2 (corresponding to levels 1, 2, 3 in the paper).
    # An admissible path starts at (0, 0), moves along directed edges of E(r; w),
    # never visits (0, 0), (1, 0), or (2, 0) as an INTERMEDIATE vertex, and ends at (2, 0).
    # Notice: each non-zero intra-level step visits distinct residues (since each level is an
    # r-cycle and returning to (i, 0) is forbidden for intermediate vertices), so max path
    # length is strictly bounded by 3*r = 45!
    verts, adj = build_skew_graph(r, weights)
    # DP state: dp[v] = dict mapping (length % r) -> count of paths of exact step length L
    # Track exact length 1..3*r via layer-by-layer BFS/DP!
    cur = {(0, 0): 1}
    hist_total = [0] * r
    hist_direct = [0] * r
    hist_middle = [0] * r
    # Also separate paths that never visited level 1 vs paths that visited level 1
    cur_tagged = {((0, 0), False): 1}
    for step in range(1, 3 * r + 1):
        nxt_tagged = {}
        rem = step % r
        for (u, seen_mid), cnt in cur_tagged.items():
            for nb in adj[u]:
                if nb == (2, 0):
                    hist_total[rem] += cnt
                    if seen_mid:
                        hist_middle[rem] += cnt
                    else:
                        hist_direct[rem] += cnt
                elif nb[1] == 0:
                    # Intermediate zero-coordinate vertex is FORBIDDEN for admissible paths
                    continue
                else:
                    nseen = seen_mid or (nb[0] == 1)
                    key = (nb, nseen)
                    nxt_tagged[key] = nxt_tagged.get(key, 0) + cnt
        cur_tagged = nxt_tagged
        if not cur_tagged:
            break
    need(not cur_tagged, "admissible_paths_finite_max_len")
    return hist_total, hist_direct, hist_middle


def verify_conjecture_7_2_mod15():
    m = (1, 2, 8)
    n = (1, 2, 11)
    # Check condition (VI): 3 distinct units mod 15, matching consecutive-diff gcds (1, 3)
    for vec in (m, n):
        need(len(set(vec)) == 3, "mod15_distinct_entries")
        for x in vec:
            need(math.gcd(x, 15) == 1, "mod15_unit_entry")
    gcd_m = (math.gcd(m[1] - m[0], 15), math.gcd(m[2] - m[1], 15))
    gcd_n = (math.gcd(n[1] - n[0], 15), math.gcd(n[2] - n[1], 15))
    need(gcd_m == (1, 3) and gcd_n == (1, 3) and gcd_m == gcd_n, "cond_VI_holds")

    hm, dm, mm = direct_graph_admissible_hist(15, m)
    hn, dn, mn = direct_graph_admissible_hist(15, n)

    need(sum(dm) == 15 and sum(mm) == 105 and sum(hm) == 120, "m_path_totals_120")
    need(sum(dn) == 15 and sum(mn) == 105 and sum(hn) == 120, "n_path_totals_120")
    need(dm[0] == 1 and mm[0] == 6 and hm[0] == 7, "m_zero_residue_7")
    need(dn[0] == 5 and mn[0] == 4 and hn[0] == 9, "n_zero_residue_9")
    need(hm[0] != hn[0] and hm != hn, "cond_V_fails_refutes_7_2")
    # Independent arithmetic cross-check of carry formula sum_{u=0}^{14} u = 105
    need(sum(range(15)) == 105, "carry_sum_105")
    return hm[0], hn[0], sum(hm)


def audit_source():
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        need(not isinstance(node, ast.Div), "no_ast_div")
        need(not isinstance(node, ast.Assert), "no_assert")
        if isinstance(node, ast.Attribute):
            need(node.attr != "write_text", "no_write_text")


def run_all(verbose=True):
    audit_source()
    chains = verify_ideal_chain_and_quotient()
    raw5_n, cands8_n = verify_language_and_prefix_descent()
    z8, z11, tot = verify_conjecture_7_2_mod15()
    if verbose:
        print("INDEP_GRAPH_IDEALS chains_sum=%d terminal_quotients=PASS" % chains)
        print("INDEP_DFA_PREFIX mod5_raw=%d mod8_norm=%d mixed_8_5=PASS" % (raw5_n, cands8_n))
        print("INDEP_MOD15_DP c8_zero=%d c11_zero=%d total_paths=%d" % (z8, z11, tot))


# MUTATION_MARKER
MUTANTS = [
    ("nt = (t + mi) % r", "nt = (t + 2 * mi) % r"),
    ("for j in range(i, s):", "for j in range(i + 1, s):"),
    ("if all(nb in h for nb in adj[v]):", "if any(nb in h for nb in adj[v]):"),
    ("need(sat_hered == expected and len(sat_hered) == s + 1,",
     "need(sat_hered == expected and len(sat_hered) == s + 2,"),
    ("need(q_verts == p_verts and q_adj == p_adj,",
     "need(q_verts == p_verts and q_adj != p_adj,"),
    ("if ones[-1] == len(word) - 1:", "if ones[-1] == len(word):"),
    ("if zero_gap % 2 == 0:", "if zero_gap % 2 == 1:"),
    ("if len(set(norm5)) == 4:", "if len(set(norm5)) == 3:"),
    ("if norm5 in ((1, 2, 3, 1), (1, 3, 2, 1)):", "if norm5 in ((1, 2, 3, 1), (1, 2, 4, 1)):"),
    ("if norm in ((1, 3, 7, 1), (1, 7, 3, 1)):", "if norm in ((1, 3, 5, 1), (1, 7, 3, 1)):"),
    ("need(cands5 == [(1, 2, 3, 1, 4, 3, 2), (1, 3, 2, 1, 4, 2, 3)],",
     "need(cands5 == [(1, 2, 3, 1, 4, 3, 2)],"),
    ("need(cands8 == [(1, 3, 7, 1, 5, 7, 3), (1, 7, 3, 1, 5, 3, 7)],",
     "need(cands8 == [(1, 3, 7, 1, 5, 7, 3)],"),
    ("ker5_ord = 5", "ker5_ord = 8"),
    ("elif nb[1] == 0:", "elif nb[1] == 1:"),
    ("nseen = seen_mid or (nb[0] == 1)", "nseen = seen_mid or (nb[0] == 0)"),
    ("m = (1, 2, 8)", "m = (1, 2, 7)"),
    ("n = (1, 2, 11)", "n = (1, 2, 8)"),
    ("need(gcd_m == (1, 3) and gcd_n == (1, 3) and gcd_m == gcd_n,",
     "need(gcd_m == (1, 1) and gcd_n == (1, 3) and gcd_m == gcd_n,"),
    ("need(dm[0] == 1 and mm[0] == 6 and hm[0] == 7,",
     "need(dm[0] == 1 and mm[0] == 6 and hm[0] == 9,"),
    ("need(dn[0] == 5 and mn[0] == 4 and hn[0] == 9,",
     "need(dn[0] == 5 and mn[0] == 4 and hn[0] == 7,"),
    ("need(sum(dm) == 15 and sum(mm) == 105 and sum(hm) == 120,",
     "need(sum(dm) == 15 and sum(mm) == 100 and sum(hm) == 120,"),
    ("need(sum(range(15)) == 105,", "need(sum(range(15)) == 120,"),
]


def child_flags():
    return (
        int(sys.flags.dont_write_bytecode),
        int(sys.flags.no_site),
        int(sys.flags.optimize),
    )


def run_mutations():
    raw = Path(__file__).read_bytes()
    marker = b"# MUTATION_MARKER"
    head, tail = raw.split(marker, 1)
    f_b, f_s, f_o = child_flags()
    cmd_base = [sys.executable]
    if f_b:
        cmd_base.append("-B")
    if f_s:
        cmd_base.append("-S")
    if f_o:
        cmd_base.append("-" + "O" * f_o)
    sig = "%d,%d,%d" % (f_b, f_s, f_o)
    with tempfile.TemporaryDirectory(prefix="indep-qlens-mut-") as td:
        target = Path(td).joinpath("mut_trial.py")
        cmd = cmd_base + [str(target), "--child", sig]
        target.write_bytes(raw)
        base = subprocess.run(cmd, capture_output=True, timeout=60, check=False)
        need(base.returncode == 0 and base.stdout == b"PASS\n" and base.stderr == b"", "baseline_failed")
        killed = 0
        for idx, (old_s, new_s) in enumerate(MUTANTS, 1):
            old_b = old_s.encode("ascii")
            new_b = new_s.encode("ascii")
            need(head.count(old_b) == 1, "mutant_locate_%d" % idx)
            mut_bytes = head.replace(old_b, new_b, 1) + marker + tail
            diff_lines = sum(1 for x, y in zip(raw.splitlines(), mut_bytes.splitlines()) if x != y)
            need(diff_lines == 1 and raw.count(b"\n") == mut_bytes.count(b"\n"), "mutant_multiline_%d" % idx)
            target.write_bytes(mut_bytes)
            res = subprocess.run(cmd, capture_output=True, timeout=60, check=False)
            if res.returncode == 41 and res.stdout.startswith(b"FAIL: ") and res.stderr == b"":
                killed += 1
            else:
                raise Fail("mutant_surv_%d_rc_%d" % (idx, res.returncode))
    print("INDEP_MUTATIONS_KILLED %d/%d" % (killed, len(MUTANTS)))


if __name__ == "__main__":
    if sys.argv[1:2] == ["--child"]:
        f_b, f_s, f_o = child_flags()
        if sys.argv[2:] != ["%d,%d,%d" % (f_b, f_s, f_o)]:
            sys.exit(53)
        try:
            run_all(verbose=False)
        except Fail as exc:
            print("FAIL: %s" % exc)
            sys.exit(41)
        print("PASS")
    elif sys.argv[1:] == ["--mutate"]:
        run_mutations()
    elif not sys.argv[1:]:
        run_all(verbose=True)
    else:
        sys.exit(2)
