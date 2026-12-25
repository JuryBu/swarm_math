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


def fdiv(a, b):
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def has_t4(adj, m):
    for perm in itertools.permutations(range(m), 4):
        u0, u1, u2, u3 = perm
        if (
            (adj[u0] >> u1) & 1
            and (adj[u0] >> u2) & 1
            and (adj[u0] >> u3) & 1
            and (adj[u1] >> u2) & 1
            and (adj[u1] >> u3) & 1
            and (adj[u2] >> u3) & 1
        ):
            return True
    return False


def canon_key(adj, m):
    out_deg = [bin(adj[v]).count("1") for v in range(m)]
    in_deg = [sum((adj[u] >> v) & 1 for u in range(m)) for v in range(m)]
    groups = {}
    for v in range(m):
        sig = (out_deg[v], in_deg[v])
        groups.setdefault(sig, []).append(v)
    ordered_groups = [groups[k] for k in sorted(groups)]
    perm_lists = [list(itertools.permutations(g)) for g in ordered_groups]
    best = None
    for prod in itertools.product(*perm_lists):
        order = []
        for tup in prod:
            order.extend(tup)
        rows = []
        for i in range(m):
            u = order[i]
            mask = 0
            for j in range(m):
                if (adj[u] >> order[j]) & 1:
                    mask |= 1 << j
            rows.append(mask)
        cand = tuple(rows)
        if best is None or cand < best:
            best = cand
    return best


def list_t3_tuples(adj, m):
    res = []
    for u in range(m):
        for v in range(m):
            if u == v or not ((adj[u] >> v) & 1):
                continue
            for w in range(m):
                if w == u or w == v:
                    continue
                if ((adj[u] >> w) & 1) and ((adj[v] >> w) & 1):
                    res.append((u, v, w))
    return res


def enumerate_t4_free_cores():
    levels = {1: [(0,)]}
    for m in range(2, 8):
        prev = levels[m - 1]
        seen = {}
        for g in prev:
            t3s = list_t3_tuples(g, m - 1)
            for choices in itertools.product((1, 2, 3), repeat=m - 1):
                out_mask = 0
                in_mask = 0
                for u, ch in enumerate(choices):
                    if ch & 1:
                        out_mask |= 1 << u
                    if ch & 2:
                        in_mask |= 1 << u
                if bin(out_mask).count("1") > 3 or bin(in_mask).count("1") > 3:
                    continue
                bad = False
                for u1, u2, u3 in t3s:
                    o1 = (out_mask >> u1) & 1
                    o2 = (out_mask >> u2) & 1
                    o3 = (out_mask >> u3) & 1
                    i1 = (in_mask >> u1) & 1
                    i2 = (in_mask >> u2) & 1
                    i3 = (in_mask >> u3) & 1
                    if (o1 and o2 and o3) or (i1 and o2 and o3) or (i1 and i2 and o3) or (i1 and i2 and i3):
                        bad = True
                        break
                if bad:
                    continue
                new_adj = list(g) + [out_mask]
                for u in range(m - 1):
                    if (in_mask >> u) & 1:
                        new_adj[u] |= 1 << (m - 1)
                ck = canon_key(new_adj, m)
                if ck not in seen:
                    seen[ck] = ck
        levels[m] = list(seen.values())
    return levels


def double_deg_sig(adj, m):
    degs = []
    for u in range(m):
        d = 0
        for v in range(m):
            if u != v and ((adj[u] >> v) & 1) and ((adj[v] >> u) & 1):
                d = d + 1
        degs.append(d)
    return tuple(sorted(degs))


def core_checks():
    levels = enumerate_t4_free_cores()
    counts = [len(levels[m]) for m in range(1, 8)]
    require(counts == [1, 2, 7, 11, 8, 1, 1], "core_isom_counts")
    for m in range(4, 8):
        for g in levels[m]:
            require(not has_t4(g, m), "direct_t4_free_" + str(m))
    sigs5 = {}
    for g in levels[5]:
        s = double_deg_sig(g, 5)
        sigs5[s] = sigs5.get(s, 0) + 1
    expected_s5 = {
        (0, 0, 0, 0, 0): 3,
        (0, 0, 0, 1, 1): 3,
        (0, 1, 1, 1, 1): 1,
        (0, 0, 1, 1, 2): 1,
    }
    require(sigs5 == expected_s5, "m5_double_signatures")
    require(double_deg_sig(levels[6][0], 6) == (0, 0, 0, 0, 0, 0), "m6_no_double")
    require(double_deg_sig(levels[7][0], 7) == (0, 0, 0, 0, 0, 0, 0), "m7_no_double")

    q7 = [0] * 7
    for u in range(7):
        for diff in (1, 2, 4):
            q7[u] |= 1 << ((u + diff) % 7)
    require(not has_t4(q7, 7), "q7_t4_free")

    for num in (12, 13, 14, 15, 16):
        a = Fraction(num, 12)
        y = fdiv(3 * a, 2 * (3 * a - 1))
        val = 2 * a * y * (1 - y) + fdiv(2 * y * y, Fraction(3, 1))
        s_a = fdiv(3 * a * a, 2 * (3 * a - 1))
        require(val == s_a, "star_attains_s")
        mb = fdiv(Fraction(4, 1), Fraction(6, 1) - a)
        require(mb <= Fraction(6, 7), "matching_le_6_7")

    for step in range(0, 13):
        b = Fraction(step, 36)
        a = Fraction(1, 1) + b
        s_val = fdiv(3 * a * a, 2 * (3 * a - 1))
        u_val = fdiv(4 + 4 * b - 2 * b * b, 5 + 4 * b - 4 * b * b)
        diff = s_val - u_val
        num_poly = (1 - b) * (2 * b + 1) * (6 * b * b + 3 * b - 1)
        den_poly = 2 * (3 * b + 2) * (5 + 4 * b - 4 * b * b)
        require(diff == fdiv(num_poly, den_poly), "s_minus_u_identity")
        if b <= Fraction(1, 4):
            require(u_val <= Fraction(39, 46), "u_le_39_46")
            require(Fraction(39, 46) < Fraction(6, 7), "39_46_lt_6_7")
        else:
            require(num_poly >= 0, "s_dominates_u_upper")

    a_tr = Fraction(4, 3)
    require(fdiv(3 * a_tr * a_tr, 2 * (3 * a_tr - 1)) == Fraction(8, 9), "s_at_4_3")
    require(fdiv(2 * a_tr, Fraction(3, 1)) == Fraction(8, 9), "d_at_4_3")


# MUTATION_HARNESS_BEGIN

MUTATIONS = [
    ("counts == [1, 2, 7, 11, 8, 1, 1]", "counts == [1, 2, 7, 11, 9, 1, 1]"),
    ("(0, 0, 1, 1, 2): 1", "(0, 0, 1, 1, 2): 2"),
    ("not has_t4(q7, 7)", "has_t4(q7, 7)"),
    ("val == s_a", "val > s_a"),
    ("mb <= Fraction(6, 7)", "mb > Fraction(6, 7)"),
    ("6 * b * b + 3 * b - 1", "6 * b * b + 3 * b - 2"),
    ("u_val <= Fraction(39, 46)", "u_val <= Fraction(38, 46)"),
    ('== Fraction(8, 9), "s_at_4_3"', '== Fraction(7, 9), "s_at_4_3"'),
]


def run_mutations():
    src = pathlib.Path(__file__).read_text(encoding="utf-8")
    head, marker, tail = src.partition("# MUTATION_HARNESS_BEGIN")
    require(marker != "", "mutation_marker")
    killed = 0
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="mut_liu_"))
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
    print("LIU_2603_18565V2_THREE_PHASE_VERIFIED mutations=" + str(killed))


if __name__ == "__main__":
    main()
