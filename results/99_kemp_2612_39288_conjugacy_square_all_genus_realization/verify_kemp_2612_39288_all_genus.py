"""Independent pure-integer verification for Garreth Kemp (arXiv:2612.39288v1)
Section 4.2.2 all-genus realization theorem for C_(p)^2 (all p = 2..9)
and Section 2.5 Conjecture 1 multi-orbit Hurwitz master identity.

Pure Python 3.9+ stdlib only, zero floats, zero slash characters, zero assert statements.
Runs identically under -B -S and -B -S -O with PYTHONUTF8=0.
"""
import itertools
import os
import subprocess
import sys
import tempfile


def fail(msg):
    sys.stderr.write("FAIL: " + msg + chr(10))
    sys.exit(1)


def req_eq(a, b, tag):
    if a != b:
        fail(tag + " got=" + str(a) + " expected=" + str(b))


def req_true(cond, tag):
    if not cond:
        fail(tag)


def partitions_exact(total, parts, max_val):
    if parts == 0:
        if total == 0:
            return [()]
        return []
    if total < parts or max_val < 1:
        return []
    hi = total - (parts - 1)
    if max_val < hi:
        hi = max_val
    out = []
    for first in range(hi, 0, -1):
        for tail in partitions_exact(total - first, parts - 1, first):
            out.append((first,) + tail)
    return out


def kemp_construct_pair(p, m, rho, g):
    if m == p - 1:
        c_pts = list(range(1, p + 1))
        return list(c_pts), list(reversed(c_pts))
    ell = len(rho)
    d_val = m + 1 - ell
    k = d_val - g
    rt = [x - 1 for x in rho]
    c_vec = []
    rem_c = 2 * g
    for val in rt:
        take = val if val < rem_c else rem_c
        c_vec.append(take)
        rem_c = rem_c - take
    req_eq(rem_c, 0, "rem_c")
    a_vec = []
    b_vec = []
    rem_a = p - 1 - m - g
    for idx in range(ell):
        cap = rt[idx] - c_vec[idx]
        ar = cap if cap < rem_a else rem_a
        br = cap - ar
        a_vec.append(ar)
        b_vec.append(br)
        rem_a = rem_a - ar
    req_eq(rem_a, 0, "rem_a")
    nxt = [1]

    def alloc(cnt):
        base = nxt[0]
        nxt[0] = nxt[0] + cnt
        return list(range(base, base + cnt))

    c_pts = alloc(k)
    evens = [idx for idx in range(ell) if divmod(c_vec[idx], 2)[1] == 0]
    odds = [idx for idx in range(ell) if divmod(c_vec[idx], 2)[1] == 1]
    req_eq(divmod(len(odds), 2)[1], 0, "even_odd_count")
    a_blocks = []
    b_blocks = []
    for idx in evens:
        h = divmod(c_vec[idx], 2)[0]
        w = alloc(1)[0]
        u_list = alloc(h)
        v_list = alloc(h)
        i_list = alloc(a_vec[idx])
        j_list = alloc(b_vec[idx])
        uv_fwd = []
        for t in range(h):
            uv_fwd.append(u_list[t])
            uv_fwd.append(v_list[t])
        uv_rev = []
        for t in range(h - 1, -1, -1):
            uv_rev.append(u_list[t])
            uv_rev.append(v_list[t])
        a_blocks.append([w] + uv_fwd + i_list)
        b_blocks.append(j_list + uv_rev + [w])
    for t_idx in range(0, len(odds), 2):
        r1 = odds[t_idx]
        r2 = odds[t_idx + 1]
        h1 = divmod(c_vec[r1] - 1, 2)[0]
        h2 = divmod(c_vec[r2] - 1, 2)[0]
        w1, w2, u_pt, v_pt = alloc(4)
        p_list = alloc(h1)
        q_list = alloc(h1)
        x_list = alloc(h2)
        y_list = alloc(h2)
        i1 = alloc(a_vec[r1])
        j1 = alloc(b_vec[r1])
        i2 = alloc(a_vec[r2])
        j2 = alloc(b_vec[r2])
        pq_fwd = []
        for t in range(h1):
            pq_fwd.append(p_list[t])
            pq_fwd.append(q_list[t])
        pq_rev = []
        for t in range(h1 - 1, -1, -1):
            pq_rev.append(p_list[t])
            pq_rev.append(q_list[t])
        xy_fwd = []
        for t in range(h2):
            xy_fwd.append(x_list[t])
            xy_fwd.append(y_list[t])
        xy_rev = []
        for t in range(h2 - 1, -1, -1):
            xy_rev.append(x_list[t])
            xy_rev.append(y_list[t])
        blk_a = [w1] + pq_fwd + i1 + [u_pt] + xy_fwd + i2 + [w2, v_pt]
        blk_b = j2 + xy_rev + [u_pt] + j1 + [w2, v_pt] + pq_rev + [w1]
        a_blocks.append(blk_a)
        b_blocks.append(blk_b)
    alpha_cyc = list(c_pts)
    for blk in a_blocks:
        alpha_cyc.extend(blk)
    beta_cyc = []
    for blk in reversed(b_blocks):
        beta_cyc.extend(blk)
    beta_cyc.extend(reversed(c_pts))
    return alpha_cyc, beta_cyc


def cycle_to_map(cyc, supp_all):
    mp = {x: x for x in supp_all}
    n = len(cyc)
    for idx in range(n):
        nxt_idx = idx + 1 if idx + 1 < n else 0
        mp[cyc[idx]] = cyc[nxt_idx]
    return mp


def analyze_perm_on_set(mp, pts):
    seen = set()
    nt_lens = []
    fix_cnt = 0
    for x in pts:
        if x in seen:
            continue
        cur = x
        ln = 0
        while cur not in seen:
            seen.add(cur)
            cur = mp[cur]
            ln = ln + 1
        if ln == 1:
            fix_cnt = fix_cnt + 1
        else:
            nt_lens.append(ln)
    nt_lens.sort(reverse=True)
    return tuple(nt_lens), fix_cnt


def count_orbits(mp_a, mp_b, pts):
    seen = set()
    orbits = 0
    for x in pts:
        if x in seen:
            continue
        orbits = orbits + 1
        stack = [x]
        seen.add(x)
        while stack:
            u = stack.pop()
            for v in (mp_a[u], mp_b[u]):
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
    return orbits


def verify_all_genus_p2_to_9():
    counts_by_p = []
    total_quads = 0
    for p in range(2, 10):
        cnt_p = 0
        for m in range(0, p):
            b_rho = 2 * (p - 1 - m)
            if m == p - 1:
                rhos = [()]
            else:
                rhos = []
                max_ell = m + 1 if m + 1 < b_rho else b_rho
                for ell in range(1, max_ell + 1):
                    for part in partitions_exact(b_rho, ell, b_rho):
                        rhos.append(tuple(x + 1 for x in part))
            for rho in rhos:
                ell = len(rho)
                d_val = p if m == p - 1 else (m + 1 - ell)
                g_max = d_val if d_val < (p - 1 - m) else (p - 1 - m)
                for g in range(0, g_max + 1):
                    alpha_cyc, beta_cyc = kemp_construct_pair(p, m, rho, g)
                    req_eq(len(alpha_cyc), p, "alpha_len")
                    req_eq(len(beta_cyc), p, "beta_len")
                    req_eq(len(set(alpha_cyc)), p, "alpha_distinct")
                    req_eq(len(set(beta_cyc)), p, "beta_distinct")
                    set_a = set(alpha_cyc)
                    set_b = set(beta_cyc)
                    inter_sz = len(set_a.intersection(set_b))
                    req_eq(inter_sz, m + 1 + g, "inter_size")
                    req_true(inter_sz >= 1, "overlap_nonempty")
                    supp = sorted(set_a.union(set_b))
                    s_sz = len(supp)
                    req_eq(s_sz, 2 * p - (m + 1 + g), "union_size")
                    mp_a = cycle_to_map(alpha_cyc, supp)
                    mp_b = cycle_to_map(beta_cyc, supp)
                    mp_g = {x: mp_b[mp_a[x]] for x in supp}
                    req_eq(count_orbits(mp_a, mp_b, supp), 1, "transitive_single_orbit")
                    nt_type, fix_cnt = analyze_perm_on_set(mp_g, supp)
                    req_eq(nt_type, rho, "cycle_type_rho")
                    req_eq(fix_cnt, d_val - g, "fixed_points")
                    c_alpha = 1 + (s_sz - p)
                    c_beta = 1 + (s_sz - p)
                    c_gamma = ell + fix_cnt
                    lhs_euler = c_alpha + c_beta + c_gamma - s_sz
                    rhs_euler = 2 - 2 * g
                    req_eq(lhs_euler, rhs_euler, "euler_genus")
                    cnt_p = cnt_p + 1
                    total_quads = total_quads + 1
        counts_by_p.append(cnt_p)
    req_eq(counts_by_p, [2, 5, 10, 19, 36, 64, 111, 187], "counts_p2_to_9")
    req_eq(total_quads, 434, "total_quads_p2_to_9")
    return total_quads


def cycles_to_perm(n, cyc_list):
    p = list(range(n))
    for cyc in cyc_list:
        ln = len(cyc)
        for i in range(ln):
            nxt = i + 1 if i + 1 < ln else 0
            p[cyc[i]] = cyc[nxt]
    return tuple(p)


def enum_conjugacy_class(n, shape):
    # Enumerate all permutations in S_n of cycle type `shape` (sorted desc, all >= 2)
    res = set()
    used_len = sum(shape)
    for subset in itertools.combinations(range(n), used_len):
        for perm in itertools.permutations(subset):
            cycs = []
            pos = 0
            ok = True
            for ln in shape:
                c = perm[pos:pos + ln]
                if c[0] != min(c):
                    ok = False
                    break
                cycs.append(c)
                pos = pos + ln
            if ok:
                res.add(cycles_to_perm(n, cycs))
    return sorted(res)


def perm_branching(p):
    seen = [False] * len(p)
    b = 0
    for i in range(len(p)):
        if not seen[i]:
            cur = i
            ln = 0
            while not seen[cur]:
                seen[cur] = True
                cur = p[cur]
                ln = ln + 1
            b = b + (ln - 1)
    return b


def verify_multi_orbit_hurwitz_and_conj1():
    # Exhaustive check of Theorem 2 master identity & Conj. 1 on representative multi-cycle pairs
    cases = [
        (5, (2, 2), (2, 2)),
        (5, (3, 2), (2, 2)),
        (5, (3, 2), (3, 2)),
        (6, (4, 2), (3, 3)),
    ]
    total_products = 0
    for n, sig, tau in cases:
        c_sig = enum_conjugacy_class(n, sig)
        c_tau = enum_conjugacy_class(n, tau)
        b_sig = sum(x - 1 for x in sig)
        b_tau = sum(x - 1 for x in tau)
        # Fix one canonical alpha in c_sig by conjugation invariance, vary all beta in c_tau
        alpha = c_sig[0]
        max_k_by_b = {}
        for beta in c_tau:
            gamma = tuple(beta[alpha[i]] for i in range(n))
            supp = [i for i in range(n) if alpha[i] != i or beta[i] != i]
            mp_a = {i: alpha[i] for i in supp}
            mp_b = {i: beta[i] for i in supp}
            mp_g = {i: gamma[i] for i in supp}
            nt_rho, k_fix = analyze_perm_on_set(mp_g, supp)
            b_rho = sum(x - 1 for x in nt_rho)
            m_num = b_sig + b_tau - b_rho
            req_eq(divmod(m_num, 2)[1], 0, "even_branch_drop")
            m_val = divmod(m_num, 2)[0]
            # Per-orbit Riemann-Hurwitz sum
            seen = set()
            c_orb = 0
            g_tot = 0
            s0_cnt = 0
            for x in supp:
                if x in seen:
                    continue
                c_orb = c_orb + 1
                orb = []
                stack = [x]
                seen.add(x)
                while stack:
                    u = stack.pop()
                    orb.append(u)
                    for v in (mp_a[u], mp_b[u]):
                        if v not in seen:
                            seen.add(v)
                            stack.append(v)
                nt_a, fa = analyze_perm_on_set(mp_a, orb)
                nt_b, fb = analyze_perm_on_set(mp_b, orb)
                nt_g, fg = analyze_perm_on_set(mp_g, orb)
                if len(nt_g) == 0:
                    s0_cnt = s0_cnt + 1
                ca = len(nt_a) + fa
                cb = len(nt_b) + fb
                cg = len(nt_g) + fg
                two_g = len(orb) + 2 - (ca + cb + cg)
                req_true(two_g >= 0 and divmod(two_g, 2)[1] == 0, "orbit_genus_nonneg_even")
                g_tot = g_tot + divmod(two_g, 2)[0]
            req_eq(k_fix, m_val + c_orb - len(nt_rho) - g_tot, "master_hurwitz_identity")
            # Track max k (degree in n of structure constant) per branching sector b_rho
            prev = max_k_by_b.get(b_rho, -1)
            if k_fix > prev:
                max_k_by_b[b_rho] = k_fix
            total_products = total_products + 1
        # Check Conjecture 1: unique maximum k is attained in minimal branching sector b_min
        b_min = min(max_k_by_b.keys())
        k_at_bmin = max_k_by_b[b_min]
        for br, kv in max_k_by_b.items():
            if br > b_min:
                req_true(kv < k_at_bmin, "conj1_strict_bmin_dominance")
    return total_products


def run_all_math_checks():
    q_cnt = verify_all_genus_p2_to_9()
    p_cnt = verify_multi_orbit_hurwitz_and_conj1()
    return q_cnt, p_cnt


MUTATIONS = (
    ("M01_top_m_rev", "return list(c_pts), list(reversed(c_pts))", "return list(c_pts), list(c_pts)"),
    ("M02_rem_c_init", "rem_c = 2 * g", "rem_c = 2 * g + 1"),
    ("M03_rem_a_init", "rem_a = p - 1 - m - g", "rem_a = p - m - g"),
    ("M04_even_check", "evens = [idx for idx in range(ell) if divmod(c_vec[idx], 2)[1] == 0]", "evens = [idx for idx in range(ell) if divmod(c_vec[idx], 2)[1] == 1]"),
    ("M05_block_a_anchor", "b_blocks.append(j_list + uv_rev + [w])", "b_blocks.append([w] + j_list + uv_rev)"),
    ("M06_block_b_anchor", "blk_b = j2 + xy_rev + [u_pt] + j1 + [w2, v_pt] + pq_rev + [w1]", "blk_b = j2 + xy_rev + [u_pt] + j1 + [v_pt, w2] + pq_rev + [w1]"),
    ("M07_beta_rev", "for blk in reversed(b_blocks):", "for blk in b_blocks:"),
    ("M08_beta_c_rev", "beta_cyc.extend(reversed(c_pts))", "beta_cyc.extend(c_pts)"),
    ("M09_inter_formula", 'req_eq(inter_sz, m + 1 + g, "inter_size")', 'req_eq(inter_sz, m + g, "inter_size")'),
    ("M10_union_formula", 'req_eq(s_sz, 2 * p - (m + 1 + g), "union_size")', 'req_eq(s_sz, 2 * p - (m + g), "union_size")'),
    ("M11_fix_formula", 'req_eq(fix_cnt, d_val - g, "fixed_points")', 'req_eq(fix_cnt, d_val - g + 1, "fixed_points")'),
    ("M12_euler_rhs", "rhs_euler = 2 - 2 * g", "rhs_euler = 2 - g"),
    ("M13_counts_p9", 'req_eq(counts_by_p, [2, 5, 10, 19, 36, 64, 111, 187], "counts_p2_to_9")', 'req_eq(counts_by_p, [2, 5, 10, 19, 36, 64, 111, 186], "counts_p2_to_9")'),
    ("M14_total_434", 'req_eq(total_quads, 434, "total_quads_p2_to_9")', 'req_eq(total_quads, 433, "total_quads_p2_to_9")'),
    ("M15_orbit_check", 'req_eq(count_orbits(mp_a, mp_b, supp), 1, "transitive_single_orbit")', 'req_eq(count_orbits(mp_a, mp_b, supp), 2, "transitive_single_orbit")'),
    ("M16_rho_check", 'req_eq(nt_type, rho, "cycle_type_rho")', 'req_eq(nt_type, (), "cycle_type_rho")'),
    ("M17_master_id", 'req_eq(k_fix, m_val + c_orb - len(nt_rho) - g_tot, "master_hurwitz_identity")', 'req_eq(k_fix, m_val + c_orb - len(nt_rho) - g_tot + 1, "master_hurwitz_identity")'),
    ("M18_two_g", "two_g = len(orb) + 2 - (ca + cb + cg)", "two_g = len(orb) + 4 - (ca + cb + cg)"),
    ("M19_conj1_dom", 'req_true(kv < k_at_bmin, "conj1_strict_bmin_dominance")', 'req_true(kv > k_at_bmin, "conj1_strict_bmin_dominance")'),
    ("M20_m_drop", "m_num = b_sig + b_tau - b_rho", "m_num = b_sig + b_tau + b_rho"),
)


def run_mutations():
    src = open(__file__, "r", encoding="utf-8").read()
    marker = "MUTATIONS = ("
    pos = src.find(marker)
    req_true(pos > 0, "mutation_marker_missing")
    head = src[:pos]
    tail = src[pos:]
    killed = 0
    env = dict(os.environ)
    env["PYTHONUTF8"] = "0"
    env.pop("PYTHONIOENCODING", None)
    with tempfile.TemporaryDirectory() as td:
        for name, old, new in MUTATIONS:
            req_eq(head.count(old), 1, "mut_anchor_unique_" + name)
            mut_src = head.replace(old, new, 1) + tail
            mp = os.path.join(td, name + ".py")
            with open(mp, "w", encoding="utf-8", newline=chr(10)) as f:
                f.write(mut_src)
            p = subprocess.run([sys.executable, "-B", "-S", mp, "--no-mutations"], capture_output=True, env=env, timeout=20)
            if p.returncode == 0:
                fail("mutation_survived_" + name)
            killed = killed + 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    q_cnt, p_cnt = run_all_math_checks()
    if "--no-mutations" in sys.argv:
        return
    killed = run_mutations()
    req_eq(killed, len(MUTATIONS), "mutations_total")
    sys.stdout.write(
        "KEMP_2612_39288_ALL_GENUS_VERIFIED" + chr(10)
        + "P_RANGE=2..9 TOTAL_QUADS=" + str(q_cnt) + " COUNTS=2,5,10,19,36,64,111,187" + chr(10)
        + "MULTI_ORBIT_HURWITZ_PRODUCTS=" + str(p_cnt) + " CONJ1_BMIN_DOMINANCE=PASS" + chr(10)
        + "PHYSICAL_MUTATIONS_KILLED=" + str(killed) + "_OF_" + str(len(MUTATIONS)) + chr(10)
    )


if __name__ == "__main__":
    main()
