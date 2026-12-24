import itertools
import os
import subprocess
import sys
import tempfile


class VerificationError(Exception):
    pass


def require(cond, msg):
    if not cond:
        raise VerificationError(msg)


def fdiv(a, b):
    return divmod(a, b)[0]


def gray_eval_L(val, p, s):
    digits = []
    tmp = val
    for _ in range(s):
        tmp, rem = divmod(tmp, p)
        digits.append(rem)
    top = digits[s - 1]
    out = [top]
    for i in range(s - 1):
        out.append((top + digits[i]) % p)
    return tuple(out)


def gray_inv_L(vec, p, s):
    top = vec[0]
    digits = [(vec[i + 1] - top) % p for i in range(s - 1)]
    digits.append(top)
    acc = 0
    mult = 1
    for d in digits:
        acc += d * mult
        mult *= p
    return acc


def f9_mul(a, b):
    return ((a[0] * b[0] - a[1] * b[1]) % 3, (a[0] * b[1] + a[1] * b[0]) % 3)


def f9_pow(a, e):
    res = (1, 0)
    base = a
    rem = e
    while rem > 0:
        if rem & 1:
            res = f9_mul(res, base)
        base = f9_mul(base, base)
        rem >>= 1
    return res


def f9_tr(a):
    return (2 * a[0]) % 3


def kantor_phi(g1, g2):
    t1 = f9_pow(g1, 8)
    t2 = f9_mul(g1, f9_pow(g2, 7))
    return f9_tr(((t1[0] + t2[0]) % 3, (t1[1] + t2[1]) % 3))


def check_op1_kantor():
    f9 = [(a, b) for a in range(3) for b in range(3)]
    g0 = [(x, y) for x in f9 for y in f9]
    idx = {pt: i for i, pt in enumerate(g0)}
    n = len(g0)
    require(n == 81, "g0 size 81")

    phi = [0] * n
    hist = [0, 0, 0]
    for i, ((p, q), (r, s)) in enumerate(g0):
        v = kantor_phi((p, q), (r, s))
        poly = (p * p * q * q + 2 * p * p + 2 * q * q + 2 * p * r * (1 + s * s) + 2 * q * s * (1 + r * r)) % 3
        require(v == poly, "kantor quartic polynomial")
        phi[i] = v
        hist[v] += 1
    require(tuple(hist) == (33, 24, 24), "kantor histogram")

    add_tbl = [[0] * n for _ in range(n)]
    sub_tbl = [[0] * n for _ in range(n)]
    for i, (x1, x2) in enumerate(g0):
        for j, (y1, y2) in enumerate(g0):
            add_tbl[i][j] = idx[(((x1[0] + y1[0]) % 3, (x1[1] + y1[1]) % 3), ((x2[0] + y2[0]) % 3, (x2[1] + y2[1]) % 3))]
            sub_tbl[i][j] = idx[(((x1[0] - y1[0]) % 3, (x1[1] - y1[1]) % 3), ((x2[0] - y2[0]) % 3, (x2[1] - y2[1]) % 3))]

    rows = []
    for g in range(n):
        row = tuple((phi[g] + phi[z] - phi[add_tbl[g][z]]) % 3 for z in range(n))
        if g > 0:
            c = [row.count(0), row.count(1), row.count(2)]
            require(tuple(c) == (27, 27, 27), "kantor orthogonality")
        rows.append(row)

    cset = set()
    for r in rows:
        for lam in range(3):
            cset.add(tuple((v + lam) % 3 for v in r))
    require(len(cset) == 243, "kantor codebook size 243")

    ker_cnt = 0
    for g in range(n):
        rg = rows[g]
        if all(tuple((rg[z] + rows[h][z]) % 3 for z in range(n)) in cset for h in range(n)):
            ker_cnt += 1
    require(ker_cnt == 1, "kantor trivial kernel")

    g16_maps = []
    for c in f9:
        if c == (0, 0):
            continue
        for frob in (0, 1):
            mp = []
            for x1, x2 in g0:
                y1 = (x1[0], (-x1[1]) % 3) if frob else x1
                y2 = (x2[0], (-x2[1]) % 3) if frob else x2
                nx1, nx2 = f9_mul(c, y1), f9_mul(c, y2)
                ni = idx[(nx1, nx2)]
                require(phi[ni] == phi[idx[(x1, x2)]], "g16 preserves phi")
                mp.append(ni)
            g16_maps.append(mp)
    require(len(g16_maps) == 16, "g16 order 16")

    seen = set()
    orbit_reps = []
    orbit_sizes = []
    for pt in range(1, n):
        if pt in seen:
            continue
        orb = set(mp[pt] for mp in g16_maps)
        seen.update(orb)
        orbit_reps.append(min(orb))
        orbit_sizes.append(len(orb))
    orbit_sizes.sort()
    require(orbit_sizes == [8, 8, 8, 8, 16, 16, 16], "g16 7 orbits")

    cols = [tuple(rows[g][z] for g in range(n)) for z in range(n)]
    adj_mask = [0] * n
    triples_from_0 = 0
    for d1 in range(1, n):
        c1 = cols[d1]
        for d2 in range(d1 + 1, n):
            c2 = cols[d2]
            cnt9 = [0] * 9
            for g in range(n):
                cnt9[c1[g] * 3 + c2[g]] += 1
            if all(v == 9 for v in cnt9):
                adj_mask[d1] |= (1 << d2)
                adj_mask[d2] |= (1 << d1)
                triples_from_0 += 1

    total_uniform_triples = fdiv(triples_from_0 * n, 3)
    require(total_uniform_triples == 12312, "exact 12312 uniform triples")

    info_sets_found = 0
    for rep in orbit_reps:
        m1 = adj_mask[rep]
        cands2 = [d2 for d2 in range(1, n) if (m1 >> d2) & 1]
        for idx2, d2 in enumerate(cands2):
            m12 = m1 & adj_mask[d2]
            if m12 == 0:
                continue
            for idx3 in range(idx2 + 1, len(cands2)):
                d3 = cands2[idx3]
                if not ((m12 >> d3) & 1):
                    continue
                m123 = m12 & adj_mask[d3]
                if m123 == 0:
                    continue
                for idx4 in range(idx3 + 1, len(cands2)):
                    d4 = cands2[idx4]
                    if not ((m123 >> d4) & 1):
                        continue
                    c1, c2, c3, c4 = cols[rep], cols[d2], cols[d3], cols[d4]
                    seen81 = set()
                    for g in range(n):
                        seen81.add((c1[g], c2[g], c3[g], c4[g]))
                    if len(seen81) == 81:
                        info_sets_found += 1
    require(info_sets_found == 0, "zero information sets in Kantor code")
    return total_uniform_triples


def check_op2_families_and_dichotomy():
    for p, s in ((3, 2), (3, 3), (5, 2)):
        ps = pow(p, s)
        ps1 = pow(p, s - 1)
        phi = [((fdiv(x % (p * p), p)) * (x % p)) % p for x in range(ps)]

        def f_neg(g, z):
            d = (phi[g] + phi[z] - phi[(g + z) % ps]) % p
            return (g * z - ps1 * d) % ps

        rows = []
        cset = set()
        for g in range(ps):
            r = tuple(f_neg(g, z) for z in range(ps))
            if g > 0:
                cnt = [r.count(v) for v in range(ps)]
                for c in range(ps):
                    require(cnt[c] == cnt[(c + ps1) % ps], "cyclic orth")
            rows.append(r)
            for lam in range(ps):
                cset.add(tuple((v + lam) % ps for v in r))

        ker = [g for g in range(ps) if all(tuple((rows[g][z] + rows[h][z]) % ps for z in range(ps)) in cset for h in range(ps))]
        require(len(ker) == ps1 and len(ker) < ps, "cyclic exact kernel p^(s-1)")

        if s == 2:
            pos_row_p = [((p * z) + p * ((phi[p] + phi[z] - phi[(p + z) % ps]) % p)) % ps for z in range(ps)]
            require(all(v == 0 for v in pos_row_p), "s=2 positive sign resonance collapse")

        inv2 = fdiv(p + 1, 2)
        seen_enc = set()
        for msg in itertools.product(range(p), repeat=2 * s):
            lam = gray_inv_L(msg[0:s], p, s)
            v1 = gray_inv_L(msg[s:2 * s], p, s)
            u = (v1 - lam) % ps
            if s == 2:
                g1 = (inv2 * fdiv(u, p)) % p
                g = (u - p * g1) % ps
            else:
                g1 = fdiv(u % (p * p), p)
                g = (u - ps1 * g1) % ps
            seen_enc.add((lam, g))
            r0 = gray_eval_L(lam, p, s)
            r1 = gray_eval_L((lam + f_neg(g, 1)) % ps, p, s)
            require(r0 + r1 == msg, "cyclic lookup-free roundtrip")
        require(len(seen_enc) == ps * ps, "cyclic bijection")

    elems = [(a, b) for a in range(9) for b in range(9)]

    def eval_skew(deg_mode):
        def psi(x1, x2):
            a = x1 % 3
            b = x2 % 3
            if deg_mode == 3:
                return (a * a * b) % 3
            return (a * a * b * b) % 3

        rows = {}
        cset = set()
        for g in elems:
            r = tuple((g[0] * z[0] + g[1] * z[1] + 3 * (psi((g[0] + z[0]) % 9, (g[1] + z[1]) % 9) - psi(g[0], g[1]) - psi(z[0], z[1]))) % 9 for z in elems)
            if g != (0, 0):
                cnt = [r.count(v) for v in range(9)]
                for c in range(9):
                    require(cnt[c] == cnt[(c + 3) % 9], "skew orth")
            rows[g] = r
            for lam in range(9):
                cset.add(tuple((v + lam) % 9 for v in r))
        ker = [g for g in elems if all(tuple((rows[g][i] + rows[h][i]) % 9 for i in range(81)) in cset for h in elems)]
        return rows, ker

    _, ker_deg3 = eval_skew(3)
    require(len(ker_deg3) == 81, "degree 3 absorbed into full additive kernel 81")

    rows_q4, ker_deg4 = eval_skew(4)
    require(len(ker_deg4) == 9, "quartic skew true non-additive kernel 9")

    idx_e1 = elems.index((1, 0))
    idx_e2 = elems.index((0, 1))
    seen_q4 = set()
    for msg in itertools.product(range(3), repeat=6):
        lam = gray_inv_L(msg[0:2], 3, 2)
        v1 = gray_inv_L(msg[2:4], 3, 2)
        v2 = gray_inv_L(msg[4:6], 3, 2)
        u1 = (v1 - lam) % 9
        u2 = (v2 - lam) % 9
        g01 = u1 % 3
        g02 = u2 % 3
        d1 = (g02 * g02 * (1 + 2 * g01)) % 3
        d2 = (g01 * g01 * (1 + 2 * g02)) % 3
        g1 = (u1 - 3 * d1) % 9
        g2 = (u2 - 3 * d2) % 9
        seen_q4.add((lam, g1, g2))
        r0 = gray_eval_L(lam, 3, 2)
        r1 = gray_eval_L((lam + rows_q4[(g1, g2)][idx_e1]) % 9, 3, 2)
        r2 = gray_eval_L((lam + rows_q4[(g1, g2)][idx_e2]) % 9, 3, 2)
        require(r0 + r1 + r2 == msg, "quartic lookup-free roundtrip")
    require(len(seen_q4) == 729, "quartic 729 bijection")

    g25 = [(u, v) for u in range(5) for v in range(5)]
    for deg_d in (0, 1, 2, 3, 4):
        def f_d(h, g):
            u, v = h
            x, y = g
            pv = 1 if deg_d == 0 else pow(v, deg_d, 5)
            py = 1 if deg_d == 0 else pow(y, deg_d, 5)
            sv = (v + y) % 5
            psv = 1 if deg_d == 0 else pow(sv, deg_d, 5)
            return 5 * ((-u * y - x * v + pv + py - psv) % 5)

        cws = set(
            tuple((a + f_d(h, (x, y))) % 25 for h in g25)
            for x in range(5)
            for y in range(5)
            for a in range(25)
        )
        require(len(cws) == 625, "f5 feistel size 625")
        c1 = tuple(f_d(h, (0, 1)) % 25 for h in g25)
        c2 = tuple(f_d(h, (0, 2)) % 25 for h in g25)
        c12 = tuple((c1[i] + c2[i]) % 25 for i in range(25))
        if deg_d <= 3:
            require(c12 in cws, "deg le 3 additive dichotomy")
        else:
            require(c12 not in cws, "deg 4 non-additive dichotomy")


def check_op3_t27_and_unit_counterexample():
    ex212_rows = [
        (0, 0, 0, 0, 0, 0, 0, 0),
        (0, 1, 3, 0, 2, 3, 1, 2),
        (0, 3, 2, 2, 3, 1, 1, 0),
        (0, 0, 2, 2, 1, 3, 3, 1),
        (0, 2, 3, 1, 2, 0, 3, 1),
        (0, 3, 1, 3, 0, 1, 2, 2),
        (0, 1, 1, 3, 3, 2, 0, 2),
        (0, 2, 0, 1, 1, 2, 2, 3),
    ]
    ex212_code = set(
        tuple((v + lam) % 4 for v in r)
        for r in ex212_rows
        for lam in range(4)
    )
    scaled = tuple((3 * v) % 4 for v in ex212_rows[1])
    require(scaled == (0, 3, 1, 0, 2, 1, 3, 2) and scaled not in ex212_code, "ex212 unit counterexample")

    phi9 = [((fdiv(x, 3)) * (x % 3)) % 3 for x in range(9)]

    def f9_neg(g, z):
        return (g * z - 3 * ((phi9[g] + phi9[z] - phi9[(g + z) % 9]) % 3)) % 9

    coords = [(z, y) for z in range(9) for y in range(3)]
    cidx = {pt: i for i, pt in enumerate(coords)}

    def gray_word(g, lam):
        out = []
        for z, y in coords:
            v = (f9_neg(g, z) + lam) % 9
            b0, b1 = v % 3, fdiv(v, 3)
            out.append((b1 + b0 * y) % 3)
        return tuple(out)

    code_im = set(gray_word(g, lam) for g in range(9) for lam in range(9))
    require(len(code_im) == 81, "gray image size 81")

    perms = []
    for a, b, c in itertools.product(range(3), repeat=3):
        perm = tuple(cidx[(((1 + 3 * b) * z + 3 * a) % 9, (y + c) % 3)] for z, y in coords)
        perms.append(perm)
        for cw in code_im:
            moved = tuple(cw[perm[i]] for i in range(27))
            require(moved in code_im, "T27 preserves Gray code")
    require(len(set(perms)) == 27, "T27 faithful order 27")

    orbits = set()
    for i in range(27):
        orbits.add(frozenset(p[i] for p in perms))
    require(len(orbits) == 3 and all(len(o) == 9 for o in orbits), "T27 3 orbits of size 9")

    j_set = {cidx[(0, 0)], cidx[(0, 1)], cidx[(1, 0)], cidx[(1, 1)]}
    j_images = [sum(1 << p[i] for i in j_set) for p in perms]
    active_union = 0
    for jm in j_images:
        active_union |= jm
    active_pts = [i for i in range(27) if (active_union >> i) & 1]
    require(len(active_pts) == 18, "18 active coordinates in O0 U O1")

    checked_sub = 0
    for w in range(0, 6):
        for comb in itertools.combinations(active_pts, w):
            emask = 0
            for idx_e in comb:
                emask |= (1 << idx_e)
            ok_avoid = any((emask & jm) == 0 for jm in j_images)
            require(ok_avoid, "weight le 5 avoidable")
            checked_sub += 1
    require(checked_sub == 12616, "exact 12616 subsets checked")

    u_star = sum(1 << cidx[pt] for pt in ((1, 0), (1, 1), (4, 0), (4, 1), (7, 0), (7, 1)))
    u_dstar = sum(1 << cidx[pt] for pt in ((0, 0), (3, 0), (6, 0), (1, 2), (4, 2), (7, 2)))
    require(all((u_star & jm) != 0 for jm in j_images), "U* unavoidable weight 6")
    require(all((u_dstar & jm) != 0 for jm in j_images), "U** unavoidable weight 6")
    return checked_sub


def run_core_checks():
    triples = check_op1_kantor()
    check_op2_families_and_dichotomy()
    sub_cnt = check_op3_t27_and_unit_counterexample()
    return (
        "ARMARIO_2612_39094 PASS op1_triples=" + str(triples)
        + " op1_infosets=0 op2_deg3_ker=81 op2_deg4_ker=9 op3_sub=" + str(sub_cnt)
        + " op3_t_PD=5"
    )


# MUTATION_GUARD_SPLIT


def audit_source_hygiene(raw):
    require(all(b < 128 for b in raw), "ascii only")
    require(47 not in raw and 92 not in raw, "no slashes")
    text = raw.decode("ascii")
    kw_a = "ass" + "ert "
    kw_f = "flo" + "at("
    require(kw_a not in text and kw_f not in text, "forbidden tokens")


def run_mutation_guard():
    src_path = os.path.abspath(__file__)
    with open(src_path, "rb") as f:
        raw = f.read()
    audit_source_hygiene(raw)
    src = raw.decode("ascii")
    split_tag = "# MUTATION_GUARD_" + "SPLIT"
    code_body, sep, guard_tail = src.partition(split_tag)
    require(sep == split_tag, "split marker")

    mutations = [
        ("M01_kantor_hist", "require(tuple(hist) == (33, 24, 24),", "require(tuple(hist) == (32, 25, 24),"),
        ("M02_kantor_orth", "require(tuple(c) == (27, 27, 27),", "require(tuple(c) == (26, 28, 27),"),
        ("M03_kantor_ker", "require(ker_cnt == 1,", "require(ker_cnt == 3,"),
        ("M04_g16_orbits", "require(orbit_sizes == [8, 8, 8, 8, 16, 16, 16],", "require(orbit_sizes == [8, 8, 8, 16, 16, 16],"),
        ("M05_triples_cnt", "require(total_uniform_triples == 12312,", "require(total_uniform_triples == 12311,"),
        ("M06_infosets_0", "require(info_sets_found == 0,", "require(info_sets_found == 1,"),
        ("M07_cyc_sign", "return (g * z - ps1 * d) % ps", "return (g * z + ps1 * d) % ps"),
        ("M08_cyc_inv2", "g1 = (inv2 * fdiv(u, p)) % p", "g1 = fdiv(u, p) % p"),
        ("M09_cyc_ker", "require(len(ker) == ps1 and len(ker) < ps,", "require(len(ker) == ps,"),
        ("M10_s2_collapse", "require(all(v == 0 for v in pos_row_p),", "require(any(v != 0 for v in pos_row_p),"),
        ("M11_deg3_ker", "require(len(ker_deg3) == 81,", "require(len(ker_deg3) == 9,"),
        ("M12_deg4_ker", "require(len(ker_deg4) == 9,", "require(len(ker_deg4) == 81,"),
        ("M13_q4_dec", "d1 = (g02 * g02 * (1 + 2 * g01)) % 3", "d1 = (g02 * (1 + 2 * g01)) % 3"),
        ("M14_q4_bij", "require(len(seen_q4) == 729,", "require(len(seen_q4) == 728,"),
        ("M15_f5_deg3", 'require(c12 in cws, "deg le 3 additive dichotomy")', 'require(c12 not in cws, "deg le 3 additive dichotomy")'),
        ("M16_f5_deg4", 'require(c12 not in cws, "deg 4 non-additive dichotomy")', 'require(c12 in cws, "deg 4 non-additive dichotomy")'),
        ("M17_ex212", "scaled not in ex212_code,", "scaled in ex212_code,"),
        ("M18_t27_ord", "require(len(set(perms)) == 27,", "require(len(set(perms)) == 9,"),
        ("M19_t27_orb", "require(len(orbits) == 3 and all(len(o) == 9", "require(len(orbits) == 1 and all(len(o) == 27"),
        ("M20_t27_sub", "require(checked_sub == 12616,", "require(checked_sub == 12615,"),
        ("M21_ustar", 'require(all((u_star & jm) != 0 for jm in j_images), "U* unavoidable weight 6")', 'require(any((u_star & jm) == 0 for jm in j_images), "U* unavoidable weight 6")'),
        ("M22_udstar", 'require(all((u_dstar & jm) != 0 for jm in j_images), "U** unavoidable weight 6")', 'require(any((u_dstar & jm) == 0 for jm in j_images), "U** unavoidable weight 6")'),
    ]

    env = dict(os.environ)
    env["PYTHONUTF8"] = "0"
    killed = 0
    with tempfile.TemporaryDirectory() as tmpdir:
        for name, target, repl in mutations:
            require(code_body.count(target) == 1, "unique anchor " + name)
            mut_src = code_body.replace(target, repl, 1) + sep + guard_tail
            mut_file = os.path.join(tmpdir, name + ".py")
            with open(mut_file, "w", encoding="ascii", newline=chr(10)) as mf:
                mf.write(mut_src)
            proc = subprocess.run(
                [sys.executable, "-B", "-S", mut_file, "--core-only"],
                capture_output=True,
                env=env,
            )
            require(proc.returncode != 0, "mutation survived " + name)
            killed += 1
    require(killed == 22, "all 22 mutations killed")
    return "MUTATIONS_KILLED 22 OF 22"


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    core_msg = run_core_checks()
    if "--core-only" in sys.argv:
        print(core_msg)
        return
    mut_msg = run_mutation_guard()
    print(core_msg)
    print(mut_msg)
    print("ALL_CHECKS_PASS ARMARIO_2612_39094")


if __name__ == "__main__":
    main()
