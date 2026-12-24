import os
import subprocess
import sys
import tempfile


class VerificationError(Exception):
    pass


def require(cond, msg):
    if not cond:
        raise VerificationError(msg)


def build_prime_field(p):
    elems = list(range(p))
    add = [[(a + b) % p for b in elems] for a in elems]
    sub = [[(a - b) % p for b in elems] for a in elems]
    mul = [[(a * b) % p for b in elems] for a in elems]
    inv = [0] * p
    for a in range(1, p):
        for b in range(1, p):
            if (a * b) % p == 1:
                inv[a] = b
                break
        require(inv[a] != 0, "prime field inverse missing")
    return p, add, sub, mul, inv


def poly_mul_mod_f2(a, b, mod):
    deg_m = mod.bit_length() - 1
    res = 0
    xa = a
    yb = b
    while yb > 0:
        if yb & 1:
            res ^= xa
        xa <<= 1
        if (xa >> deg_m) & 1:
            xa ^= mod
        yb >>= 1
    return res


def build_gf2_ext(deg, mod):
    q = 1 << deg
    elems = list(range(q))
    add = [[a ^ b for b in elems] for a in elems]
    sub = [[a ^ b for b in elems] for a in elems]
    mul = [[poly_mul_mod_f2(a, b, mod) for b in elems] for a in elems]
    inv = [0] * q
    for a in range(1, q):
        for b in range(1, q):
            if mul[a][b] == 1:
                inv[a] = b
                break
        require(inv[a] != 0, "gf2 ext inverse missing")
    return q, add, sub, mul, inv


def build_gf9():
    elems = [(a, b) for b in range(3) for a in range(3)]
    idx = {el: i for i, el in enumerate(elems)}
    add = [[0] * 9 for _ in range(9)]
    sub = [[0] * 9 for _ in range(9)]
    mul = [[0] * 9 for _ in range(9)]
    for i, (a0, a1) in enumerate(elems):
        for j, (b0, b1) in enumerate(elems):
            add[i][j] = idx[((a0 + b0) % 3, (a1 + b1) % 3)]
            sub[i][j] = idx[((a0 - b0) % 3, (a1 - b1) % 3)]
            c0 = (a0 * b0 - a1 * b1) % 3
            c1 = (a0 * b1 + a1 * b0) % 3
            mul[i][j] = idx[(c0, c1)]
    inv = [0] * 9
    for a in range(1, 9):
        for b in range(1, 9):
            if mul[a][b] == 1:
                inv[a] = b
                break
        require(inv[a] != 0, "gf9 inverse missing")
    return 9, add, sub, mul, inv


def verify_field_axioms(field):
    q, add, sub, mul, inv = field
    for a in range(q):
        require(add[a][0] == a and mul[a][1] == a and mul[a][0] == 0, "id axiom")
        require(sub[a][a] == 0, "sub self")
        if a != 0:
            require(mul[a][inv[a]] == 1, "mul inv")
        for b in range(q):
            require(add[a][b] == add[b][a] and mul[a][b] == mul[b][a], "comm")
            require(add[sub[a][b]][b] == a, "sub add")
    for a in range(q):
        for b in range(q):
            for c in range(q):
                lhs = mul[a][add[b][c]]
                rhs = add[mul[a][b]][mul[a][c]]
                require(lhs == rhs, "distrib")


def canonical_pg2_point(vec, field):
    q, add, sub, mul, inv = field
    x0, x1, x2 = vec
    if x0 != 0:
        s = inv[x0]
    elif x1 != 0:
        s = inv[x1]
    elif x2 != 0:
        s = inv[x2]
    else:
        raise VerificationError("zero vector in pg2")
    return (mul[s][x0], mul[s][x1], mul[s][x2])


def check_polarity_graph(field):
    q, add, sub, mul, inv = field
    pts = []
    for a in range(q):
        for b in range(q):
            pts.append((1, a, b))
    for b in range(q):
        pts.append((0, 1, b))
    pts.append((0, 0, 1))
    n = len(pts)
    require(n == q * q + q + 1, "pg2 point count")
    pt_idx = {pt: i for i, pt in enumerate(pts)}

    def dot(u, v):
        t0 = mul[u[0]][v[0]]
        t1 = mul[u[1]][v[1]]
        t2 = mul[u[2]][v[2]]
        return add[add[t0][t1]][t2]

    def cross(u, v):
        c0 = sub[mul[u[1]][v[2]]][mul[u[2]][v[1]]]
        c1 = sub[mul[u[2]][v[0]]][mul[u[0]][v[2]]]
        c2 = sub[mul[u[0]][v[1]]][mul[u[1]][v[0]]]
        return (c0, c1, c2)

    adj_h = [0] * n
    self_orth = 0
    for i in range(n):
        ui = pts[i]
        if dot(ui, ui) == 0:
            self_orth += 1
        mask = 0
        for j in range(n):
            if i != j and dot(ui, pts[j]) == 0:
                mask |= (1 << j)
        adj_h[i] = mask

    require(self_orth == q + 1, "self orthogonal count")
    degs = [bin(mask).count("1") for mask in adj_h]
    require(min(degs) == q and max(degs) == q + 1, "polarity degree spectrum")
    require(degs.count(q) == q + 1, "degree q count")
    require(degs.count(q + 1) == q * q, "degree q plus 1 count")

    m = q + 2
    delta_g = (n - 1) - max(degs)
    require(delta_g == n - m, "complement min degree")

    dom_edges_g = 0
    edges_g = 0
    for i in range(n):
        for j in range(i + 1, n):
            if ((adj_h[i] >> j) & 1) == 0:
                edges_g += 1
                common_h = adj_h[i] & adj_h[j]
                if common_h == 0:
                    dom_edges_g += 1
                z = cross(pts[i], pts[j])
                require(z != (0, 0, 0), "cross nonzero")
                cz = canonical_pg2_point(z, field)
                zi = pt_idx[cz]
                require(zi != i and zi != j, "cross distinct")
                require(((common_h >> zi) & 1) == 1, "cross common neighbor")
                require(bin(common_h).count("1") == 1, "unique common neighbor")

    require(dom_edges_g == 0, "zero dominating edges in complement")
    a_leaves = n - 2 * m + 1
    b_leaves = 2 * m - 3
    require(2 + a_leaves + b_leaves == n, "double star order")
    require(a_leaves + 1 == n - 2 * m + 2, "double star heavy degree")
    require(a_leaves + 1 > b_leaves + 1, "q ge 4 heavy dominates")
    return n, m, edges_g


def check_positive_control_and_bounds():
    n_c = 21
    adj_h = [0] * n_c
    for i in range(n_c):
        nxt = (i + 1) % n_c
        prv = (i - 1) % n_c
        adj_h[i] = (1 << nxt) | (1 << prv)
    dom_edges = 0
    for i in range(n_c):
        for j in range(i + 1, n_c):
            if ((adj_h[i] >> j) & 1) == 0:
                if (adj_h[i] & adj_h[j]) == 0:
                    dom_edges += 1
    require(dom_edges == 168, "c21 complement dominating edge positive control")

    q3 = 3
    m3 = q3 + 2
    n3 = q3 * q3 + q3 + 1
    require(n3 - 2 * m3 + 2 < 2 * m3 - 2, "q=3 violates max degree threshold")

    def is_prime(x):
        if x < 2:
            return False
        d = 2
        while d * d <= x:
            if x % d == 0:
                return False
            d += 1
        return True

    prime_powers = set()
    for p in range(2, 205):
        if is_prime(p):
            val = p
            while val <= 205:
                prime_powers.add(val)
                val *= p

    checked_m = 0
    leaf_sharp_count = 0
    for m in range(6, 201):
        q = max(pp for pp in prime_powers if pp <= m - 2)
        n0 = q * q + q + 1
        require(q + 1 <= m - 1, "bertrand max deg complement")
        require(n0 >= 4 * m - 4, "bertrand double star admissible")
        if m >= 7:
            require(4 * (n0 + 1) > (m - 2) * (m - 2) + 2 * m, "uniform quad lb")
        if m >= 12:
            require(4 * (n0 + 1) > m * m, "strict quarter m2 lb")
        require(64 * (n0 + 1) > 31 * m * m, "global 31 over 64 lb")
        moore_cap = 1 + (m - 1) + (m - 1) * (m - 2)
        require(moore_cap == m * m - 2 * m + 2, "moore formula")
        require(n0 <= moore_cap, "polarity below moore cap")
        if (m - 2) in prime_powers and m >= 7:
            a_leaf = (m * m - 3 * m + 3) - 2 * m + 1
            require(a_leaf >= 2 * m - 2, "lemma leaf hypothesis holds")
            require(m * m - 3 * m + 4 <= m * m + 1, "lemma leaf window")
            leaf_sharp_count += 1
        checked_m += 1

    require(checked_m == 195, "checked m count")
    require(leaf_sharp_count == 56, "leaf sharp prime power count")
    return checked_m, leaf_sharp_count


def run_core_checks():
    fields = [
        build_gf2_ext(2, 7),
        build_prime_field(5),
        build_prime_field(7),
        build_gf2_ext(3, 11),
        build_gf9(),
        build_prime_field(11),
        build_prime_field(13),
    ]
    max_n = 0
    total_g_edges = 0
    for fld in fields:
        verify_field_axioms(fld)
        n_val, m_val, e_g = check_polarity_graph(fld)
        if n_val > max_n:
            max_n = n_val
        total_g_edges += e_g
    require(len(fields) == 7 and max_n == 183, "fields summary")
    checked_m, leaf_cnt = check_positive_control_and_bounds()
    return (
        "GUPTA_2612_37885 PASS fields=7 max_n=183 dom_edges=0 "
        "total_g_edges=" + str(total_g_edges)
        + " checked_m=" + str(checked_m)
        + " leaf_pp=" + str(leaf_cnt)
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
    require(sep == split_tag, "mutation split marker")

    mutations = [
        ("M01_prime_inv", "if (a * b) % p == 1:", "if (a * b) % p == 2:"),
        ("M02_gf2_mod", "xa ^= mod", "xa ^= (mod ^ 1)"),
        ("M03_gf9_mul", "c0 = (a0 * b0 - a1 * b1) % 3", "c0 = (a0 * b0 + a1 * b1) % 3"),
        ("M04_pg2_cnt", "require(n == q * q + q + 1,", "require(n == q * q + q + 2,"),
        ("M05_self_orth", "require(self_orth == q + 1,", "require(self_orth == q,"),
        ("M06_deg_min", "require(min(degs) == q and", "require(min(degs) == q + 1 and"),
        ("M07_deg_q_cnt", "require(degs.count(q) == q + 1,", "require(degs.count(q) == q,"),
        ("M08_deg_qp1_cnt", "require(degs.count(q + 1) == q * q,", "require(degs.count(q + 1) == q * q - 1,"),
        ("M09_delta_g", "delta_g = (n - 1) - max(degs)", "delta_g = n - max(degs)"),
        ("M10_cross_c0", "c0 = sub[mul[u[1]][v[2]]][mul[u[2]][v[1]]]", "c0 = add[mul[u[1]][v[2]]][mul[u[2]][v[1]]]"),
        ("M11_dom_zero", "require(dom_edges_g == 0,", "require(dom_edges_g == 1,"),
        ("M12_uniq_nbr", 'require(bin(common_h).count("1") == 1,', 'require(bin(common_h).count("1") == 2,'),
        ("M13_dstar_ord", "require(2 + a_leaves + b_leaves == n,", "require(1 + a_leaves + b_leaves == n,"),
        ("M14_c21_ctrl", "require(dom_edges == 168,", "require(dom_edges == 167,"),
        ("M15_q3_guard", "require(n3 - 2 * m3 + 2 < 2 * m3 - 2,", "require(n3 - 2 * m3 + 2 >= 2 * m3 - 2,"),
        ("M16_bert_deg", "require(q + 1 <= m - 1,", "require(q + 2 <= m - 1,"),
        ("M17_bert_adm", "require(n0 >= 4 * m - 4,", "require(n0 >= 4 * m + 40,"),
        ("M18_quad_lb", "require(4 * (n0 + 1) > (m - 2) * (m - 2) + 2 * m,", "require(4 * (n0 + 1) > 4 * m * m,"),
        ("M19_global_lb", "require(64 * (n0 + 1) > 31 * m * m,", "require(64 * (n0 + 1) > 64 * m * m,"),
        ("M20_moore_cap", "require(moore_cap == m * m - 2 * m + 2,", "require(moore_cap == m * m - 2 * m + 1,"),
        ("M21_leaf_cnt", "require(leaf_sharp_count == 56,", "require(leaf_sharp_count == 55,"),
        ("M22_gf4_poly", "build_gf2_ext(2, 7),", "build_gf2_ext(2, 5),"),
    ]

    env = dict(os.environ)
    env["PYTHONUTF8"] = "0"
    killed = 0
    with tempfile.TemporaryDirectory() as tmpdir:
        for name, target, repl in mutations:
            require(code_body.count(target) == 1, "unique mutation anchor " + name)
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
    require(killed == len(mutations) and killed == 22, "all mutations killed")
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
    print("ALL_CHECKS_PASS GUPTA_2612_37885")


if __name__ == "__main__":
    main()
