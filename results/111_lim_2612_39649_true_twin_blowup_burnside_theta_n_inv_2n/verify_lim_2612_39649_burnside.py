import math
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


def totient(n):
    res = n
    x = n
    p = 2
    while p * p <= x:
        if x % p == 0:
            while x % p == 0:
                x = fdiv(x, p)
            res = fdiv(res * (p - 1), p)
        p += 1
    if x > 1:
        res = fdiv(res * (x - 1), x)
    return res


def build_gs(s):
    m = 4 * s
    adj = [0] * m
    steps = (1, m - 1, s, 2 * s, 3 * s)
    for i in range(m):
        mask = 0
        for st in steps:
            mask |= (1 << ((i + st) % m))
        adj[i] = mask
    return m, adj


def check_true_twin_and_triangles():
    for s in range(4, 13):
        m, adj = build_gs(s)
        closed = [adj[i] | (1 << i) for i in range(m)]
        require(len(set(closed)) == m, "true twin free")

        zero_tri_edges = 0
        two_tri_edges = 0
        for i in range(m):
            for j in range(i + 1, m):
                if (adj[i] >> j) & 1:
                    tcnt = bin(adj[i] & adj[j]).count("1")
                    diff = (j - i) % m
                    if diff == 1 or diff == m - 1:
                        require(tcnt == 0, "outer edge in 0 triangles")
                        zero_tri_edges += 1
                    else:
                        require(tcnt == 2, "chord edge in 2 triangles")
                        two_tri_edges += 1
        require(zero_tri_edges == m, "characteristic C_4s edge count")
        require(two_tri_edges == 6 * s, "K4 coset chord count")

    for s in (4, 5, 6):
        m, adj = build_gs(s)
        aut_count = 0
        for shift in range(m):
            for sign in (1, -1):
                ok = True
                for i in range(m):
                    ni = (sign * i + shift) % m
                    for j in range(i + 1, m):
                        nj = (sign * j + shift) % m
                        e1 = (adj[i] >> j) & 1
                        e2 = (adj[ni] >> nj) & 1
                        if e1 != e2:
                            ok = False
                            break
                    if not ok:
                        break
                require(ok, "dihedral map is automorphism")
                aut_count += 1
        require(aut_count == 8 * s, "exact dihedral order 8s")


def burnside_even(n, s):
    require(n % 2 == 0, "even n")
    q = fdiv(n, 2)
    m = 4 * s
    if m > n:
        return 0
    g = math.gcd(m, n)
    rot_sum = 0
    for k in range(1, g + 1):
        if g % k == 0:
            rot_sum += totient(k) * math.comb(fdiv(n, k) - 1, fdiv(m, k) - 1)
    refl_sum = m * math.comb(q, 2 * s)
    num = rot_sum + refl_sum
    quo, rem = divmod(num, 8 * s)
    require(rem == 0, "burnside exact divisibility")
    return quo


def brute_orbits(n, s):
    m = 4 * s
    orbits = set()
    for bars in __import__("itertools").combinations(range(1, n), m - 1):
        comp = []
        prev = 0
        for b in bars:
            comp.append(b - prev)
            prev = b
        comp.append(n - prev)
        best = None
        for shift in range(m):
            r1 = tuple(comp[(i + shift) % m] for i in range(m))
            r2 = tuple(comp[(shift - i) % m] for i in range(m))
            cand = r1 if r1 < r2 else r2
            if best is None or cand < best:
                best = cand
        orbits.add(best)
    return len(orbits)


def check_burnside_and_asymptotics():
    for n, s in ((16, 4), (18, 4), (20, 4), (20, 5)):
        f_val = burnside_even(n, s)
        b_val = brute_orbits(n, s)
        require(f_val == b_val, "burnside matches brute enumeration")

    n32_exact = []
    n32_ceil = []
    for s in range(4, 9):
        n32_exact.append(burnside_even(32, s))
        cval = math.comb(31, 4 * s - 1)
        q_c, r_c = divmod(cval, 8 * s)
        n32_ceil.append(q_c + (1 if r_c else 0))

    require(n32_exact == [9398520, 3532144, 165288, 624, 1], "n=32 exact vector")
    tot_exact = sum(n32_exact)
    tot_ceil = sum(n32_ceil)
    require(tot_exact == 13096577 and tot_ceil == 13084808, "n=32 totals")
    require(tot_exact - tot_ceil == 11769, "n=32 surplus 11769")

    for n in range(20, 81, 2):
        s_max = fdiv(n, 4)
        total_comps = sum(math.comb(n - 1, 4 * s - 1) for s in range(4, s_max + 1))
        total_orbits = sum(burnside_even(n, s) for s in range(4, s_max + 1))
        require(total_orbits * (2 * n) >= total_comps, "sum orbits ge comps over 2n")
        if n >= 32:
            require(total_comps * 16 >= pow(2, n), "quarter sum ge 2^n over 16")
            require(total_orbits * (32 * n) >= pow(2, n), "theta 2^n over n lower bound")

    return tot_exact, tot_ceil


def run_core_checks():
    check_true_twin_and_triangles()
    tot_exact, tot_ceil = check_burnside_and_asymptotics()
    return (
        "LIM_2612_39649 PASS s_checked=4..12 n32_exact=" + str(tot_exact)
        + " n32_ceil=" + str(tot_ceil) + " surplus=" + str(tot_exact - tot_ceil)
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
        ("M01_steps", "steps = (1, m - 1, s, 2 * s, 3 * s)", "steps = (1, m - 1, s, 2 * s)"),
        ("M02_twin", "require(len(set(closed)) == m,", "require(len(set(closed)) == m - 1,"),
        ("M03_outer_tri", "require(tcnt == 0,", "require(tcnt == 1,"),
        ("M04_chord_tri", "require(tcnt == 2,", "require(tcnt == 3,"),
        ("M05_c4s_cnt", "require(zero_tri_edges == m,", "require(zero_tri_edges == m - 1,"),
        ("M06_k4_cnt", "require(two_tri_edges == 6 * s,", "require(two_tri_edges == 5 * s,"),
        ("M07_aut_ord", "require(aut_count == 8 * s,", "require(aut_count == 4 * s,"),
        ("M08_totient", "res = fdiv(res * (p - 1), p)", "res = fdiv(res * (p - 2), p)"),
        ("M09_refl", "refl_sum = m * math.comb(q, 2 * s)", "refl_sum = m * math.comb(q, 2 * s - 1)"),
        ("M10_div8s", "quo, rem = divmod(num, 8 * s)", "quo, rem = divmod(num, 4 * s)"),
        ("M11_brute", "require(f_val == b_val,", "require(f_val == b_val + 1,"),
        ("M12_n32_vec", "require(n32_exact == [9398520, 3532144, 165288, 624, 1],", "require(n32_exact == [9398521, 3532144, 165288, 624, 1],"),
        ("M13_n32_tot", "require(tot_exact == 13096577 and tot_ceil == 13084808,", "require(tot_exact == 13096576 and tot_ceil == 13084808,"),
        ("M14_surplus", "require(tot_exact - tot_ceil == 11769,", "require(tot_exact - tot_ceil == 11768,"),
        ("M15_orb_lb", "require(total_orbits * (2 * n) >= total_comps,", "require(total_orbits * n >= total_comps * 100,"),
        ("M16_qsum", "require(total_comps * 16 >= pow(2, n),", "require(total_comps * 2 >= pow(2, n),"),
        ("M17_theta_lb", "require(total_orbits * (32 * n) >= pow(2, n),", "require(total_orbits * n >= pow(2, n),"),
        ("M18_range_s", "for s in range(4, 13):", "for s in range(1, 13):"),
        ("M19_rot_sum", "rot_sum += totient(k) * math.comb(fdiv(n, k) - 1, fdiv(m, k) - 1)", "rot_sum += k * math.comb(fdiv(n, k) - 1, fdiv(m, k) - 1)"),
        ("M20_rem0", "require(rem == 0,", "require(rem == 1,"),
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
    require(killed == 20, "all 20 mutations killed")
    return "MUTATIONS_KILLED 20 OF 20"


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
    print("ALL_CHECKS_PASS LIM_2612_39649")


if __name__ == "__main__":
    main()
