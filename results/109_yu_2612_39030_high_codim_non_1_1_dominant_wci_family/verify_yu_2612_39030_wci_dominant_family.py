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


def frobenius_number(gens):
    g = 0
    for x in gens:
        require(x > 0, "positive generator")
        g = math.gcd(g, x)
    require(g == 1, "semigroup gcd must be 1")
    m = min(gens)
    if m == 1:
        return -1
    inf = 10 ** 12
    dist = [inf] * m
    dist[0] = 0
    changed = True
    while changed:
        changed = False
        for r in range(m):
            dr = dist[r]
            if dr == inf:
                continue
            for x in gens:
                nr = (r + x) % m
                cand = dr + x
                if cand < dist[nr]:
                    dist[nr] = cand
                    changed = True
    return max(dist) - m


def check_one_regular(weights, degrees, h_val):
    for w in weights:
        require(w > 1, "weight gt 1")
        require(h_val % w != 0, "weight must not divide h")
    for d in degrees:
        require(d > 1, "degree gt 1")
    max_q = max(max(weights), max(degrees))
    for q in range(2, max_q + 1):
        if h_val % q == 0:
            continue
        cw = sum(1 for w in weights if w % q == 0)
        cd = sum(1 for d in degrees if d % q == 0)
        if cd < cw:
            return False, q
    return True, 0


def check_guarded_family():
    base_a = [6, 10, 15, 7]
    base_d = [2, 420, 90]
    require(frobenius_number(base_a) == 11, "base weight Frobenius is 11")
    require(frobenius_number(base_a + base_d) == 5, "base merged Frobenius is 5")

    ok_base_reg, bad_q = check_one_regular(base_a, base_d, 1)
    require(ok_base_reg and bad_q == 0, "base 1-regularity failed")

    codims_verified = 0
    last_delta = 0
    for c in range(4, 21):
        extras = [49 + 2 * t for t in range(1, c - 2)]
        weights = base_a + extras
        degrees = base_d + [2 * x for x in extras]
        require(len(weights) == c + 1 and len(degrees) == c, "codim lengths")
        require(len(set(weights)) == len(weights), "distinct weights")
        require(len(set(degrees)) == len(degrees), "distinct degrees")
        require(set(weights).isdisjoint(set(degrees)), "d_j neq a_i")
        require(min(weights) == 6, "2 not in semigroup <a>")
        ok_reg, fail_q = check_one_regular(weights, degrees, 1)
        require(ok_reg and fail_q == 0, "guarded family 1-regularity failed")
        fa = frobenius_number(weights)
        fad = frobenius_number(weights + degrees)
        require(fa == 11 and fad == 5 and fa > fad, "Frobenius separation 11 > 5")
        delta = sum(degrees) - sum(weights)
        exp_delta = 474 + sum(extras)
        require(delta == exp_delta and delta > fa, "exact amplitude")
        last_delta = delta
        codims_verified += 1

    require(codims_verified == 17, "verified codims c=4..20")
    return codims_verified, last_delta


def check_unguarded_collisions():
    ua = [6, 10, 15, 7]
    ud = [2, 420, 90]

    def unguarded(k, i):
        aj = 6 * k + 2 * i + 3
        return aj, 2 * aj

    a00, d00 = unguarded(0, 0)
    require(a00 == 3 and d00 == 6 and d00 in ua, "collision (0,0)")
    require(frobenius_number(ua + [a00] + ud + [d00]) == 1, "collapse F(a,d)=1")

    a01, d01 = unguarded(0, 1)
    require(a01 == 5 and d01 == 10 and d01 in ua, "collision (0,1)")
    require(frobenius_number(ua + [a01]) == 9, "collapse F(a)=9 at 5")

    a02, d02 = unguarded(0, 2)
    require(a02 == 7 and a02 in ua, "duplicate weight (0,2)")

    a11, d11 = unguarded(1, 1)
    require(a11 == 11 and frobenius_number(ua + [a11]) == 9, "gap fill (1,1)")

    a20, d20 = unguarded(2, 0)
    require(a20 == 15 and a20 in ua, "duplicate weight (2,0)")

    a70, d70 = unguarded(7, 0)
    require(a70 == 45 and d70 == 90 and d70 in ud, "degree collision (7,0)")

    for bad_h in (90, 420):
        divides_any = any(bad_h % w == 0 for w in ua)
        require(divides_any, "bad h violates a_i not dividing h")

    return 6


def run_core_checks():
    codims, last_delta = check_guarded_family()
    coll_cnt = check_unguarded_collisions()
    return (
        "YU_2612_39030 PASS codims=" + str(codims)
        + " F_a=11 F_ad=5 last_delta=" + str(last_delta)
        + " unguarded_collisions=" + str(coll_cnt)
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
        ("M01_base_a", "base_a = [6, 10, 15, 7]", "base_a = [6, 10, 15, 8]"),
        ("M02_base_d", "base_d = [2, 420, 90]", "base_d = [2, 420, 89]"),
        ("M03_base_fa", "require(frobenius_number(base_a) == 11,", "require(frobenius_number(base_a) == 12,"),
        ("M04_base_fad", "require(frobenius_number(base_a + base_d) == 5,", "require(frobenius_number(base_a + base_d) == 4,"),
        ("M05_extra_shift", "extras = [49 + 2 * t for t in range(1, c - 2)]", "extras = [43 + 2 * t for t in range(1, c - 2)]"),
        ("M06_deg_mult", "degrees = base_d + [2 * x for x in extras]", "degrees = base_d + [3 * x for x in extras]"),
        ("M07_codim_len", "require(len(weights) == c + 1 and len(degrees) == c,", "require(len(weights) == c and len(degrees) == c,"),
        ("M08_min_w", "require(min(weights) == 6,", "require(min(weights) == 2,"),
        ("M09_frob_sep", "require(fa == 11 and fad == 5 and fa > fad,", "require(fa == 9 and fad == 5 and fa > fad,"),
        ("M10_delta_const", "exp_delta = 474 + sum(extras)", "exp_delta = 475 + sum(extras)"),
        ("M11_codim_cnt", "require(codims_verified == 17,", "require(codims_verified == 16,"),
        ("M12_c00_val", "require(a00 == 3 and d00 == 6 and d00 in ua,", "require(a00 == 4 and d00 == 6 and d00 in ua,"),
        ("M13_c00_frob", "require(frobenius_number(ua + [a00] + ud + [d00]) == 1,", "require(frobenius_number(ua + [a00] + ud + [d00]) == 5,"),
        ("M14_c01_frob", "require(frobenius_number(ua + [a01]) == 9,", "require(frobenius_number(ua + [a01]) == 11,"),
        ("M15_c02_val", "require(a02 == 7 and a02 in ua,", "require(a02 == 8 and a02 in ua,"),
        ("M16_c11_val", "require(a11 == 11 and frobenius_number(ua + [a11]) == 9,", "require(a11 == 13 and frobenius_number(ua + [a11]) == 9,"),
        ("M17_c20_val", "require(a20 == 15 and a20 in ua,", "require(a20 == 17 and a20 in ua,"),
        ("M18_c70_val", "require(a70 == 45 and d70 == 90 and d70 in ud,", "require(a70 == 47 and d70 == 90 and d70 in ud,"),
        ("M19_bad_h", "for bad_h in (90, 420):", "for bad_h in (1, 13):"),
        ("M20_frob_ret", "return max(dist) - m", "return max(dist) - m + 1"),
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
    require(killed == len(mutations) and killed == 20, "all mutations killed")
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
    print("ALL_CHECKS_PASS YU_2612_39030")


if __name__ == "__main__":
    main()
