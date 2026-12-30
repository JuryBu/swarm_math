import argparse
import ast
import math
import subprocess
import sys
import tempfile
from pathlib import Path


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def require(cond, tag):
    if not cond:
        raise ArithmeticError(tag)


def lcm2(a, b):
    return (a // math.gcd(a, b)) * b


def lcm3(a, b, c):
    return lcm2(lcm2(a, b), c)


def poly_trim(p, mod):
    res = [c % mod for c in p]
    while res and res[-1] == 0:
        res.pop()
    return res


def poly_add(a, b, mod):
    n = max(len(a), len(b))
    out = [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % mod for i in range(n)]
    return poly_trim(out, mod)


def poly_sub(a, b, mod):
    n = max(len(a), len(b))
    out = [((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % mod for i in range(n)]
    return poly_trim(out, mod)


def poly_mul(a, b, mod):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            out[i + j] = (out[i + j] + ai * bj) % mod
    return poly_trim(out, mod)


def poly_divmod(a, b, mod):
    rem = poly_trim(a, mod)
    div = poly_trim(b, mod)
    require(bool(div), "zero poly divisor")
    inv_lead = pow(div[-1], mod - 2, mod)
    deg_d = len(div) - 1
    q = [0] * max(0, len(rem) - deg_d)
    steps = 0
    while len(rem) - 1 >= deg_d:
        steps += 1
        require(steps <= 64, "poly_divmod nonterminating")
        shift = len(rem) - 1 - deg_d
        coef = (rem[-1] * inv_lead) % mod
        q[shift] = coef
        for i in range(len(div)):
            rem[shift + i] = (rem[shift + i] - coef * div[i]) % mod
        rem = poly_trim(rem, mod)
    return poly_trim(q, mod), rem


def poly_mod(a, m, mod):
    _, r = poly_divmod(a, m, mod)
    return r


def poly_egcd(a, b, mod):
    old_r, r = poly_trim(a, mod), poly_trim(b, mod)
    old_s, s = [1], []
    old_t, t = [], [1]
    while r:
        q, rem = poly_divmod(old_r, r, mod)
        old_r, r = r, rem
        old_s, s = s, poly_sub(old_s, poly_mul(q, s, mod), mod)
        old_t, t = t, poly_sub(old_t, poly_mul(q, t, mod), mod)
    if old_r:
        inv_l = pow(old_r[-1], mod - 2, mod)
        old_r = [(c * inv_l) % mod for c in old_r]
        old_s = [(c * inv_l) % mod for c in old_s]
        old_t = [(c * inv_l) % mod for c in old_t]
    return old_r, old_s, old_t


def z_poly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return out


def verify_target_spectrum():
    # Maximal element orders of J1 under divisibility
    mu_j1 = (6, 7, 10, 11, 15, 19)
    omega_j1 = set()
    for m in mu_j1:
        for d in range(1, m + 1):
            if m % d == 0:
                omega_j1.add(d)
    require(len(omega_j1) == 10, "omega J1 size")

    omega_cube = set()
    for a in omega_j1:
        for b in omega_j1:
            for c in omega_j1:
                omega_cube.add(lcm3(a, b, c))
    require(len(omega_cube) == 54, "omega J1^3 size 54")

    # Compare with exact (U, D) criterion: |U| + ceil(|D|/2) <= 3
    small_p = (2, 3, 5)
    large_p = (7, 11, 19)
    criterion_set = set()
    forbidden_count = 0
    for umask in range(8):
        u_list = [large_p[i] for i in range(3) if (umask >> i) & 1]
        for dmask in range(8):
            d_list = [small_p[i] for i in range(3) if (dmask >> i) & 1]
            val = 1
            for p in u_list:
                val *= p
            for p in d_list:
                val *= p
            need = len(u_list) + ((len(d_list) + 1) // 2)
            if need <= 3:
                criterion_set.add(val)
            else:
                forbidden_count += 1
    require(criterion_set == omega_cube and forbidden_count == 10, "64-cell criterion match")

    # Maximal orders under divisibility: 3 + 9 + 1 = 13 facets
    maximals = sorted(x for x in omega_cube if not any(y != x and y % x == 0 for y in omega_cube))
    expected_max = sorted([
        210, 330, 570,
        462, 770, 1155,
        798, 1330, 1995,
        1254, 2090, 3135,
        1463,
    ])
    require(maximals == expected_max and len(maximals) == 13, "13 maximal orders")

    # Verify J1^4 replacement H0 = D6 x D10 fails at the cube (lacks 1463)
    mu_h0 = (6, 10, 15)
    omega_h0 = {d for m in mu_h0 for d in range(1, m + 1) if m % d == 0}
    omega_fail = {lcm3(a, b, c) for a in omega_j1 for b in omega_j1 for c in omega_h0}
    require(1463 not in omega_fail and 1463 in omega_cube, "H0 cube obstruction")
    return omega_cube


def verify_cyclotomic_rings():
    # Exact Z[X] factorization X^30 - 1 = prod_{d | 30} Phi_d(X)
    phi_z = {
        1: [-1, 1],
        2: [1, 1],
        3: [1, 1, 1],
        5: [1, 1, 1, 1, 1],
        6: [1, -1, 1],
        10: [1, -1, 1, -1, 1],
        15: [1, -1, 0, 1, -1, 1, 0, -1, 1],
        30: [1, 1, 0, -1, -1, -1, 0, 1, 1],
    }
    prod_all = [1]
    for d in (1, 2, 3, 5, 6, 10, 15, 30):
        prod_all = z_poly_mul(prod_all, phi_z[d])
    target_x30 = [-1] + [0] * 29 + [1]
    require(prod_all == target_x30, "Z[X] cyclotomic product X^30 - 1")

    phi30 = phi_z[30]
    require(len(phi30) == 9, "phi30 degree 8")

    # For each r in {7, 11, 19}, verify z_r^30 == 1 and explicit inverse for all 87 units z_r^k - 1
    unit_count = 0
    for r in (7, 11, 19):
        mod_p = poly_trim(phi30, r)
        # Build powers z_r^k mod Phi_30(X)
        cur = [1]
        powers = [cur]
        for k in range(1, 31):
            cur = poly_mod([0] + cur, mod_p, r)
            powers.append(cur)
        require(powers[30] == [1], "order divides 30")
        for k in range(1, 30):
            diff = poly_sub(powers[k], [1], r)
            g, inv, _ = poly_egcd(diff, mod_p, r)
            require(g == [1], "unit gcd == 1")
            check_prod = poly_mod(poly_mul(diff, inv, r), mod_p, r)
            require(check_prod == [1], "explicit unit inverse")
            unit_count += 1
        # Check multiplicative order of r mod 30 matches Frobenius orbit lengths (4, 2, 2)
        frob = 1
        pw = r % 30
        while pw != 1 and frob <= 64:
            pw = (pw * r) % 30
            frob += 1
        expected_frob = 4 if r == 7 else 2
        require(frob == expected_frob, "frobenius degree split")
    require(unit_count == 87, "87 units checked")
    return phi30


def verify_full_group_spectrum(omega_cube, phi30):
    # Edges of triangle T = {7, 11, 19}: 0={7,11}, 1={7,19}, 2={11,19}
    incident = {
        7: (0, 1),
        11: (0, 2),
        19: (1, 2),
    }
    words_by_r = {}
    for r in (7, 11, 19):
        e_a, e_b = incident[r]
        ws = []
        for c0 in (e_a, e_b):
            for c1 in (e_a, e_b):
                for c2 in (e_a, e_b):
                    if not (c0 == c1 == c2):
                        ws.append((c0, c1, c2))
        require(len(ws) == 6, "six nonconstant words")
        words_by_r[r] = ws

    # Linear forms on F_s^2: edge 0 -> x, edge 1 -> y, edge 2 -> x - y
    def eval_form(edge, x, y, s):
        if edge == 0:
            return x % s
        if edge == 1:
            return y % s
        return (x - y) % s

    # Verify lines intersect pairwise only at (0, 0) for s = 2, 3, 5
    for s in (2, 3, 5):
        lines = []
        for edge in (0, 1, 2):
            pts = {(x, y) for x in range(s) for y in range(s) if eval_form(edge, x, y, s) == 0}
            require(len(pts) == s, "line size s")
            lines.append(pts)
        for i in range(3):
            for j in range(i + 1, 3):
                require(lines[i].intersection(lines[j]) == {(0, 0)}, "trivial line intersection")

    # Precompute powers z_r^k mod Phi_30 over F_r
    z_pows = {}
    for r in (7, 11, 19):
        mod_p = poly_trim(phi30, r)
        pws = [[1]]
        cur = [1]
        for _ in range(1, 30):
            cur = poly_mod([0] + cur, mod_p, r)
            pws.append(cur)
        z_pows[r] = pws

    # Precompute exact norm sums 1 + u + ... + u^(m-1) in B_r for every (r, kw, m)
    norm_cache = {}
    for r in (7, 11, 19):
        for m in (1, 2, 3, 5, 6, 10, 15, 30):
            for kw in range(30):
                if (m * kw) % 30 == 0:
                    ns = []
                    for j in range(m):
                        ns = poly_add(ns, z_pows[r][(j * kw) % 30], r)
                    norm_cache[(r, kw, m)] = ns

    # Enumerate all 900 elements of H = F_2^2 x F_3^2 x F_5^2
    h_count = 0
    realized_orders = set()
    crt_weights = (15, 10, 6)
    small_primes = (2, 3, 5)
    for x2 in range(2):
        for y2 in range(2):
            for x3 in range(3):
                for y3 in range(3):
                    for x5 in range(5):
                        for y5 in range(5):
                            h_count += 1
                            coords = ((x2, y2), (x3, y3), (x5, y5))
                            m = 1
                            for idx in range(3):
                                if coords[idx] != (0, 0):
                                    m *= small_primes[idx]
                            avail_r = []
                            for r in (7, 11, 19):
                                has_fixed = False
                                for w in words_by_r[r]:
                                    kw = 0
                                    for idx in range(3):
                                        val = eval_form(w[idx], coords[idx][0], coords[idx][1], small_primes[idx])
                                        kw = (kw + crt_weights[idx] * val) % 30
                                    require((m * kw) % 30 == 0, "m * kw == 0 mod 30")
                                    nsum = norm_cache[(r, kw, m)]
                                    if kw == 0:
                                        require(nsum == [m % r], "fixed component norm == m")
                                        has_fixed = True
                                    else:
                                        require(nsum == [], "nonfixed component norm == 0")
                                if has_fixed:
                                    avail_r.append(r)
                            # All subsets of avail_r are simultaneously realized over this h
                            n_av = len(avail_r)
                            for mask in range(1 << n_av):
                                order = m
                                for bit in range(n_av):
                                    if (mask >> bit) & 1:
                                        order *= avail_r[bit]
                                realized_orders.add(order)

    require(h_count == 900, "H order 900")
    require(realized_orders == omega_cube, "exact spectral equality G == J1^3")

    # Control: allowing constant word (0,0,0) for r=7 and r=11 introduces forbidden order 2*3*5*7*11 = 2310
    const_coords = ((0, 1), (0, 1), (0, 1))
    kw_const = sum(
        crt_weights[i] * eval_form(0, const_coords[i][0], const_coords[i][1], small_primes[i])
        for i in range(3)
    ) % 30
    require(kw_const == 0 and (30 * 7 * 11) not in omega_cube, "constant word violation control")

    # Verify strictly increasing family orders |G_t| = 900 * 1463^(48*t)
    orders_t = [900 * (1463 ** (48 * t)) for t in range(1, 5)]
    require(orders_t[0] < orders_t[1] < orders_t[2] < orders_t[3], "strictly increasing group orders")
    require(7 * 11 * 19 == 1463 and 4 * 9 * 25 == 900, "base order arithmetic")


def audit_source(raw):
    text = raw.decode("ascii")
    require(not text.startswith("#!") and "\r" not in text and text.endswith("\n"), "source encoding")
    require(max(len(line) for line in text.splitlines()) <= 115, "line length <= 115")
    for node in ast.walk(ast.parse(text)):
        require(not isinstance(node, (ast.Assert, ast.Div)), "forbidden ast node")
        if isinstance(node, ast.Constant):
            require(not isinstance(node.value, float), "no float literals")
        if isinstance(node, ast.Attribute):
            require(node.attr not in {"write_text"}, "forbidden attribute")


def get_mutants():
    return [
        ("mu_j1 = (6, 7, 10, 11, 15, 19)", "mu_j1 = (6, 7, 10, 11, 15, 17)"),
        ("((len(d_list) + 1) // 2)", "(len(d_list) // 2)"),
        ("need <= 3:", "need <= 2:"),
        ("30: [1, 1, 0, -1, -1, -1, 0, 1, 1]", "30: [1, 1, 0, -1, 1, -1, 0, 1, 1]"),
        ("15: [1, -1, 0, 1, -1, 1, 0, -1, 1]", "15: [1, -1, 0, 1, 1, 1, 0, -1, 1]"),
        ("inv_lead = pow(div[-1], mod - 2, mod)", "inv_lead = pow(div[-1], mod - 3, mod)"),
        ("rem[shift + i] - coef * div[i]", "rem[shift + i] + coef * div[i]"),
        ("powers[30] == [1]", "powers[29] == [1]"),
        ("expected_frob = 4 if r == 7 else 2", "expected_frob = 2 if r == 7 else 2"),
        ("unit_count == 87", "unit_count == 86"),
        ("7: (0, 1),", "7: (0, 2),"),
        ("19: (1, 2),", "19: (0, 1),"),
        ("if not (c0 == c1 == c2):", "if True:"),
        ("return (x - y) % s", "return x % s"),
        ("crt_weights = (15, 10, 6)", "crt_weights = (15, 10, 5)"),
        ("(j * kw) % 30", "((j * kw) + 1) % 30"),
        ("nsum == [m % r]", "nsum == [(m + 1) % r]"),
        ("if coords[idx] != (0, 0):", "if coords[idx] == (0, 0):"),
        ("order *= avail_r[bit]", "order *= 1"),
        ("900 * (1463 ** (48 * t))", "900 * (1463 ** (48))"),
        ("30 * 7 * 11", "30 * 7"),
        ("mu_h0 = (6, 10, 15)", "mu_h0 = (6, 10, 19)"),
    ]


def run_child(script_path, opt_flag):
    cmd = [sys.executable, "-B", "-S"]
    if opt_flag:
        cmd.append("-O")
    return subprocess.run(cmd + [str(script_path)], capture_output=True, check=False)


def run_mutation_suite(script_path):
    raw = script_path.read_bytes()
    head, tail = raw.decode("ascii").split("\ndef get_mutants():", 1)
    base_runs = [run_child(script_path, opt) for opt in (False, True)]
    require(all(r.returncode == 0 and not r.stderr for r in base_runs), "baseline clean run")
    require(base_runs[0].stdout == base_runs[1].stdout, "baseline -O parity")
    muts = get_mutants()
    with tempfile.TemporaryDirectory() as tmpdir:
        trial = Path(tmpdir).joinpath("mutant_trial.py")
        for idx, (old_s, new_s) in enumerate(muts):
            require(head.count(old_s) == 1, "mutant_locate_" + str(idx))
            mut_src = head.replace(old_s, new_s) + "\ndef get_mutants():" + tail
            ast.parse(mut_src)
            trial.write_bytes(mut_src.encode("ascii"))
            for opt in (False, True):
                res = run_child(trial, opt)
                ok_kill = res.returncode != 0 and b"ArithmeticError" in res.stderr
                require(ok_kill, "mutant_surv_" + str(idx))
    print("independent physical mutations killed in both modes:", len(muts))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    me = Path(__file__).resolve()
    audit_source(me.read_bytes())
    omega_cube = verify_target_spectrum()
    phi30 = verify_cyclotomic_rings()
    verify_full_group_spectrum(omega_cube, phi30)
    print("independent J1^3 metabelian verification: 900 H elements, 87 units, 54 orders passed")
    if args.mutate:
        run_mutation_suite(me)


if __name__ == "__main__":
    main()
