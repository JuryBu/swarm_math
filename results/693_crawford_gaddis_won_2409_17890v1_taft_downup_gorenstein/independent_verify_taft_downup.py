"""Zero-shared-code independent exact verifier for Taft down-up AS-Gorenstein criterion.

Checks five orthogonal aspects directly from manuscript.md using only Python 3.9+
standard library exact integers and rationals (no floats, no true division, no assert):
1. Simplicial affine semigroup embedding S -> K[b, c, z] and direct Apery-set
   intersection maximal-element test (Rosales-Garcia-Sanchez 1998) for 2 <= n <= 36.
2. Direct cyclotomic-field Q[w]/(Phi_n(w)) Molien trace averaging of [1, Lemma 6.11]
   for all 2 <= n <= 12, confirming exact vanishing of irrational basis components
   and exact match with the Apery-set numerator and Hilbert reciprocity exponent.
3. Independent coprime divisor-pair (D, E) inversion enumerator for 2 <= n <= 60,
   plus exact reproduction of all 15 rows and 12 uncircled entries of [1, Table 1].
4. Constructive modular-inverse proof of the 2m+1 odd prime-power count and explicit
   degenerate-box (B=1, C=1, n=2), hdet non-equivalence, and root-order branch checks.
5. Physical single-line mathematical mutation suite (--mutate) across 22 distinct edits.
"""

import argparse
import ast
from fractions import Fraction
from math import gcd
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def check(cond, tag):
    if not cond:
        raise RuntimeError("FAIL:" + tag)


def criterion(n, k):
    r = k + 1
    s = 2 * k + 1
    d_gcd = gcd(n, r)
    e_gcd = gcd(n, s)
    h_val = 2 if e_gcd == 1 else e_gcd
    return ((h_val * r + d_gcd * s) % n == 0), (h_val + 2 * d_gcd), (d_gcd, e_gcd, h_val)


def semigroup_apery_intersection(n, k):
    # Embed S -> K[b, c, z]: a -> (n-1, 0, 1), b -> (1, 0, 0), c -> (0, 1, 0), d -> (0, 0, 2).
    # Ray parameters: e1 = (B, 0, 0), e2 = (0, C, 0), e3 = (0, 0, 2).
    # An element (u, v, w) of the invariant semigroup lies in the intersection of the
    # three Apery sets iff subtracting any ray leaves the semigroup.
    r = k + 1
    s = 2 * k + 1
    b_ray = n // gcd(n, r)
    c_ray = n // gcd(n, s)
    # Enumerate invariant semigroup points inside bounding box u < B + n - 1, v < C, w < 2.
    # Membership in S: (u, v, w) = (i + (n-1)*w, j, w) with i >= 0 iff u >= (n-1)*w.
    # G-invariance: r*(i - w) + s*j = r*(u - n*w) + s*v == r*u + s*v (mod n)!
    apery = set()
    for w in (0, 1):
        u_min = (n - 1) * w
        for u in range(u_min, u_min + b_ray):
            for v in range(c_ray):
                if (r * u + s * v) % n == 0:
                    apery.add((u, v, w))
    # Verify Apery characterization: no point minus a ray stays in the invariant semigroup.
    for u, v, w in apery:
        check(u - b_ray < (n - 1) * w, "apery_ray1")
        check(v - c_ray < 0, "apery_ray2")
        check(w - 2 < 0, "apery_ray3")
    # Compute maximal elements under the semigroup order x <=_Lambda y iff y - x in Lambda.
    # Note y - x = (du, dv, dw) is in Lambda iff dw >= 0, dv >= 0, du >= (n-1)*dw,
    # and r*du + s*dv == 0 (mod n) (automatic since both x, y are invariant).
    maximals = []
    pts = sorted(apery)
    for x in pts:
        is_max = True
        for y in pts:
            if y != x:
                du = y[0] - x[0]
                dv = y[1] - x[1]
                dw = y[2] - x[2]
                if dw >= 0 and dv >= 0 and du >= (n - 1) * dw:
                    is_max = False
                    break
        if is_max:
            maximals.append(x)
    # Build degree generating polynomial of Apery intersection: deg(u, v, w) = u + 2*v + n*w.
    max_deg = max(u + 2 * v + n * w for u, v, w in apery)
    num_poly = [0] * (max_deg + 1)
    for u, v, w in apery:
        num_poly[u + 2 * v + n * w] += 1
    return apery, maximals, num_poly, b_ray, c_ray


def verify_semigroup_apery():
    tested = 0
    for n in range(2, 37):
        for k in range(n):
            apery, maximals, num_poly, b_ray, c_ray = semigroup_apery_intersection(n, k)
            ok, shift, _ = criterion(n, k)
            check(ok == (len(maximals) == 1), "apery_unique_max")
            check(ok == (num_poly == num_poly[::-1]), "apery_palindrome")
            if ok:
                top_deg = len(num_poly) - 1
                check(b_ray + 2 * c_ray + 2 * n - top_deg == shift, "apery_reciprocity_exp")
            tested += 1
    return tested


def cyclotomic_poly(n):
    num = [Fraction(0)] * (n + 1)
    num[0] = Fraction(-1)
    num[n] = Fraction(1)
    for d in range(1, n):
        if n % d == 0:
            phi_d = cyclotomic_poly(d)
            deg_d = len(phi_d) - 1
            quot = [Fraction(0)] * (len(num) - deg_d)
            rem = list(num)
            for idx in range(len(rem) - 1, deg_d - 1, -1):
                c = rem[idx]
                if c:
                    quot[idx - deg_d] = c
                    for j, dc in enumerate(phi_d):
                        rem[idx - deg_d + j] -= c * dc
            check(all(x == 0 for x in rem), "cyclo_exact")
            num = quot
    return num


def cyclo_pow(exp, n, phi_n):
    deg = len(phi_n) - 1
    e = exp % n
    vec = [Fraction(0)] * (e + 1)
    vec[e] = Fraction(1)
    for idx in range(len(vec) - 1, deg - 1, -1):
        c = vec[idx]
        if c:
            shift = idx - deg
            for j, mc in enumerate(phi_n):
                vec[shift + j] -= c * mc
    res = vec[:deg]
    while len(res) < deg:
        res.append(Fraction(0))
    return res


def cyclo_mul(a, b, phi_n):
    deg = len(phi_n) - 1
    prod = [Fraction(0)] * (2 * deg - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    prod[i + j] += x * y
    for idx in range(len(prod) - 1, deg - 1, -1):
        c = prod[idx]
        if c:
            shift = idx - deg
            for j, mc in enumerate(phi_n):
                prod[shift + j] -= c * mc
    return prod[:deg]


def verify_cyclotomic_molien():
    # Direct Molien average in Q[w]/(Phi_n(w)) of [1, Lemma 6.11] rational trace series:
    # (1 - X^2) / ((1 - w^{vr} t)(1 - w^{vs} t^2)(1 - X)(1 - t^{2n})), X = w^{-vr} t^{2n-1}.
    checked = 0
    for n in range(2, 13):
        phi_n = cyclotomic_poly(n)
        deg_phi = len(phi_n) - 1
        pows = [cyclo_pow(e, n, phi_n) for e in range(n)]
        for k in range(n):
            _, _, num_poly, b_ray, c_ray = semigroup_apery_intersection(n, k)
            r = k + 1
            s = 2 * k + 1
            limit = len(num_poly) + 2 * n
            avg = [[Fraction(0)] * deg_phi for _ in range(limit + 1)]
            for v in range(n):
                # Start with 1 + w^{-vr} t^{2n-1}, equivalently (1 - X^2)/(1 - X).
                ser = [[Fraction(0)] * deg_phi for _ in range(limit + 1)]
                ser[0][0] = Fraction(1)
                if 2 * n - 1 <= limit:
                    w_a = pows[(-v * r) % n]
                    for j in range(deg_phi):
                        ser[2 * n - 1][j] += w_a[j]
                # Divide by (1 - w^{vr} t), (1 - w^{vs} t^2), (1 - t^{2n}).
                for step_d, w_exp in ((1, (v * r) % n), (2, (v * s) % n), (2 * n, 0)):
                    w_fac = pows[w_exp]
                    for t in range(step_d, limit + 1):
                        add = cyclo_mul(ser[t - step_d], w_fac, phi_n)
                        for j in range(deg_phi):
                            ser[t][j] += add[j]
                for t in range(limit + 1):
                    for j in range(deg_phi):
                        avg[t][j] += ser[t][j]
            # Divide by n: irrational coordinates must vanish identically.
            h_r = []
            for t in range(limit + 1):
                for j in range(1, deg_phi):
                    check(avg[t][j] == 0, "molien_rational_only")
                val = avg[t][0] * Fraction(1, n)
                check(val.denominator == 1, "molien_integer_coeff")
                h_r.append(val.numerator)
            # Multiply H_R(t) by (1 - t^B)(1 - t^{2C})(1 - t^{2n}) to recover num_poly.
            prod = list(h_r)
            for p_deg in (b_ray, 2 * c_ray, 2 * n):
                for t in range(limit, p_deg - 1, -1):
                    prod[t] -= prod[t - p_deg]
            expected = num_poly + [0] * (limit + 1 - len(num_poly))
            check(prod == expected, "molien_matches_apery")
            checked += 1
    return checked


def divisor_inversion_solutions(n):
    # Independent enumerator from coprime divisors (D, E) of n:
    # r = D*u with (h + 2*D)*u == 1 (mod n/D), retaining exact gcd(n, 2*D*u - 1) == E.
    sols = set()
    divs = [d for d in range(1, n + 1) if n % d == 0]
    for d_gcd in divs:
        b_ray = n // d_gcd
        for e_gcd in divs:
            if b_ray % e_gcd != 0 or gcd(d_gcd, e_gcd) != 1:
                continue
            if d_gcd == n:
                sols.add(n - 1)
                continue
            h = 2 if e_gcd == 1 else e_gcd
            coeff = (h + 2 * d_gcd) % b_ray
            if gcd(coeff, b_ray) != 1:
                continue
            u = pow(coeff, -1, b_ray)
            r = d_gcd * u
            k = (r - 1) % n
            if gcd(n, k + 1) == d_gcd and gcd(n, 2 * k + 1) == e_gcd:
                sols.add(k)
    return tuple(sorted(sols))


def verify_divisors_and_table():
    # Published Table 1 uncircled subsets (2 <= n <= 16): exact 12 uncircled entries.
    expected_uncircled = {
        9: (1, 5),
        10: (1,),
        12: (1, 3, 4, 7),
        14: (11,),
        15: (2, 4, 5, 12),
    }
    uncircled_count = 0
    for n in range(2, 61):
        via_div = divisor_inversion_solutions(n)
        via_scan = tuple(k for k in range(n) if criterion(n, k)[0])
        check(via_div == via_scan, "divisor_inversion_match")
        if n <= 16:
            # Theorem 6.24 sufficient clauses: k=n-1; n|(4k+3); or n>=3 and n|(4k+2).
            circled = set()
            for k in range(n):
                if k == n - 1 or (4 * k + 3) % n == 0 or (n >= 3 and (4 * k + 2) % n == 0):
                    circled.add(k)
            check(circled.issubset(set(via_scan)), "thm624_sufficient")
            uncircled = tuple(sorted(set(via_scan) - circled))
            check(uncircled == expected_uncircled.get(n, ()), "table1_uncircled_exact")
            uncircled_count += len(uncircled)
    check(uncircled_count == 12, "total_12_uncircled")
    return 59


def verify_prime_powers_and_boundaries():
    # Constructive modular-inverse verification of 2m+1 formula for odd prime powers p^m.
    pp_checks = 0
    for p in (3, 5, 7, 11, 13):
        for m in range(1, 5):
            n = p ** m
            branch_e1 = set()
            branch_e1.add(n - 1)  # t = m (D = n)
            for t in range(m):
                d_val = p ** t
                mod = p ** (m - t)
                v = pow((2 * (1 + d_val)) % mod, -1, mod)
                r = d_val * v
                k = (r - 1) % n
                check(gcd(n, 2 * k + 1) == 1, "pp_e1_coprime")
                branch_e1.add(k)
            branch_eg1 = set()
            inv2 = pow(2, -1, n)
            branch_eg1.add(((0 - 1) * inv2) % n)  # t = m (s == 0 mod n)
            for t in range(1, m):
                e_val = p ** t
                mod = p ** (m - t)
                w = (-pow((e_val + 2) % mod, -1, mod)) % mod
                s = e_val * w
                k = ((s - 1) * inv2) % n
                check(gcd(n, k + 1) == 1 and gcd(n, 2 * k + 1) == e_val, "pp_eg1_exact")
                branch_eg1.add(k)
            check(len(branch_e1) == m + 1 and len(branch_eg1) == m, "pp_branch_sizes")
            check(branch_e1.isdisjoint(branch_eg1), "pp_disjoint")
            combined = tuple(sorted(branch_e1 | branch_eg1))
            check(combined == divisor_inversion_solutions(n), "pp_complete")
            pp_checks += 1
    # Degenerate boundaries and root-order branch separation:
    # 1. n=2, k=0 has 3 incomparable nonzero maximals in Apery intersection -> non-Gorenstein.
    _, max_2_0, _, _, _ = semigroup_apery_intersection(2, 0)
    check(len(max_2_0) == 3, "n2_k0_three_maximals")
    # 2. n=2, k=1 is B=1 degenerate box (2 points, exponent 6).
    ap_2_1, max_2_1, _, _, _ = semigroup_apery_intersection(2, 1)
    check(len(ap_2_1) == 2 and len(max_2_1) == 1 and criterion(2, 1)[1] == 6, "n2_k1_degenerate")
    # 3. C=1 degenerate box: n=5, k=2 (s=5, E=5, D=1, exponent 7).
    ap_5_2, max_5_2, _, _, _ = semigroup_apery_intersection(5, 2)
    check(len(ap_5_2) == 2 and len(max_5_2) == 1 and criterion(5, 2)[1] == 7, "c1_degenerate")
    # 4. Root-order branch separation: n=3, k=0 has E=1, D=1, r=1, s=1:
    #    order-n branch (Cor. 6.7): Er + Ds = 2 != 0 (mod 3); order-2n branch: 2r + Ds = 3 == 0 (mod 3).
    ok_2n, _, (d3, e3, _) = criterion(3, 0)
    check(ok_2n and ((e3 * 1 + d3 * 1) % 3 != 0), "root_order_branch_separation")
    # 5. Homological determinant non-equivalence:
    #    n=2, k=0 has 4k+2 == 0 (mod 2) yet NOT Gorenstein;
    #    n=12, k=1 has 4k+2=6 and 4k+3=7 both != 0 (mod 12) yet IS Gorenstein!
    check(((4 * 0 + 2) % 2 == 0) and not criterion(2, 0)[0], "hdet_not_sufficient")
    check(((4 * 1 + 2) % 12 != 0) and ((4 * 1 + 3) % 12 != 0) and criterion(12, 1)[0], "hdet_not_necessary")
    return pp_checks


def self_audit_source(path):
    raw = path.read_bytes()
    check(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "ascii_lf")
    check(not raw.startswith(b"#!"), "no_shebang")
    check(max(len(line) for line in raw.splitlines()) <= 115, "line_width")
    tree = ast.parse(raw)
    for node in ast.walk(tree):
        check(not isinstance(node, (ast.Assert, ast.Div)), "no_assert_or_div")
        if isinstance(node, ast.Constant):
            check(not isinstance(node.value, float), "no_float")


def run_all_checks():
    c_ap = verify_semigroup_apery()
    c_mo = verify_cyclotomic_molien()
    c_dv = verify_divisors_and_table()
    c_pp = verify_prime_powers_and_boundaries()
    return c_ap, c_mo, c_dv, c_pp


def mutation_specs():
    return [
        ("h_val = 2 if e_gcd == 1 else e_gcd", "h_val = 2", "h_val = 1"),
        ("return ((h_val * r + d_gcd * s) % n == 0)", "h_val * r + d_gcd * s", "h_val * r - d_gcd * s"),
        ("return ((h_val * r + d_gcd * s) % n == 0)", "h_val + 2 * d_gcd", "h_val + d_gcd"),
        ("u_min = (n - 1) * w", "(n - 1)", "(n + 1)"),
        ("if (r * u + s * v) % n == 0:", "r * u + s * v", "r * u - s * v"),
        ("if dw >= 0 and dv >= 0 and du >= (n - 1) * dw:", "(n - 1) * dw", "n * dw"),
        ("num_poly[u + 2 * v + n * w] += 1", "2 * v", "v"),
        ("num_poly[u + 2 * v + n * w] += 1", "n * w", "(n - 1) * w"),
        ("check(b_ray + 2 * c_ray + 2 * n - top_deg == shift", "2 * c_ray", "c_ray"),
        ("vec[shift + j] -= c * mc", "-= c * mc", "+= c * mc"),
        ("prod[shift + j] -= c * mc", "-= c * mc", "+= c * mc"),
        ("w_a = pows[(-v * r) % n]", "-v * r", "v * r"),
        ("for step_d, w_exp in ((1, (v * r) % n)", "(2, (v * s) % n)", "(2, (-v * s) % n)"),
        ("prod[t] -= prod[t - p_deg]", "-= prod[t - p_deg]", "+= prod[t - p_deg]"),
        ("coeff = (h + 2 * d_gcd) % b_ray", "2 * d_gcd", "d_gcd"),
        ("if gcd(n, k + 1) == d_gcd and gcd(n, 2 * k + 1) == e_gcd:", "2 * k + 1", "2 * k - 1"),
        ("if k == n - 1 or (4 * k + 3) % n == 0", "4 * k + 3", "4 * k + 1"),
        ("v = pow((2 * (1 + d_val)) % mod, -1, mod)", "2 * (1 + d_val)", "4 * (1 + d_val)"),
        ("w = (-pow((e_val + 2) % mod, -1, mod)) % mod", "-pow(", "pow("),
        ("check(len(max_2_0) == 3", "== 3", "== 1"),
        ("check(ok_2n and ((e3 * 1 + d3 * 1) % 3 != 0)", "!= 0", "== 0"),
        ("check(uncircled_count == 12", "== 12", "== 11"),
    ]


def mode_flags():
    flags = []
    if sys.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    flags.extend(["-O"] * sys.flags.optimize)
    return flags


def mode_signature():
    return "%d:%d:%d" % (sys.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)


def run_mutations(path):
    lines = path.read_text(encoding="ascii").splitlines(keepends=True)
    specs = mutation_specs()
    with tempfile.TemporaryDirectory(prefix="indep_taft_mut_") as tmp:
        for idx, (prefix, old, new) in enumerate(specs):
            hits = [i for i, ln in enumerate(lines) if ln.lstrip().startswith(prefix)]
            check(len(hits) == 1 and lines[hits[0]].count(old) == 1, "mut_locate_%d" % idx)
            mutated = list(lines)
            mutated[hits[0]] = mutated[hits[0]].replace(old, new, 1)
            child = Path(tmp).joinpath("mut_%02d.py" % idx)
            child.write_bytes("".join(mutated).encode("ascii"))
            env = dict(os.environ, INDEP_TAFT_SIG=mode_signature(), PYTHONIOENCODING="utf-8")
            proc = subprocess.run(
                [sys.executable] + mode_flags() + [str(child), "--child"],
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                check=False,
            )
            check(proc.returncode == 11 and proc.stdout.startswith(b"FAIL:") and not proc.stderr,
                  "mut_kill_%d" % idx)
    return len(specs)


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--child", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    if args.child:
        if os.environ.get("INDEP_TAFT_SIG") != mode_signature():
            return 13
        try:
            run_all_checks()
        except RuntimeError as exc:
            print(exc)
            return 11
        return 0
    here = Path(__file__)
    self_audit_source(here)
    c_ap, c_mo, c_dv, c_pp = run_all_checks()
    print("Simplicial Apery-set checks (2<=n<=36):", c_ap)
    print("Cyclotomic-field Molien averages (2<=n<=12):", c_mo)
    print("Divisor-inversion orders checked (2<=n<=60):", c_dv)
    print("Constructive odd prime-power families checked:", c_pp)
    if args.mutate:
        print("Independent physical mutations killed:", run_mutations(here))
    return 0


if __name__ == "__main__":
    sys.exit(main())
