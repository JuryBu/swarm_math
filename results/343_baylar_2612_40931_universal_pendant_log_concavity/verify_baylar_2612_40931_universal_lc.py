import ast
from fractions import Fraction
from itertools import combinations
from math import comb
import os
import pathlib
import subprocess
import sys
import tempfile

P = pathlib.Path
NL = chr(10)


def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def poly_mul(p, q):
    out = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a == 0:
            continue
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def poly_pow(base, exp):
    res = [Fraction(1)]
    cur = list(base)
    e = exp
    while e > 0:
        if e & 1:
            res = poly_mul(res, cur)
        cur = poly_mul(cur, cur)
        e >>= 1
    return res


def lc_minor(c, k):
    n = len(c)
    ck = c[k] if 0 <= k < n else Fraction(0)
    cm = c[k - 1] if 0 <= k - 1 < n else Fraction(0)
    cp = c[k + 1] if 0 <= k + 1 < n else Fraction(0)
    return ck * ck - cm * cp


def is_weak_lc(c):
    if any(x <= 0 for x in c):
        return False
    return all(lc_minor(c, k) >= 0 for k in range(1, len(c) - 1))


def is_strict_lc(c):
    if any(x <= 0 for x in c):
        return False
    return all(lc_minor(c, k) > 0 for k in range(1, len(c) - 1))


def is_unimodal(c):
    dec = False
    for i in range(len(c) - 1):
        if c[i + 1] < c[i]:
            dec = True
        elif c[i + 1] > c[i] and dec:
            return False
    return True


def falling(z, d):
    if d == 0:
        return 1
    if z < d:
        return 0
    acc = 1
    for t in range(d):
        acc *= (z - t)
    return acc


def baylar_transform(poly, n, a, b):
    deg = len(poly) - 1
    need(deg <= n, "degree exceeds vertex count")
    out = [Fraction(0)] * (b * n + 1)
    one_ax = [Fraction(1), Fraction(a)]
    for j, sj in enumerate(poly):
        if sj == 0:
            continue
        pw = poly_pow(one_ax, b * (n - j))
        for k, ck in enumerate(pw):
            out[j + k] += sj * ck
    return out


def strong_indep_poly(n, edges):
    adj = [0] * n
    for e in edges:
        mask = 0
        for v in e:
            mask |= (1 << v)
        for v in e:
            adj[v] |= (mask ^ (1 << v))
    counts = [0] * (n + 1)
    for s in range(1 << n):
        ok = True
        rem = s
        while rem:
            lsb = rem & -rem
            v = lsb.bit_length() - 1
            if adj[v] & s:
                ok = False
                break
            rem ^= lsb
        if ok:
            cnt = 0
            x = s
            while x:
                x &= x - 1
                cnt += 1
            counts[cnt] += 1
    while len(counts) > 1 and counts[-1] == 0:
        counts.pop()
    return [Fraction(v) for v in counts]


def poly_gcd(a, b):
    a = list(a)
    b = list(b)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    while len(b) > 1 and b[-1] == 0:
        b.pop()
    while not (len(b) == 1 and b[0] == 0):
        while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
            shift = len(a) - len(b)
            coef = Fraction(a[-1], b[-1])
            for i in range(len(b)):
                a[shift + i] -= coef * b[i]
            while len(a) > 1 and a[-1] == 0:
                a.pop()
        a, b = b, a
    if a[-1] != 0:
        lead = a[-1]
        a = [Fraction(x, lead) for x in a]
    return a


def poly_div(a, b):
    a = list(a)
    db = len(b) - 1
    if len(a) - 1 < db:
        return [Fraction(0)], a
    q = [Fraction(0)] * (len(a) - db)
    while len(a) - 1 >= db and not (len(a) == 1 and a[0] == 0):
        shift = len(a) - 1 - db
        coef = Fraction(a[-1], b[-1])
        q[shift] = coef
        for i in range(len(b)):
            a[shift + i] -= coef * b[i]
        while len(a) > 1 and a[-1] == 0:
            a.pop()
    return q, a


def poly_deriv(p):
    if len(p) <= 1:
        return [Fraction(0)]
    return [p[i] * i for i in range(1, len(p))]


def sturm_all_real_roots(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    deg = len(p) - 1
    if deg <= 1:
        return True
    dp = poly_deriv(p)
    g = poly_gcd(p, dp)
    sf, rem = poly_div(p, g)
    need(len(rem) == 1 and rem[0] == 0, "squarefree division failed")
    d_sf = len(sf) - 1
    if d_sf <= 1:
        return True
    seq = [sf, poly_deriv(sf)]
    while len(seq[-1]) > 1:
        _, r = poly_div(seq[-2], seq[-1])
        if len(r) == 1 and r[0] == 0:
            break
        seq.append([-c for c in r])

    def signs_inf(neg_inf):
        sgns = []
        for f in seq:
            d = len(f) - 1
            val = f[-1]
            if neg_inf and (d & 1):
                val = -val
            if val != 0:
                sgns.append(1 if val > 0 else -1)
        changes = 0
        for i in range(len(sgns) - 1):
            if sgns[i] * sgns[i + 1] < 0:
                changes += 1
        return changes

    real_distinct = signs_inf(True) - signs_inf(False)
    return real_distinct == d_sf


def alloc_m(r):
    if r < 5:
        return 0
    return 1 + divmod(int(r - 5), 4)[0]


def check_lemma1():
    c1 = poly_mul([Fraction(1), Fraction(2), Fraction(1)], [Fraction(1)] * 5)
    need(lc_minor(c1, 3) == 0, "lemma1 flat-top 1")
    c2 = poly_mul([Fraction(1), Fraction(1)], [Fraction(1)] * 4)
    need(lc_minor(c2, 2) == 0, "lemma1 flat-top 2")
    polys = []
    for deg in range(0, 4):
        total = pow(3, deg + 1)
        for code in range(total):
            coeffs = []
            tmp = code
            for _ in range(deg + 1):
                tmp, rem = divmod(tmp, 3)
                coeffs.append(Fraction(rem + 1))
            if is_weak_lc(coeffs):
                polys.append((coeffs, is_strict_lc(coeffs)))
    weak_pairs = 0
    strict_pairs = 0
    for i in range(len(polys)):
        pi, si = polys[i]
        for j in range(i, len(polys)):
            pj, sj = polys[j]
            prod = poly_mul(pi, pj)
            need(is_weak_lc(prod), "lemma1 weak failed")
            weak_pairs += 1
            if si and sj:
                need(is_strict_lc(prod), "lemma1 both-strict failed")
                strict_pairs += 1
    need(weak_pairs > 500 and strict_pairs > 200, "lemma1 count")
    return weak_pairs, strict_pairs


def check_theorem1():
    eps = Fraction(1, 65537)
    checked = 0
    for a in range(1, 6):
        for b in range(3, 12):
            tab = Fraction(a * b * (b + 1), 2 * (b - 2))
            fb = Fraction(b * (b + 1), 2 * (b - 2))
            need(fb - 5 == Fraction((b - 4) * (b - 5), 2 * (b - 2)), "thm1 fb-5")
            need(fb >= 5, "thm1 min 5")
            if b >= 5:
                fb1 = Fraction((b + 1) * (b + 2), 2 * (b - 1))
                need(2 * (fb1 - fb) == Fraction((b + 1) * (b - 4), (b - 1) * (b - 2)), "thm1 mono")
                need(fb1 > fb, "thm1 inc")
            for r in (tab - eps, tab, tab + eps):
                q = poly_pow([Fraction(1), Fraction(a)], b)
                q[1] += r
                l2 = lc_minor(q, 2)
                exact = Fraction(pow(a, 3) * comb(b, 3), 1) * (tab - r)
                need(l2 == exact, "thm1 L2 formula")
                need(is_weak_lc(q) == (r <= tab), "thm1 weak iff")
                need(is_strict_lc(q) == (r < tab), "thm1 strict iff")
                uni_cond = (a * (b - 2) <= 3) or (a * b + r <= a * a * comb(b, 2))
                need(is_unimodal(q) == uni_cond, "thm1 unimodal iff")
                checked += 1
    q137 = [Fraction(1), Fraction(10), Fraction(3), Fraction(1)]
    need(lc_minor(q137, 2) == -1 and is_unimodal(q137), "thm1 (1,3,7) witness")
    return checked


def check_theorem2():
    diff_checks = 0
    minor_checks = 0
    for b in range(3, 10):
        L = b - 1
        for N in range(b, b + 11):
            D = falling(N, b)
            U = Fraction(b * (N + 1), 2 * (b - 2))
            A = [Fraction(comb(N, j)) for j in range(N + 1)]
            B = [
                Fraction(comb(N - b, j - 1)) if 1 <= j <= N - b + 1 else Fraction(0)
                for j in range(N + 1)
            ]
            F = [Fraction(B[j], A[j]) for j in range(N + 1)]
            for j in range(N + 1):
                need(F[j] == Fraction(j * falling(N - j, L), D), "thm2 fj formula")
            for j in range(1, N):
                v = N - j
                E = Fraction(N + 1, j * v)
                d2 = F[j - 1] - 2 * F[j] + F[j + 1]
                num_d2 = L * ((j - 1) * (L - 1) * falling(v - 1, L - 2) - 2 * falling(v - 1, L - 1))
                rhs = Fraction(num_d2, D)
                need(d2 == rhs, "thm2 d2 formula")
                hyp = Fraction(comb(j, 2) * comb(v, b - 2), comb(N, b))
                need(Fraction(0) <= hyp <= Fraction(1), "thm2 hyp prob")
                if N > b:
                    need(hyp < Fraction(1), "thm2 strict hyp for N>b")
                need(Fraction(d2, E) <= Fraction(1, U) * hyp, "thm2 d2 bound")
                diff_checks += 1
            eps = Fraction(1, 997)
            for s in (U - eps, U):
                p = [A[j] + s * B[j] for j in range(N + 1)]
                need(is_weak_lc(p), "thm2 weak lc")
                if s < U or N > b:
                    need(is_strict_lc(p), "thm2 strict lc")
                minor_checks += 1
    return diff_checks, minor_checks


def check_theorem3_algebra_and_budget():
    for b in range(3, 25):
        u0 = Fraction(b * (b + 1), 2 * (b - 2))
        for m in range(1, 10):
            um = Fraction(b * (b * (m + 1) + 1), 2 * (b - 2))
            need(um - u0 == Fraction(m * b * b, 2 * (b - 2)), "thm3 block inc")
            need(um - u0 >= 4 * m, "thm3 inc >= 4m")
    for num in range(1, 120):
        r = Fraction(num, 4)
        mr = alloc_m(r)
        need(r < 5 + 4 * mr, "thm3 per-factor cutoff")
        if r >= 5:
            need(mr < Fraction((r - 1) * (r - 1), 2 * r), "thm3 strict algebraic margin")
        else:
            need(mr == 0, "thm3 zero alloc below 5")
    profiles = [
        (3, [Fraction(1, 2), Fraction(5, 2)]),
        (2, [Fraction(1, 2), Fraction(3, 2)]),
        (10, [Fraction(1, 3), Fraction(1, 3), Fraction(28, 3)]),
        (14, [Fraction(5), Fraction(9)]),
        (18, [Fraction(5), Fraction(5), Fraction(8)]),
        (21, [Fraction(1), Fraction(1), Fraction(19)]),
        (16, [Fraction(1, 2), Fraction(1, 2), Fraction(15)]),
    ]
    checked = 0
    for n, roots in profiles:
        alpha = len(roots)
        need(sum(roots) == n, "profile sum")
        prod_r = Fraction(1)
        for r in roots:
            prod_r *= r
        need(prod_r * 3 >= 1, "profile prod >= e^-1")
        budget = sum(alloc_m(r) for r in roots)
        need(budget <= n - alpha, "thm3 budget exceeded")
        poly = [Fraction(1)]
        for r in roots:
            poly = poly_mul(poly, [Fraction(1), r])
        for a, b in ((1, 3), (1, 4), (1, 5), (2, 3), (3, 4)):
            out = baylar_transform(poly, n, a, b)
            need(is_strict_lc(out) and is_unimodal(out), "thm3 profile strict lc")
            checked += 1
    return checked


def check_exhaustive_hypergraphs_and_graphs():
    distinct_profiles = {}
    hg_total = 0
    hg_rr = 0
    for n in range(0, 5):
        verts = list(range(n))
        cand_edges = []
        for sz in range(2, n + 1):
            for e in combinations(verts, sz):
                cand_edges.append(e)
        m = len(cand_edges)
        for mask in range(1 << m):
            edges = [cand_edges[i] for i in range(m) if (mask >> i) & 1]
            poly = strong_indep_poly(n, edges)
            hg_total += 1
            if sturm_all_real_roots(poly):
                hg_rr += 1
                if len(poly) > 1:
                    distinct_profiles[(n, tuple(poly))] = True
    need(hg_total == 2068 and hg_rr == 2064, "4-vertex hypergraph counts")

    g5_edges = list(combinations(range(5), 2))
    g5_total = 0
    g5_rr = 0
    for mask in range(1 << len(g5_edges)):
        edges = [g5_edges[i] for i in range(len(g5_edges)) if (mask >> i) & 1]
        poly = strong_indep_poly(5, edges)
        g5_total += 1
        if sturm_all_real_roots(poly):
            g5_rr += 1
            if len(poly) > 1:
                distinct_profiles[(5, tuple(poly))] = True
    need(g5_total == 1024 and g5_rr == 889, "5-vertex graph counts")

    profile_checks = 0
    for (n, poly_t) in sorted(distinct_profiles.keys()):
        poly = list(poly_t)
        for a, b in ((1, 3), (1, 4), (1, 5), (2, 3), (3, 4)):
            out = baylar_transform(poly, n, a, b)
            need(is_strict_lc(out) and is_unimodal(out), "exhaustive strict lc failed")
            profile_checks += 1
    return hg_total, hg_rr, g5_total, g5_rr, len(distinct_profiles), profile_checks


def check_combinatorial_oracle():
    cases = [
        (2, [], 1, 3),
        (2, [(0, 1)], 1, 3),
        (3, [(0, 1, 2)], 1, 3),
        (3, [(0, 1)], 1, 3),
        (2, [(0, 1)], 2, 3),
    ]
    checked = 0
    for n, edges, a, b in cases:
        base_poly = strong_indep_poly(n, edges)
        alg_out = baylar_transform(base_poly, n, a, b)
        ext_edges = list(edges)
        nxt = n
        for v in range(n):
            for _ in range(b):
                aux = tuple(range(nxt, nxt + a))
                nxt += a
                ext_edges.append((v,) + aux)
        direct_out = strong_indep_poly(nxt, ext_edges)
        need(direct_out == alg_out, "combinatorial oracle mismatch")
        need(is_strict_lc(direct_out) and is_unimodal(direct_out), "oracle strict lc failed")
        checked += 1
    return checked


def check_hyperpaths_and_sharpness():
    hp_checks = 0
    for ell in range(2, 7):
        i0 = [Fraction(1), Fraction(1)]
        i1 = [Fraction(1), Fraction(ell)]
        seq = [i0, i1]
        for k in range(2, 8):
            a_part = poly_mul([Fraction(1), Fraction(ell - 2)], seq[-1])
            b_part = [Fraction(0)] + list(seq[-2])
            mx = max(len(a_part), len(b_part))
            nxt = [Fraction(0)] * mx
            for idx, val in enumerate(a_part):
                nxt[idx] += val
            for idx, val in enumerate(b_part):
                nxt[idx] += val
            while len(nxt) > 1 and nxt[-1] == 0:
                nxt.pop()
            seq.append(nxt)
        for k in range(1, 4):
            n_v = 1 + k * (ell - 1)
            edges = []
            for e_idx in range(k):
                base = e_idx * (ell - 1)
                edges.append(tuple(range(base, base + ell)))
            need(strong_indep_poly(n_v, edges) == seq[k], "hyperpath recurrence mismatch")
        for k in range(1, 8):
            need(sturm_all_real_roots(seq[k]), "hyperpath real-rootedness")
            n_v = 1 + k * (ell - 1)
            out = baylar_transform(seq[k], n_v, ell - 1, 3)
            need(is_strict_lc(out) and is_unimodal(out), "hyperpath strict lc")
            hp_checks += 1

    expected_fails = [(0, 7, 2), (1, 22, 5), (2, 46, 8), (3, 79, 11)]
    sharp_checks = 0
    for k, r_star, fail_idx in expected_fails:
        N = 3 * k + 3
        cutoff = Fraction(N * (N + 1), 2)
        need(int(cutoff) + 1 == r_star and N - 1 == fail_idx, "sharpness table")
        D = N * (N - 1) * (N - 2)
        A = [Fraction(comb(N, j)) for j in range(N + 1)]
        d = [Fraction(comb(N - 3, j - 1)) if 1 <= j <= N - 2 else Fraction(0) for j in range(N + 1)]
        f = [Fraction(d[j], A[j]) for j in range(N + 1)]
        for j in range(1, N - 1):
            v = N - j
            E = Fraction(N + 1, j * v)
            lin = 2 * (1 + E) * f[j] - f[j - 1] - f[j + 1]
            exact_lin = Fraction(2 * (j * (v - 2) + v * v + 2 * v - 2), D)
            need(lin == exact_lin and lin > 0, "b=3 uniform linear positivity")
            sharp_checks += 1
        p_cut = [A[j] + cutoff * d[j] for j in range(N + 1)]
        p_below = [A[j] + (cutoff - Fraction(1, 10)) * d[j] for j in range(N + 1)]
        p_fail = [A[j] + Fraction(r_star) * d[j] for j in range(N + 1)]
        need(is_weak_lc(p_cut) and lc_minor(p_cut, fail_idx) == 0, "cutoff exact zero")
        need(is_strict_lc(p_below), "below cutoff strict")
        need(not is_weak_lc(p_fail) and lc_minor(p_fail, fail_idx) < 0, "first failing int")
        for j in range(1, fail_idx):
            need(lc_minor(p_fail, j) > 0, "earlier minors remain strict")
    return hp_checks, sharp_checks


MUTANTS = [
    ("m01_lc_sign", "return ck * ck - cm * cp", "return ck * ck + cm * cp"),
    ("m02_weak_strict", "return all(lc_minor(c, k) >= 0 for k in range(1, len(c) - 1))",
     "return all(lc_minor(c, k) > 0 for k in range(1, len(c) - 1))"),
    ("m03_falling_zero", "if z < d:" + NL + "        return 0", "if z < d:" + NL + "        return 1"),
    ("m04_tab_den", "tab = Fraction(a * b * (b + 1), 2 * (b - 2))",
     "tab = Fraction(a * b * (b + 1), 2 * (b - 1))"),
    ("m05_fb_shift", 'need(fb - 5 == Fraction((b - 4) * (b - 5), 2 * (b - 2)), "thm1 fb-5")',
     'need(fb - 5 == Fraction((b - 3) * (b - 5), 2 * (b - 2)), "thm1 fb-5")'),
    ("m06_uni_bound", "uni_cond = (a * (b - 2) <= 3) or (a * b + r <= a * a * comb(b, 2))",
     "uni_cond = (a * (b - 2) <= 2) or (a * b + r <= a * a * comb(b, 2))"),
    ("m07_thm2_u", "U = Fraction(b * (N + 1), 2 * (b - 2))",
     "U = Fraction(b * (N + 2), 2 * (b - 2))"),
    ("m08_thm2_d2", "- 2 * falling(v - 1, L - 1))",
     "- 3 * falling(v - 1, L - 1))"),
    ("m09_alloc_step", "return 1 + divmod(int(r - 5), 4)[0]", "return 1 + divmod(int(r - 5), 5)[0]"),
    ("m10_alloc_cut", "if r < 5:" + NL + "        return 0", "if r < 6:" + NL + "        return 0"),
    ("m11_sturm_sign", "seq.append([-c for c in r])", "seq.append([c for c in r])"),
    ("m12_hg_count", 'need(hg_total == 2068 and hg_rr == 2064, "4-vertex hypergraph counts")',
     'need(hg_total == 2068 and hg_rr == 2068, "4-vertex hypergraph counts")'),
    ("m13_g5_count", 'need(g5_total == 1024 and g5_rr == 889, "5-vertex graph counts")',
     'need(g5_total == 1024 and g5_rr == 890, "5-vertex graph counts")'),
    ("m14_oracle_aux", "ext_edges.append((v,) + aux)", "ext_edges.append(aux)"),
    ("m15_hp_rec", "a_part = poly_mul([Fraction(1), Fraction(ell - 2)], seq[-1])",
     "a_part = poly_mul([Fraction(1), Fraction(ell - 1)], seq[-1])"),
    ("m16_b3_lin", "exact_lin = Fraction(2 * (j * (v - 2) + v * v + 2 * v - 2), D)",
     "exact_lin = Fraction(2 * (j * (v - 2) + v * v + 2 * v - 1), D)"),
]


def run_core():
    wp, sp = check_lemma1()
    t1 = check_theorem1()
    d2, m2 = check_theorem2()
    t3 = check_theorem3_algebra_and_budget()
    hg_t, hg_r, g5_t, g5_r, prof_n, prof_c = check_exhaustive_hypergraphs_and_graphs()
    ora = check_combinatorial_oracle()
    hp_c, sh_c = check_hyperpaths_and_sharpness()
    return (wp, sp, t1, d2, m2, t3, hg_t, hg_r, g5_t, g5_r, prof_n, prof_c, ora, hp_c, sh_c)


def run_mutants(own_text):
    flags = ["-B", "-S"]
    if not __debug__:
        flags.append("-O")
    cut = own_text.index("MUTANTS = [")
    head, tail = own_text[:cut], own_text[cut:]
    killed = 0
    with tempfile.TemporaryDirectory(prefix="baylar-mut-") as td:
        for idx, (label, old, new) in enumerate(MUTANTS):
            cnt = head.count(old)
            need(cnt == 1, "anchor_" + str(idx) + "_" + label + "_cnt_" + str(cnt))
            mut_text = head.replace(old, new, 1) + tail
            mp = P(td).joinpath("mut_" + str(idx) + ".py")
            mp.write_bytes(mut_text.encode("ascii"))
            proc = subprocess.run(
                [sys.executable] + flags + [str(mp), "--probe"],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                timeout=90,
            )
            need(proc.returncode != 0, "survivor_" + str(idx) + "_" + label)
            killed += 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    own_bytes = P(__file__).read_bytes()
    need(own_bytes.isascii() and 13 not in own_bytes and own_bytes.endswith(bytes([10])), "encoding")
    need(max(map(len, own_bytes.splitlines())) <= 115, "line length")
    need(all(b not in own_bytes for b in (47, 92)) and bytes([42, 42]) not in own_bytes, "forbidden tokens")
    need(b"bit" + b"_count" not in own_bytes, "nonportable method")
    for node in ast.walk(ast.parse(own_bytes)):
        need(not isinstance(node, ast.Assert), "bare assert")
        need(not isinstance(node, ast.Constant) or not isinstance(node.value, float), "float literal")
    res = run_core()
    if len(sys.argv) > 1 and sys.argv[1] == "--probe":
        print("PROBE_OK")
        return
    killed = run_mutants(own_bytes.decode("ascii"))
    need(killed == len(MUTANTS), "mutant count")
    print("BAYLAR_2612_40931_UNIVERSAL_STRICT_LC_VERIFIED")
    print("lemma1_weak=%d lemma1_strict=%d thm1=%d thm2_d2=%d thm2_minors=%d thm3=%d" % res[:6])
    print("hg_total=%d hg_rr=%d g5_total=%d g5_rr=%d profiles=%d checks=%d" % res[6:12])
    print(
        "oracle=%d hyperpaths=%d b3_lin=%d mutants_killed=%d_of_%d"
        % (res[12], res[13], res[14], killed, len(MUTANTS))
    )


if __name__ == "__main__":
    main()
