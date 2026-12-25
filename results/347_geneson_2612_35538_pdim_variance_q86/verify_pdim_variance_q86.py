"""Exact rational verifier for Geneson-Lu-Worley Question 8.6 (arXiv:2612.35538v1).
Python 3.9+ stdlib only. Zero floats, zero bare assert, pure ASCII, LF.
Verifies analytic tail anchors, all 9 finite-bridge primes in [149, 241],
order-291 coarse and strengthened lower-bound gaps, G_{q,r}^+ amplification
structures and absorbing-chain moments, exact enumeration of all 995 unlabeled
connected graphs on n=2..7, 10 built-in negative controls, and 10 physical mutants.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, isqrt
import os
import subprocess
import sys
import tempfile


class Mismatch(Exception):
    pass


def ck(ok, label):
    if not ok:
        raise Mismatch(label)


def idiv(a, b):
    return divmod(a, b)[0]


def qdiv(a, b):
    a = Q(a)
    b = Q(b)
    return Q(a.numerator * b.denominator, a.denominator * b.numerator)


fault = ""


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def pop(a):
    return bin(a).count("1")


def indices(a):
    while a:
        k = a & -a
        yield k.bit_length() - 1
        a -= k


def dec(v, places=6):
    scale = pow(10, places)
    s = v * scale
    u = idiv(s.numerator, s.denominator)
    au = abs(u)
    qpart, rpart = divmod(au, scale)
    return ("-" if u < 0 else "") + str(qpart) + "." + str(rpart).zfill(places)


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def link(g, u, v):
    g[u] |= 1 << v
    g[v] |= 1 << u


def paley(p, keep):
    res = {i * i % p for i in range(1, p)}
    g = [0] * keep
    for x, y in combinations(range(keep), 2):
        if (x - y) % p in res:
            link(g, x, y)
    return tuple(g)


def blow(g, colors, z):
    q = len(g)
    r = max(colors) + 1
    h = [0] * (2 * q + r + int(z))
    for x, row in enumerate(g):
        link(h, 2 * x, 2 * q + colors[x])
        if fault == "marker-to-b":
            link(h, 2 * x + 1, 2 * q + colors[x])
        for y in indices(row >> (x + 1)):
            j = y + x + 1
            for a, b in product((0, 1), repeat=2):
                link(h, 2 * x + a, 2 * j + b)
    if z:
        for u in range(len(h) - 1):
            link(h, u, len(h) - 1)
    return tuple(h)


def shells(g):
    n = len(g)
    answer = []
    for s in range(n):
        seen = front = 1 << s
        ls = []
        while front:
            ls.append(front)
            nxt = 0
            for i in indices(front):
                nxt |= g[i]
            front = nxt & ~seen
            seen |= front
        ck(pop(seen) == n, "connected")
        answer.append(tuple(ls))
    return answer


def difference(shell, x, y, n):
    eq = 0
    for l, h in zip(shell[x], shell[y]):
        eq |= l & h
    return ((1 << n) - 1) ^ eq


def regular_test(q, delete=0):
    base = paley(q, q - delete)
    s = shells(base)
    ck(max(map(len, s)) == 3, "base-diameter")
    if not delete:
        for x, y in combinations(range(q), 2):
            ck(
                pop(base[x]) == idiv(q - 1, 2)
                and pop(base[x] & base[y]) == idiv(q - 1, 4) - int(bool(base[x] & (1 << y))),
                "srg",
            )
    f = q - delete
    g = blow(base, [0] * f, False)
    sh = shells(g)
    n = len(g)
    ck(max(map(len, sh)) == 3, "diameter")
    allh, with_w = Counter(), Counter()
    for u, v in combinations(range(n), 2):
        D = difference(sh, u, v, n)
        if v < 2 * f and idiv(u, 2) == idiv(v, 2):
            ck(D == ((1 << u) | (1 << v) | (1 << (n - 1))), "near-twin")
            continue
        h = n - pop(D)
        if fault == "wrong-complement":
            h += 1
        allh[h] += 1
        if not (D & (1 << (n - 1))):
            with_w[h] += 1
        if not delete:
            want = (
                q + 1 + (u % 2)
                if v == 2 * f
                else q + 1 + 2 * int(bool(base[idiv(u, 2)] & (1 << idiv(v, 2))))
                + int((u % 2) != (v % 2))
            )
            ck(pop(D) == want, "resolving-size")
    ck(sum(allh.values()) == 2 * f * f, "pair-total")
    return allh, with_w


@lru_cache(None)
def weights(n):
    prefix = Q(0)
    ws = []
    for k in range(n):
        mu = Q(n, n - k)
        w = Q(n * (n + k), pow(n - k, 2)) + 2 * mu * prefix
        c = choose(n, k)
        ws.append((qdiv(mu, c), qdiv(w, c)))
        prefix += mu
    return ws


def profile_moments(n, counts):
    a = b = Q(0)
    for c, (w, u) in zip(counts, weights(n)):
        if c:
            a += c * w
            b += c * u
    return a, b


def stage_moments(n, counts):
    eu = vu = em = es = Q(0)
    for j in range(n + 1):
        aj = Q(counts[j], choose(n, j)) if j < n else Q(0)
        prev = Q(counts[j - 1], choose(n, j - 1)) if j else Q(1)
        pj = prev - aj
        em += pj * eu
        es += pj * (vu + eu * eu)
        if j < n:
            eu += Q(n, n - j)
            vu += Q(n * j, pow(n - j, 2))
    return em, es


def vcomplete(n):
    return sum((Q(n * j, pow(n - j, 2)) for j in range(n - 1)), Q(0))


def A_counts(q):
    n = 2 * q + 1
    out = []
    for k in range(n):
        factor = 1 if fault == "omit-orientations" else (pow(2, 2 * q - k) if k <= 2 * q else 0)
        out.append(choose(2 * q, k) - choose(q, k - q) * factor)
    return out


def clock(q):
    I = Q(1)
    L = Q(1)
    for j in range(1, q + 1):
        I *= Q(2 * j, 2 * j + (2 if fault == "beta-den" else 1))
        L += Q(1, 2 * j + 1)
    return I, L, 1 - 2 * I * (L - 1) - I * I


def clock_check(q):
    n = 2 * q + 1
    aa = A_counts(q)
    m, s = profile_moments(n, aa)
    ck((m, s) == stage_moments(n, aa), "rank-moments")
    I, L, v = clock(q)
    surv1 = sum((pow(-1, i + 1) * Q(comb(q, i), 2 * i + 1) for i in range(1, q + 1)), Q(0))
    surv2 = sum(
        (pow(-1, i + 1) * Q(2 * comb(q, i), pow(2 * i + 1, 2)) for i in range(1, q + 1)),
        Q(0),
    )
    ck(surv1 == 1 - I and surv2 == 2 * (1 - I * L), "beta-integrals")
    ck(qdiv(m, n) == surv1, "near-clock-mean")
    corr = 0 if fault == "omit-clock-noise" else m
    ck(qdiv(s - m * m + corr, n * n) == v == surv2 - surv1 * surv1, "near-clock-var")
    return m, s


def bounds(q, hist, with_w=None):
    n = 2 * q + 1
    aa = A_counts(q)
    bb = []
    for k, a in enumerate(aa):
        union = sum(t * choose(h, k) for h, t in hist.items())
        b = min(choose(n, k) - a, union)
        if with_w is not None and k < q:
            b = min(b, sum(t * choose(h - 1, k - 1) for h, t in with_w.items()))
        bb.append(b)
    m, s = profile_moments(n, aa)
    mb, sb = profile_moments(n, bb)
    return s - (m + mb) * (m + mb), s + sb - m * m, mb


def bridge():
    primes = [n for n in range(149, 256, 4) if prime(n)]
    ck(primes == [149, 157, 173, 181, 193, 197, 229, 233, 241], "prime-coverage")
    floors = [290, 859, 2238, 3051, 4427, 4927, 9735, 10438, 11912]
    for q, lower in zip(primes, floors):
        h, _ = regular_test(q)
        ck(max(h) == q, "paley-h-max")
        l, u, _ = bounds(q, {q: 2 * q * q})
        ck(l <= u, "sandwich-order")
        clock_check(q)
        d = l - vcomplete(2 * q + 1)
        ck(d > lower, "bridge-floor")
        print("BRIDGE", q, dec(d))
    h, hw = regular_test(149, 4)
    expected = [628, 628, 3132, 3132, 6576, 6576, 6753, 6753, 3300, 3300, 636, 636]
    ck(h == Counter(dict(zip(range(138, 150), expected))), "291-histogram")
    l, u, _ = bounds(145, h)
    b = vcomplete(291)
    d = l - b
    ck(
        Q(5283475, 100) <= l < Q(5283476, 100)
        and Q(5279475, 100) <= b < Q(5279476, 100)
        and Q(3999, 100) <= d < 40,
        "291-intervals",
    )
    clock_check(145)
    strong = bounds(145, h, hw)[0] - b
    one = l - b + weights(291)[1][1]
    ck(one > 40 and strong > Q(16149, 100), "291-strengthened-gap")
    print("G291_GAPS", dec(l), dec(b), dec(d), dec(one), dec(strong))


def tail_checks():
    I, L, v = clock(256)
    ck(L - 1 > 2 and Q(6920, 10000) <= v < Q(6921, 10000), "analytic-start")
    ck(Q(1, 480) + Q(1, 60 * 256) < Q(3, 1000), "small-k-cost")
    ck(Q(2 * (8 * 32 + 7), pow(2, 32)) < Q(1, 1000), "large-k-cost")
    ck(Q(69, 100) - Q(1, 513) - Q(2, 100) - Q(1, 10000) > Q(65, 100), "analytic-gap")
    ck(sum((Q(1, i * i) for i in range(2, 11)), Q(1, 10)) < Q(65, 100), "clique-tail")
    for q in [5, 149, 256, 257, 263, 313]:
        i, l, vq = clock(q)
        ii, ll, vn = clock(q + 1)
        ck((ii * (ll - 1) <= i * (l - 1)) == (Q(2 * (q + 1), 2 * q + 3) <= l - 1), "monotone-iff")
        if q >= 256:
            h = idiv(q, 8)
            n = 2 * q + 1
            bb = qdiv(bounds(q, {q: 2 * q * q})[2], n)
            maj = Q(h * (h + 1), 2 * n * (n - h)) + Q(2 * q * q, (q + 1) * pow(2, h))
            ck(vn > vq and vq >= v and bb <= maj < Q(1, 100), "tail-points")
    print("TAIL_ANCHOR", dec(v), dec(L - 1))


def flags_profile(n, Ds):
    bad = bytearray(1 << n)
    for D in set(Ds):
        e = ((1 << n) - 1) ^ D
        a = e
        while True:
            bad[a] = 1
            if a == 0:
                break
            a = (a - 1) & e
    counts = [0] * n
    for a, is_bad in enumerate(bad):
        if is_bad:
            counts[pop(a)] += 1
    return counts


def direct_chain(n, Ds):
    U = (1 << n) - 1
    em = [Q(0)] * (1 << n)
    es = em.copy()
    for s in range(U - 1, -1, -1):
        if all(s & d for d in Ds):
            continue
        new = [s | (1 << j) for j in indices(U ^ s)]
        ln = len(new)
        em[s] = qdiv(n + sum((em[t] for t in new), Q(0)), ln)
        es[s] = qdiv(n * (2 * em[s] - 1) + sum((es[t] for t in new), Q(0)), ln)
    return em[0], es[0]


def plus(q, colors, full=False, chain=False):
    r = max(colors) + 1
    g = blow(paley(q, q), colors, True)
    n = len(g)
    sh = shells(g)
    ck(max(map(len, sh)) == 3, "plus-diameter")
    tw, nt = [], []
    for u, v in combinations(range(n), 2):
        D = difference(sh, u, v, n)
        d = pop(D)
        if v < 2 * q and idiv(u, 2) == idiv(v, 2):
            ck(D == ((3 << (u - (u % 2))) | (1 << (2 * q + colors[idiv(u, 2)]))), "plus-twins")
            tw.append(D)
            continue
        nt.append(D)
        if v == n - 1:
            lower = q + 2
        elif u >= 2 * q:
            lower = 2 + colors.count(u - 2 * q) + colors.count(v - 2 * q)
        elif v >= 2 * q:
            lower = 2 + idiv(q - 1, 2)
        else:
            lower = q + 1
        ck(d >= lower and d * 8 * (r + 1) >= n, "plus-alpha")
    if full:
        groups = ([1 << (2 * q + c) for c in range(r)], tw, nt, tw + nt)
        profiles = [flags_profile(n, ds) for ds in groups]
        ms = [profile_moments(n, p) for p in profiles]
        if chain:
            ck(direct_chain(n, groups[-1]) == ms[-1], "plus-absorbing-chain")
        for p, m in zip(profiles, ms):
            ck(m == stage_moments(n, p), "plus-rank")
        em, es = ms[0]
        target = sum((Q(n * n, j * j) - Q(n, j) for j in range(1, r + 1)), Q(0))
        if fault == "marker-var-convention":
            target += em
        ck(es - em * em == target, "marker-variance")
        ck(all(a <= b for a, b in zip(profiles[1], profiles[0])), "marker-domination")
        for k in range(n):
            ck(
                max(profiles[1][k], profiles[2][k]) <= profiles[3][k]
                <= sum(p[k] for p in profiles[1:3]),
                "plus-max-event",
            )
        return (ms[3][1] - ms[3][0] * ms[3][0], min(map(pop, nt)))


def plus_test():
    for q in [5, 13, 17, 29]:
        for r in range(1, idiv(q, 2) + 1):
            colors = [x % r for x in range(q)]
            plus(q, colors)
            if q == 5:
                v, md = plus(q, colors, True, True)
                print("PLUS_EXACT", q, r, v.numerator, v.denominator, md)
    for small in combinations(range(5), 2):
        plus(5, [int(x in small) for x in range(5)], True)
    q = 5
    colors = [0, 0, 0, 1, 1]
    g0 = blow(paley(q, q), colors, False)
    g = blow(paley(q, q), colors, True)

    def d_dist(a, u, v):
        return next(i for i, mask in enumerate(shells(a)[u]) if mask & (1 << v))

    ck(d_dist(g0, 10, 11) == 3 and d_dist(g, 10, 11) == 2, "z-shortcut")
    for m in [1, 2, 3, 7, 32, 145]:
        p = Q(1)
        for j in range(1, m + 1):
            p *= Q(2 * j, 2 * j + 1)
        alt = sum((pow(-1, i) * Q(comb(m, i), 2 * i + 1) for i in range(m + 1)), Q(0))
        ck(p == alt and p * p <= Q(1, m + 1), "block-race")
    for n, m in [(12, 5), (13, 3), (29, 6)]:
        for t in (1, idiv(n, 2), n, 2 * n, 3 * n):
            p = pow(Q(n - 2, n), t)
            joint = pow(Q(n - 4, n), t)
            e = m * p
            var = e * (1 - p) + m * (m - 1) * (joint - p * p)
            pr0 = sum((pow(-1, j) * comb(m, j) * pow(Q(n - 2 * j, n), t) for j in range(m + 1)), Q(0))
            ck(0 <= pr0 <= qdiv(var, e * e) and 0 <= var <= e and joint <= p * p, "negative-cov")
    print("PLUS_SHORTCUT_BLOCK_RACE_OK")


def canon(g):
    n = len(g)
    colors = [pop(a) for a in g]
    while True:
        signatures = [(colors[i], tuple(sorted(colors[j] for j in indices(g[i])))) for i in range(n)]
        nums = {s: i for i, s in enumerate(sorted(set(signatures)))}
        nxt = [nums[s] for s in signatures]
        stable = len(set(colors)) == len(nums)
        colors = nxt
        if stable:
            break
    classes = [[u for u, c in enumerate(colors) if c == i] for i in sorted(set(colors))]

    def keyperm(p):
        v = 0
        for j, y in enumerate(p):
            for x in p[:j]:
                v = (v << 1) | ((g[x] >> y) & 1)
        return v

    return min(keyperm(sum(p, ())) for p in product(*(permutations(C) for C in classes)))


def small_graphs():
    prev = [(0,)]
    known = [1, 2, 6, 21, 112, 853]
    for n in range(2, 8):
        acc = {}
        for g in prev:
            for b in range(1, 1 << (n - 1)):
                G = tuple(row | (((b >> i) & 1) << (n - 1)) for i, row in enumerate(g)) + (b,)
                key = canon(G)
                if key not in acc:
                    acc[key] = G
        prev = list(acc.values())
        ck(len(prev) == known[n - 2], "unlabeled-connected")
        winners = [[], []]
        mini = [None, None]
        maxima = [None, None]
        for g in prev:
            sh = shells(g)
            vv = [
                tuple(next(i for i, m in enumerate(sh[o]) if m & (1 << s)) for s in range(n))
                for o in range(n)
            ]
            ee = [
                tuple(min(x, y) for x, y in zip(vv[i], vv[j]))
                for i, j in combinations(range(n), 2)
                if g[i] & (1 << j)
            ]
            deg = sorted(map(pop, g))
            for mode, vecs in enumerate((vv, ee)):
                Ds = [
                    sum(1 << j for j in range(n) if a[j] != b[j])
                    for a, b in combinations(vecs, 2)
                ]
                p = flags_profile(n, Ds)
                eu, es = profile_moments(n, p)
                ck((eu, es) == stage_moments(n, p), "small-stage")
                var = es - eu * eu
                if mini[mode] is None or var < mini[mode]:
                    mini[mode] = var
                    winners[mode] = []
                if var == mini[mode]:
                    winners[mode].append(deg)
                if maxima[mode] is None or var > maxima[mode]:
                    maxima[mode] = var
                if n >= 3:
                    ispath = deg == [1, 1] + [2] * (n - 2)
                    ck((p[1] < n) == ispath, "singleton-path")
                    if ispath:
                        ck(var == Q(3 * (n - 2), pow(n - 1, 2)), "path-variance")
                    if deg == [2] * n:
                        hn = idiv(n, 2)
                        cv = Q(n, pow(n - 1, 2)) if n % 2 else Q(hn, pow(hn - 1, 2))
                        ck(var == cv, "cycle-variance")
        ck(maxima[0] == vcomplete(n), "small-no-counterexample")
        if n in (5, 7):
            for mode in (0, 1):
                ck(mini[mode] == Q(n, pow(n - 1, 2)) and winners[mode] == [[2] * n], "odd-unique")
        if n == 3:
            ck(mini == [Q(3, 4)] * 2 and all(len(t) == 2 for t in winners), "three-ties")
        print(
            "SMALL", n, len(prev),
            mini[0].numerator, mini[0].denominator,
            mini[1].numerator, mini[1].denominator,
            maxima[0].numerator, maxima[0].denominator,
        )

    def f(k):
        return 2 * pow(k, 3) - 14 * k * k + 17 * k - 6

    for k in range(2, 35):
        dif = Q(6 * (k - 1), pow(2 * k - 1, 2)) - Q(k, pow(k - 1, 2))
        ck(
            dif * pow(2 * k - 1, 2) * pow(k - 1, 2) == f(k)
            and (f(k) > 0) == (k >= 6)
            and f(k + 1) - f(k) == 6 * k * k - 22 * k + 5,
            "cubic",
        )
    print("PATH_CYCLE_CUBIC_OK")


def negcontrols():
    global fault

    def hist5():
        h, _ = regular_test(5)
        ck(max(h) == 5, "small-h")

    def changedbase():
        h, _ = regular_test(149, 3)
        ck(sum(h.values()) == 2 * 145 * 145, "wrong-base")

    def swapped():
        h, _ = regular_test(149, 4)
        h[138], h[140] = h[140], h[138]
        ck(h[138] == 628, "hist-ordered")

    def rawmargin():
        h, hw = regular_test(149, 4)
        ck(bounds(145, h, hw)[0] - vcomplete(291) < 40, "raw-margin")

    def wrongmarker():
        n = 101
        t = 3 * n
        ck(1 - pow(Q(n - 1, n), t) <= Q(1, 4), "wrong-event")

    cases = [
        ("omit-orientations", lambda: clock_check(7), "near-clock-mean"),
        ("beta-den", lambda: clock_check(5), "beta-integrals"),
        ("omit-clock-noise", lambda: clock_check(5), "near-clock-var"),
        ("marker-to-b", hist5, "near-twin"),
        ("wrong-complement", hist5, "small-h"),
        ("marker-var-convention", lambda: plus(5, [0, 1, 0, 1, 0], True), "marker-variance"),
        ("drop-three-not-four", changedbase, "wrong-base"),
        ("ordered-h-shuffle", swapped, "hist-ordered"),
        ("literal-upper-40", rawmargin, "raw-margin"),
        ("event-complement", wrongmarker, "wrong-event"),
    ]
    killed = []
    for name, fn, expected in cases:
        fault = name
        try:
            fn()
        except Mismatch as e:
            ck(str(e) == expected, "off-target " + name + " " + str(e))
            killed.append(name)
        else:
            raise Mismatch("escaped " + name)
        finally:
            fault = ""
    print("BUILTIN_CONTROLS_KILLED", len(killed), "OF", len(cases))


MUTANTS = [
    ("tail-bad-gap", "Q(69, 100) - Q(1, 513) - Q(2, 100) - Q(1, 10000) > Q(65, 100)", "Q(69, 100) < Q(65, 100)"),
    ("bridge-drop-prime", "primes == [149, 157, 173, 181, 193, 197, 229, 233, 241]", "primes == [149, 157]"),
    ("291-wrong-hist", "expected = [628, 628, 3132,", "expected = [627, 628, 3132,"),
    ("291-wrong-gap-bound", "strong > Q(16149, 100)", "strong > Q(20000, 100)"),
    ("clock-drop-corr", 'corr = 0 if fault == "omit-clock-noise" else m', "corr = 0"),
    ("block-race-bad-bound", "p * p <= Q(1, m + 1)", "p * p <= Q(1, m + 2)"),
    ("z-shortcut-flip", "d_dist(g0, 10, 11) == 3 and d_dist(g, 10, 11) == 2", "d_dist(g, 10, 11) == 3"),
    ("odd-unique-wrong", "winners[mode] == [[2] * n]", "winners[mode] == [[1, 1] + [2] * (n - 2)]"),
    ("cubic-wrong-cutoff", "(f(k) > 0) == (k >= 6)", "(f(k) > 0) == (k >= 5)"),
    ("clique-tail-flip",
     "sum((Q(1, i * i) for i in range(2, 11)), Q(1, 10)) < Q(65, 100)",
     "Q(1, 2) > Q(65, 100)"),
]


def run_mutants():
    src = open(__file__, "r", encoding="ascii").read()
    sep = chr(10) + "MUTANTS = ["
    head, tail = src.split(sep, 1)
    killed = 0
    for name, old, new in MUTANTS:
        ck(head.count(old) == 1, "mutant anchor not unique " + name)
        patched = head.replace(old, new, 1) + sep + tail
        fd, path = tempfile.mkstemp(prefix="geneson_mut_", suffix=".py")
        os.close(fd)
        try:
            with open(path, "w", encoding="ascii", newline=chr(10)) as fh:
                fh.write(patched)
            flags = ["-B", "-S", "-O"] if not __debug__ else ["-B", "-S"]
            proc = subprocess.run(
                [sys.executable] + flags + [path, "--probe"],
                capture_output=True,
                timeout=60,
            )
            ck(proc.returncode != 0, "mutant survived " + name)
            killed += 1
        finally:
            if os.path.exists(path):
                os.remove(path)
    print("PHYSICAL_MUTANTS_KILLED", killed, "OF", len(MUTANTS))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    tail_checks()
    bridge()
    plus_test()
    small_graphs()
    negcontrols()
    if "--probe" not in sys.argv[1:]:
        run_mutants()
        print("PASS: GENESON_QUESTION_8_6_VERIFIED")


if __name__ == "__main__":
    main()
