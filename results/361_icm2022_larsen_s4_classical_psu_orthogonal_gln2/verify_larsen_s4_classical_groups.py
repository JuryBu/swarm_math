"""Exact algebraic verifier for Larsen ICM 2022 Section 4 classical group bounds.

Standalone Python 3.9+ standard-library certificate (offline, zero external
dependencies). Executes all unitary, centerless orthogonal, binary linear,
projective linear, and symplectic exact algebraic verification modules plus
48 physical temporary-file source-mutation tests in both -B -S and -B -S -O
modes. Pass --source <path/to/ctoline5.tbl> to verify CTblLib 1.3.4 L5(2)/L6(2)
tables directly, or --no-mutate to skip mutation testing.
"""

import ast
import base64
import collections
import functools
import hashlib
import itertools
import json
import math
import operator
import os
import re
import struct
import subprocess
import sys
import tempfile
import zlib
from fractions import Fraction as F
from pathlib import Path


def ck(success, name):
    if not success:
        raise ValueError(name)


def frac_inv(val):
    return F(val.denominator, val.numerator)


def is_prime(p):
    return p > 1 and all(p % i for i in range(2, math.isqrt(p) + 1))


def unit():
    # Expand the identity-primary factors by partitions of each dimension.
    def parts(k, hi):
        if k == 0:
            yield ()
        for i in range(1, min(hi, k) + 1):
            for tail in parts(k - i, i):
                yield (i,) + tail

    def mass(lam):
        power = sum(sum(v >= i for v in lam) ** 2 for i in range(1, max(lam, default=0) + 1))
        den = F(2 ** power, 1)
        for mult in collections.Counter(lam).values():
            for i in range(1, mult + 1):
                den *= 1 - F(1, (-2) ** i)
        return frac_inv(den)

    N = 20
    P, A = [], []
    for k in range(N + 1):
        pp = [(len(u), mass(u)) for u in parts(k, k)]
        P.append(sum(x for _, x in pp))
        A.append(sum(x for h, x in pp if h >= 2))
        ck(P[k] == F(2 ** (k * (k - 1) // 2), math.prod(2 ** j - (-1) ** j for j in range(1, k + 1))),
           "local_partition")

    def cv(a, b):
        return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(N + 1)]

    all_lin = cv(cv(P, P), P)
    # In the determinant group ring Q[C3], index coefficients by residues mod 3.
    tri = [[F(0)] * 3 for _ in range(N + 1)]
    tri[0][0] = F(1)
    for exponent in range(3):
        tri = [[sum(tri[k - j][(t - exponent * j) % 3] * P[j] for j in range(k + 1))
                for t in range(3)] for k in range(N + 1)]
    B, bias = [], []
    det = []
    for k in range(N + 1):
        B.append(1 - sum(all_lin[j] * B[k - j] for j in range(1, k + 1)))
        # Total measure per determinant coset is 1/3 for k > 0, and 1 at det=1 for k = 0.
        det.append([((F(1, 3) if k else F(t == 0)) -
                     sum(tri[j][x] * det[k - j][(t - x) % 3] for j in range(1, k + 1) for x in range(3)))
                    for t in range(3)])
        bias.append(det[k][0] - det[k][1])
        r = k // 3
        bm = F((-1) ** (r * (r + 1) // 2), math.prod(8 ** j - (-1) ** j for j in range(1, r + 1)))
        ck(bias[k] == (0 if k % 3 else bm), "fourier_sign")
        ck(sum(det[k]) == B[k] and det[k][1] == det[k][2], "coset_deconvolution")

    D = [B[i] + 2 * bias[i] for i in range(N + 1)]
    # D[0] = 1 + 2 = 3; for m > 0, D[m] is a conditional probability in [0, 1].
    ck(D[0] == F(3) and all(F(0) <= D[m] <= F(1) for m in range(1, N + 1)), "domination_bounds")
    # Sharp counter-stratum (q, n, k, m) = (2, 5, 2, 3): GU stratum 1/81 vs SU stratum 0.
    ck(B[3] * F(1, 18) == F(1, 81) and D[3] == F(0), "su5_stratum_zero")
    # Exact k = 2 scalar-block density at n = 7 equals B[5] / 18 = 1/99.
    ck(B[5] * F(1, 18) == F(1, 99), "exact_k2_n7")

    S = cv(A, [3 * d[0] if k else d[0] for k, d in enumerate(det)])
    # Complement dimension 0 still normalizes by |GU_n| / |SU_n| = 3, adding 2 * A[k].
    S = [S[k] + 2 * A[k] for k in range(N + 1)]
    ck(S == cv(A, D), "normalizer")
    ck(S[2] == F(1, 6) and S[4] == F(107, 3240) and S[5] == F(3019, 213840), "unit_small")
    ck(B[:7] == [1, 0, 0, F(2, 9), F(1, 5), F(2, 11), F(104, 567)], "avoid_small")
    ck(B[18] == F(101083141870045717029585702718501136, 549580685634000602526103267002307875), "B18")
    gap = B[18] - F(2, 3 ** 10) - F(2, 7 ** 6) - F(18, 98)
    ck(gap == F(38345177122866843624550381823223023, 188506175172462206666453420581791601125), "unit_gap")
    ck(gap > 0 and min(S[k] for k in range(2, N + 1) if k % 3) >= F(1, 99), "unit_tail")
    print("unit s[2..20] (3|n: SU slice only)", ";".join(map(str, S[2:])))
    print("tail gap", gap, "B18", B[18])


def gu():
    # F4 = F2[t]/(t^2 + t + 1); enumerate all ordered orthonormal bases of F4^3.
    def m(x, y):
        z = (x if y & 1 else 0) ^ (x << 1 if y & 2 else 0)
        return z ^ (7 if z & 4 else 0)

    def dot(a, b):
        return functools.reduce(operator.xor, (m(x, m(y, y)) for x, y in zip(a, b)), 0)

    perms = list(itertools.permutations(range(3)))

    def d(cols):
        return functools.reduce(
            operator.xor, (m(m(cols[0][i], cols[1][j]), cols[2][k]) for i, j, k in perms)
        )

    vec = [v for v in itertools.product(range(4), repeat=3) if dot(v, v) == 1]
    total, good = [0] * 4, [0] * 4
    for a, b in itertools.permutations(vec, 2):
        if dot(a, b):
            continue
        for c in vec:
            if dot(a, c) or dot(b, c):
                continue
            cols = (a, b, c)
            delta = d(cols)
            total[delta] += 1
            if all(d([[x ^ (t if i == j else 0) for i, x in enumerate(v)]
                      for j, v in enumerate(cols)]) for t in (1, 2, 3)):
                good[delta] += 1
    ck(total == [0, 216, 216, 216] and good == [0, 0, 72, 72], "gu_cosets")
    print("GU3(2) det=1,t,t+1", good[1:], "/", total[1:])


def rank2(rows):
    piv = {}
    for v in rows:
        while v:
            j = v.bit_length()
            if j not in piv:
                piv[j] = v
                break
            v ^= piv[j]
    return len(piv)


def opt(T, sizes):
    n = len(sizes)
    # Exact maximum-weight independent set for a single non-identity target.
    allowed = tuple(i for i in range(n) if T[i][i] == 0)

    @functools.lru_cache(None)
    def f(vs):
        if not vs:
            return (0, ())
        w, wit = 0, ()
        for u, i in enumerate(vs):
            sub, choice = f(tuple(j for j in vs[u + 1:] if T[i][j] == 0))
            if sizes[i] + sub > w:
                w, wit = sizes[i] + sub, (i,) + choice
        return w, wit

    return f(allowed)


def glsmall(n):
    mask = (1 << n) - 1
    ident = sum(1 << (n * i + i) for i in range(n))
    rows = {a: [(a >> (n * i)) & mask for i in range(n)] for a in range(1 << (n * n))}
    group = [a for a, r in rows.items() if rank2(r) == n]
    tabs = {}
    for a in group:
        t = [0]
        for r in rows[a]:
            t.extend([x ^ r for x in t])
        tabs[a] = t

    def mul(a, b):
        t = tabs[b]
        return sum(t[v] << (i * n) for i, v in enumerate(rows[a]))

    def code(v):
        return sum(x << (i * n) for i, x in enumerate(v))

    u, v = ((7, 5, 1), (4, 1, 6)) if n == 3 else ((9, 7, 13, 6), (10, 15, 7, 9))
    x, y = code(u), code(v)
    ck(mul(x, y) == (ident ^ 2) and all(rank2(rows[z ^ ident]) == n for z in (x, y)), "trans_base")
    if n == 3:
        # Verify the 2x2 derangement induction block C = (2, 3), C^-1 = (3, 1).
        c2, c2i, e2 = (2, 3), (3, 1), (1, 2)
        ck(rank2(c2) == 2 and rank2([a ^ b for a, b in zip(c2, e2)]) == 2, "ind_block")
        p0 = (c2i[0] if c2[0] & 1 else 0) ^ (c2i[1] if c2[0] & 2 else 0)
        p1 = (c2i[0] if c2[1] & 1 else 0) ^ (c2i[1] if c2[1] & 2 else 0)
        ck((p0, p1) == e2, "ind_block")
    inv = {a: sum(tabs[a].index(1 << i) << (i * n) for i in range(n)) for a in group}
    labels, reps, sizes = {}, [], []
    for a in [ident] + group:
        if a in labels:
            continue
        orb = {mul(mul(z, a), inv[z]) for z in group}
        for b in orb:
            labels[b] = len(reps)
        reps.append(a)
        sizes.append(len(orb))
    # Direct verification of non-self-reciprocal Singer self-square transvections.
    order_s = (1 << n) - 1
    singer_cnt, dir_cnt = 0, 0
    for rep in reps:
        t_rep = tabs[rep]
        vec, k_ord = 1, 0
        for step in range(1, order_s + 1):
            vec = t_rep[vec]
            if vec == 1:
                k_ord = step
                break
        if k_ord != order_s:
            continue
        b_mat = inv[rep]
        if labels[b_mat] == labels[rep]:
            continue
        singer_cnt += 1
        for u_vec in range(1, 1 << n):
            hits = 0
            for v_vec in range(1, 1 << n):
                if bin(u_vec & v_vec).count("1") % 2:
                    continue
                t_rows = [(1 << i) ^ (u_vec if (v_vec >> i) & 1 else 0) for i in range(n)]
                t_mat = code(t_rows)
                cand = mul(b_mat, t_mat)
                if labels[cand] == labels[rep]:
                    ck(mul(rep, cand) == t_mat, "singer_self_square")
                    hits += 1
            ck(hits == 1, "singer_self_square")
            dir_cnt += 1
    ck(singer_cnt == 2 and dir_cnt == 2 * order_s, "singer_self_square")
    der = [i for i, a in enumerate(reps) if rank2(rows[a ^ ident]) == n]
    best, mn = (0, -1, ()), len(group)
    ts = []
    for h, a in enumerate(reps):
        T = [[0] * len(reps) for _ in reps]
        for z in group:
            T[labels[z]][labels[mul(inv[z], a)]] += 1
        ck(list(map(sum, T)) == sizes and T == list(map(list, zip(*T))), "tensor_small")
        mn = min(mn, sum(T[i][j] for i in der for j in der))
        w, wit = opt(T, sizes)
        if h and w > best[0]:
            best = (w, h, wit)
        ts.append(T)
    ref = (25, 3, (0, 5), 12) if n == 3 else (1457, 13, (0, 6, 11), 1568)
    w, t, witness, limit = ref
    ck(w == best[0] and mn == limit and sum(sizes[i] for i in witness) == w and
       all(ts[t][i][j] == 0 for i in witness for j in witness), "extreme_small")
    print("GL", n, len(group), len(reps), "maximum,witness,minD2", *best, mn,
          "singer_dirs", dir_cnt)
    return (ident, rows, group, mul, inv)


def recip(data):
    ident, rows, G, mul, inv = data

    def pol(a, dual):
        b = mul(a, a)
        return mul(b, a) ^ (b if dual else a) ^ ident

    I, J = [], []
    for x in G:
        if pol(x, False) == 0:
            I.append(x)
        if pol(x, True) == 0:
            J.append(x)
    ck(len(I) == len(J) == 24 and set(map(inv.get, I)) == set(J) and not set(I) & set(J), "dual3")
    avoid = len(set(G) - set(I + J))
    ck(F(avoid, len(G)) == F(5, 7), "union_sharp_m3")
    c = I[0]
    hom = collections.Counter(mul(x, c) == mul(c, x) for x in G)
    ck(hom[True] == 7, "simple_units")
    ck(sum(sum(mul(w, f) == mul(f, c) for f in G) for w in G) == len(G), "emb_expect")
    ranks = set()
    for a, b in itertools.product(I, repeat=2):
        d = inv[b]
        low = 2 * rank2(rows[pol(a, False) ^ pol(d, False)])
        high = 2 * 3 * rank2(rows[a ^ d])
        ck(low == 6 and low <= high, "rank_two_blocks")
        ranks.add(high)
    central = (8 ** 2 - 1) * (8 ** 2 - 8)
    ck(central == 3528 and F(avoid, len(G) * central) == F(5, 24696), "global_ratio")
    print("reciprocal blocks", len(I), len(J), "avoid", avoid, "Lipschitz upper ranks", sorted(ranks))


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def mm(a, b):
    return [[sum(x * y for x, y in zip(r, c)) % 3 for c in zip(*b)] for r in a]


def plus(a, b, t=1):
    return [[(x + t * y) % 3 for x, y in zip(r, s)] for r, s in zip(a, b)]


def detinv(a):
    n = len(a)
    m = [r[:] + e for r, e in zip(a, eye(n))]
    d = 1
    for i in range(n):
        j = next((j for j in range(i, n) if m[j][i] % 3), None)
        if j is None:
            return 0, None
        if j != i:
            d = -d
            m[i], m[j] = m[j], m[i]
        v = m[i][i]
        d = d * v % 3
        m[i] = [x * v % 3 for x in m[i]]
        for j in range(n):
            if j != i:
                z = m[j][i]
                m[j] = [(x - z * y) % 3 for x, y in zip(m[j], m[i])]
    return d, [r[n:] for r in m]


def orth():
    # Exhaustive 4x4 alternating forms over F3 (both discriminants) plus 6x6 samples.
    def tr(a):
        return list(map(list, zip(*a)))

    for n in (4, 6):
        I = eye(n)
        for sign in (1, 2):
            B = eye(n)
            B[-1][-1] = sign
            vals = []
            ns = 3 ** 6 if n == 4 else 729
            pairs = list(itertools.combinations(range(n), 2))
            for k in range(ns):
                v = k if n == 4 else (524287 * k + 709643) % (3 ** 15)
                Y = [[0] * n for _ in range(n)]
                for i, j in pairs:
                    v, y = divmod(v, 3)
                    Y[i][j], Y[j][i] = y, (-y) % 3
                X = mm(B, Y)
                if not detinv(X)[0]:
                    continue
                _, inv = detinv(plus(I, X))
                if inv is None:
                    continue
                g = mm(plus(I, X, -1), inv)
                ck(mm(mm(tr(g), B), g) == B and detinv(g)[0] == 1, "cayley_isom")
                ck(all(detinv(plus(I, g, t))[0] for t in (1, -1)), "cayley_eigen")
                vals.append(tuple(map(tuple, g)))
            ck(len(set(vals)) == len(vals) and bool(vals), "cayley_inj")
            print("Cayley F3 dim,lastGram,good,tested", n, sign, len(vals), ns)

    # GF(9) = F3[t]/(t^2 + 1), primitive root gamma = 1 + t, gamma^2 = 2t.
    for M, target in (([[1, 2], [1, 1]], 2), ([[0, 1], [2, 0]], 1)):
        det, inv = detinv(M)
        g = [r + [0, 0] for r in M] + [[0, 0] + r for r in tr(inv)]
        J = [[int(j == (i + 2) % 4) for j in range(4)] for i in range(4)]
        ck(mm(mm(tr(g), J), g) == J and all(detinv(plus(eye(4), g, t))[0] for t in (1, -1)), "calib_isom")
        # Zassenhaus spinor norm formula when -1 is absent: det((I + g)/2) mod squares.
        ck(detinv(plus(eye(4), g))[0] == target == det, "calib_spinor")
    ck(1 - F(3, 8) - F(1, 2) - F(1, 27) == F(19, 216), "cayley_union")
    ck(F(19, 216) * F(1, 4) == F(19, 864), "cayley_mass")


def extra():
    # Full reflection BFS of O_4^+(3) confirming path-independent spinor norm on calibrators.
    def frozen(a):
        return tuple(map(tuple, a))

    def tr(a):
        return list(map(list, zip(*a)))

    D = 4
    refl = []
    for v in itertools.product(range(3), repeat=D):
        if next((x for x in v if x), 0) != 1:
            continue
        Q = (v[0] * v[2] + v[1] * v[3]) % 3
        if not Q:
            continue
        cov = [v[(i + 2) % 4] for i in range(4)]
        r = [[(int(i == j) - v[i] * cov[j] * Q) % 3 for j in range(4)] for i in range(4)]
        refl.append((r, Q))
    start = frozen(eye(4))
    signs = {start: 1}
    todo = collections.deque([start])
    while todo:
        u = todo.popleft()
        for r, Q in refl:
            g = frozen(mm(r, u))
            s = signs[u] * Q % 3
            if g in signs:
                ck(signs[g] == s, "reflection_consistency")
            else:
                signs[g] = s
                todo.append(g)
    ck(len(signs) == 1152 and list(signs.values()).count(1) == 576, "orth4_order")
    for M in ([[1, 2], [1, 1]], [[0, 1], [2, 0]]):
        det, mi = detinv(M)
        g = frozen([r + [0, 0] for r in M] + [[0, 0] + r for r in tr(mi)])
        ck(signs[g] == det, "spinor_reflections")
    print("O4+(3) reflection BFS", len(signs), "spinor 1 class", 576)

    # Minus-type trace-norm quadratic spaces over F3 in dimensions 6 and 8 (s = 3, 4).
    for f in ((1, 2, 0, 1), (2, 1, 0, 0, 1)):
        s = len(f) - 1
        q = 3 ** s

        def dig(a):
            return [(a // (3 ** j)) % 3 for j in range(s)]

        def enc(v):
            return sum((x % 3) * (3 ** j) for j, x in enumerate(v))

        def add(a, b, sign=1):
            return enc([x + sign * y for x, y in zip(dig(a), dig(b))])

        @functools.lru_cache(None)
        def mul(a, b):
            v = [0] * (2 * s - 1)
            for i, x in enumerate(dig(a)):
                for j, y in enumerate(dig(b)):
                    v[i + j] += x * y
            for k in range(len(v) - 1, s - 1, -1):
                for j in range(s):
                    v[k - s + j] -= v[k] * f[j]
            return enc(v[:s])

        ck(all(len({mul(x, a) for x in range(q)}) == q for a in range(1, q)), "field")
        sq = {mul(x, x) for x in range(q)}
        d = min(set(range(1, q)) - sq)

        def trace(a):
            t = 0
            for _ in range(s):
                t = add(t, a)
                a = mul(mul(a, a), a)
            ck(t < 3, "base_trace")
            return t

        trc = [trace(x) for x in range(q)]
        zero = sum(trc[add(mul(a, a), mul(d, mul(b, b)), -1)] == 0
                   for a, b in itertools.product(range(q), repeat=2))
        ck(zero == 1 + (q // 3 - 1) * (q + 1), "minus_type")
        print("trace norm dimension,zero vectors", 2 * s, zero)


def mmp(a, b, p):
    return [[sum(x * y for x, y in zip(r, c)) % p for c in zip(*b)] for r in a]


def addmp(a, b, p, s):
    return [[(x + s * y) % p for x, y in zip(u, v)] for u, v in zip(a, b)]


def detp(a, p):
    if not a:
        return 1
    return sum((-1) ** i * x * detp([u[:i] + u[i + 1:] for u in a[1:]], p)
               for i, x in enumerate(a[0])) % p


def inv2p(a, p):
    d = pow(detp(a, p), -1, p)
    return [[d * a[1][1] % p, -d * a[0][1] % p], [-d * a[1][0] % p, d * a[0][0] % p]]


def polrem2(a, b):
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length() - b.bit_length())
    return a


def arith():
    @functools.lru_cache(None)
    def irred(d):
        return (2 ** d - sum(i * irred(i) for i in range(1, d) if d % i == 0)) // d

    def pmass(n, d):
        Q = 2 ** d
        denom = F(1)
        for j in range(1, n // d + 1):
            denom *= 1 - F(1, Q ** j)
        return F(1, 2 ** n) * frac_inv(denom)

    def sr_count(k):
        # Norm-one torus intersect F_(2^d) has order gcd(2^k + 1, 2^d - 1).
        n = 2 * k
        exact = {}
        for d in range(1, n + 1):
            if n % d == 0:
                exact[d] = math.gcd(2 ** k + 1, 2 ** d - 1) - sum(v for e, v in exact.items() if d % e == 0)
        return exact[n] // n

    ck(pmass(3, 1) == F(64, 168) and pmass(4, 2) == F(16, 180), "primary_mass")
    ck([sr_count(k) for k in (1, 2, 3, 4, 5)] == [1, 1, 1, 2, 3], "self_recip_count")
    # Verify X^6 + X^5 + X^3 + X + 1 == (X^2 + X + 1)^3 mod 2, and X^6 + X^3 + 1 irreducible.
    poly_c = 7  # X^2 + X + 1
    p_sq = 0
    for i in range(3):
        if (poly_c >> i) & 1:
            p_sq ^= poly_c << i
    p_cu = 0
    for i in range(3):
        if (poly_c >> i) & 1:
            p_cu ^= p_sq << i
    ck(p_cu == ((1 << 6) | (1 << 5) | (1 << 3) | (1 << 1) | 1), "sextic_cube")
    sextic_sr = (1 << 6) | (1 << 3) | 1
    ck(all(polrem2(sextic_sr, g) for e in range(1, 4) for g in range(2 ** e + 1, 2 ** (e + 1), 2)),
       "sextic_sr_irred")
    ck(irred(6) == 9 and irred(3) == 2, "irred_counts")

    # Tightened constant 34 check across n = 2..30 via exact integer-square inequality,
    # and induction base m = 2 exact sum == 4 <= 8.
    ck(sum(F(2 ** d, d) for d in range(1, 3)) == F(4), "induction_m2")
    exact_b = []
    for n in range(2, 31):
        m = n // 2
        a_term = F(16 * (2 ** m), (2 ** n) * m)
        b_term = F(2 ** m + 1, n * (2 ** n - 1)) if n % 2 == 0 else F(0)
        bound = a_term + b_term
        if n <= 10:
            exact_b.append(bound)
        ck(bound * bound * (n * n) * (2 ** n) <= 34 * 34, "bound_34")
        if n == 2:
            ck(bound * bound * (n * n) * (2 ** n) == 34 * 34, "bound_34_tight")
        raw = sum((irred(d) - (1 if d == 1 else 0)) * pmass(n, d) for d in range(1, m + 1) if n % d == 0)
        if n % 2 == 0:
            raw += F(sr_count(m), 2 ** n - 1)
        ck(raw <= bound, "primary_envelope")
        ck(sum(F(2 ** d, d) for d in range(1, m + 1)) <= F(4 * (2 ** m), m), "induction_sum")
    ck(exact_b == [F(17, 2), F(4), F(25, 12), F(1), F(29, 42), F(1, 3), F(31, 120), F(1, 8), F(16, 155)],
       "exact_bn_values")

    # Unitary 5-dimensional self-dual block norm congruence and fiber sizes.
    for q in (2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 19, 25, 27, 31, 49):
        o = q ** 5 + 1
        exp = (q ** 10 - 1) // (q * q - 1)
        fib = (q ** 5 + 1) // (q + 1)
        h = sum(q ** j for j in range(5))
        ck(exp == fib * h and h % (q + 1) == 1, "unitary_5d_norm")
        ck(o // math.gcd(o, exp) == q + 1 and math.gcd(o, exp) == fib and fib > q * q, "unitary_5d_fiber")
        # Self-dual Frobenius orbit check: q^6 == -q mod (q^5 + 1).
        ck((q ** 6 + q) % o == 0, "unitary_5d_selfdual")

    # PSp_{2n}(3) counterexample density constant 25/82944.
    c_sz = (3 ** 4 - 1) // 2
    sp4_ord = (3 ** 4) * (3 ** 2 - 1) * (3 ** 4 - 1)
    avoid_lb = 1 - F(1, 3) * frac_inv(1 - F(1, 9))
    ck(c_sz == 40 and sp4_ord == 51840 and sp4_ord // c_sz == 1296, "psp3_density")
    ck(avoid_lb == F(5, 8) and avoid_lb * avoid_lb * F(c_sz, sp4_ord) == F(25, 82944), "psp3_density")

    # Exact D = 1 field construction for odd q > 3: u = (k + k^-1)/2, r = (k - k^-1)/2 => u^2 - 1 = r^2.
    d1_checked = 0
    for q in (5, 7, 11, 13, 19, 23):
        inv2 = pow(2, -1, q)
        for k in range(2, q - 1):
            ki = pow(k, -1, q)
            u = (k + ki) * inv2 % q
            r = (k - ki) * inv2 % q
            ck(r != 0 and (u * u - 1 - r * r) % q == 0, "d1_field_lift")
            for a in range(1, q):
                ap = (-a + a * u * u) % q
                ck(ap == a * r * r % q, "d1_field_lift")
            d1_checked += 1
        if q == 7:
            inv2_7 = pow(2, -1, 7)
            u7 = (2 + pow(2, -1, 7)) * inv2_7 % 7
            ck(u7 == 3 and (u7 * u7 - 1) % 7 == 1, "d1_field_lift")

    # Sylvester shear uniqueness, binary permutation character tau, and direct Jordan action traces.
    A2 = [[0, 1], [1, 1]]
    B2 = [[1, 0], [0, 1]]
    basis = [list(t) for t in itertools.product(range(2), repeat=2)]
    shears = 0
    for u in basis[1:]:
        for v in basis[1:]:
            kmat = mmp(mmp(A2, [[u[0]], [u[1]]], 2), [v], 2)
            sol = [s for s in itertools.product(basis, repeat=2)
                   if addmp(mmp(A2, s, 2), mmp(s, B2, 2), 2, -1) == kmat]
            ck(len(sol) == 1, "sylvester_shear")
            shears += 1
    for n in range(3, 18):
        for r in range(n + 1):
            tau = (1 << (n - r)) - 2
            ck(tau == ((1 << (n - r)) - 1) - 1, "binary_tau")
            rat = F(abs(tau), (1 << n) - 2)
            ck(rat <= (F(1, 1 << r) if r < n else F(1, (1 << n) - 2)), "binary_tau")
    j_cnt = 0
    for n in range(3, 9):
        for k in range(1, n + 1):
            imgs = [(1 << i) ^ ((1 << (i - 1)) if 0 < i < k else 0) for i in range(n)]
            moved = [v ^ (1 << i) for i, v in enumerate(imgs)]
            r = rank2(moved)
            fvec = [0]
            for v in imgs:
                fvec += [w ^ v for w in fvec]
            trace = sum(v == fvec[v] for v in range(1, len(fvec))) - 1
            ck(trace == (1 << (n - r)) - 2 and r == k - 1, "jordan_trace")
            j_cnt += 1

    # Binary cycle index generating function verification up to degree 8.
    cap = 8
    out = [F(1)] + [F(0)] * cap
    for d in range(1, cap + 1):
        num = sum(all(polrem2(f, g) for e in range(1, d // 2 + 1) for g in range(2 ** e + 1, 2 ** (e + 1), 2))
                  for f in range(2 ** d + 1, 2 ** (d + 1), 2))
        local = [F(1)]
        Q = 2 ** d
        for k in range(1, cap // d + 1):
            local.append(local[-1] * F(Q ** (k - 1), Q ** k - 1))
        for _ in range(num):
            out = [sum(local[k] * out[j - d * k] for k in range(j // d + 1)) for j in range(cap + 1)]
        if d == 1:
            ck(out[3] == F(8, 21), "cycle_index_gf")
        if d == 2:
            ck(out[3] == F(5, 7), "cycle_index_gf")
        ck(out[:d + 1] == [F(1)] * (d + 1), "cycle_index_gf")

    print("arith B_n<=34 n=2..30, U5D 15 primes, PSp3 25/82944, D=1 pairs", d1_checked,
          "shears", shears, "Jordan", j_cnt, "GF0..8=1")


def sp2_pair(u, v, q):
    return (u[0] * v[1] - u[1] * v[0]) % q


def schur_checks():
    # Verify both the 336-case (+/-1 avoiding, nonzero (u, z)) subset and
    # the exhaustive 1044-case (all det(I-h) != 0, all (u, z)) Schur updates over F3.
    ck(sp2_pair((1, 0), (0, 1), 5) == 1 and sp2_pair((0, 1), (1, 0), 5) == 4, "schur_orient")
    I = [[1, 0], [0, 1]]
    J = [[0, 1], [2, 0]]
    q = 3
    tested_336 = barrier_24 = 0
    tested_1044 = barrier_all = 0
    for row in itertools.product(range(3), repeat=4):
        h = [list(row[:2]), list(row[2:])]
        if detp(h, 3) != 1:
            continue
        imh = addmp(I, h, 3, -1)
        det_imh = detp(imh, 3)
        if not det_imh:
            continue
        no_pm1 = bool(detp(addmp(I, h, 3, 1), 3))
        imh_inv = inv2p(imh, 3)
        for z in itertools.product(range(3), repeat=2):
            hz = [(h[0][0] * z[0] + h[0][1] * z[1]) % 3, (h[1][0] * z[0] + h[1][1] * z[1]) % 3]
            Z = ((imh_inv[0][0] * hz[0] + imh_inv[0][1] * hz[1]) % 3,
                 (imh_inv[1][0] * hz[0] + imh_inv[1][1] * hz[1]) % 3)
            zz = [[z[0]], [z[1]]]
            outer = mmp(mmp(zz, [list(z)], 3), J, 3)
            for b in (1, 2):
                hp = mmp(h, addmp(I, outer, 3, b), 3)
                D_det = detp(addmp(I, hp, 3, -1), 3) * pow(det_imh, -1, 3) % 3
                D = (1 - b * sp2_pair(z, Z, q)) % q
                ck(D == D_det, "schur_det")
                if not D:
                    continue
                invD = pow(D, -1, 3)
                for u in range(3):
                    L = u * invD % 3
                    w = (b * L * Z[0] % 3, b * L * Z[1] % 3)
                    L_chk = (u + sp2_pair(z, w, q)) % q
                    w_img = [(w[0] + b * L_chk * z[0]) % 3, (w[1] + b * L_chk * z[1]) % 3]
                    hw_img = ((h[0][0] * w_img[0] + h[0][1] * w_img[1]) % 3,
                              (h[1][0] * w_img[0] + h[1][1] * w_img[1]) % 3)
                    ck(L == L_chk and hw_img == w, "schur_L")
                    for a in (1, 2):
                        ap = (-a + b * u * u * invD) % 3
                        ck(ap == (-a + b * u * L_chk) % 3, "schur_ap")
                        if D == 1 and b == a:
                            ck(ap != a, "schur_barrier")
                            barrier_all += 1
                        tested_1044 += 1
                        if no_pm1 and (u or z != (0, 0)):
                            tested_336 += 1
                            if D == 1 and b == a:
                                barrier_24 += 1
    ck(tested_336 == 336 and barrier_24 == 24 and tested_1044 == 1044 and barrier_all > 0, "schur_counts")
    print("Schur F3 updates (no_pm1/all) and barriers", tested_336, barrier_24, tested_1044, barrier_all)


def cayley_sp():
    rows = 0
    for q in (3, 5, 7):
        J = [[0, 1], [q - 1, 0]]
        I = [[1, 0], [0, 1]]
        inv2 = pow(2, -1, q)
        vecs = list(itertools.product(range(q), repeat=2))[1:]
        for a, b, c in itertools.product(range(q), repeat=3):
            X = [[a, b], [c, -a % q]]
            if not detp(X, q) or not detp(addmp(I, X, q, 1), q):
                continue
            g = mmp(addmp(I, X, q, -1), inv2p(addmp(I, X, q, 1), q), q)
            Xi = inv2p(X, q)
            ng = mmp(addmp(I, Xi, q, -1), inv2p(addmp(I, Xi, q, 1), q), q)
            ck(ng == [[-z % q for z in y] for y in g], "cayley_sp_minus")
            for v in vecs:
                vr = [list(v)]
                vc = [[v[0]], [v[1]]]
                outer = mmp(mmp(vc, vr, q), J, q)
                for h in (1, 2):
                    gt = mmp(g, addmp(I, outer, q, h), q)
                    for sign, Z in ((-1, Xi), (1, X)):
                        val = mmp(mmp(mmp(vr, J, q), Z, q), vc, q)[0][0]
                        lhs = detp(addmp(I, gt, q, sign), q)
                        rhs = detp(addmp(I, g, q, sign), q) * (1 - h * inv2 * val) % q
                        ck(lhs == rhs, "cayley_sp_det")
                    rows += 1
    ck(rows == 26304, "cayley_sp_count")
    print("Cayley symplectic signed pairs", rows)


def bits(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length() - 1
        mask ^= b


def independent_bits(weights, graph):
    mask = sum(1 << i for i, row in enumerate(graph) if not row & (1 << i))
    memo = {0: 0}

    def solve(m):
        if m not in memo:
            v = max(bits(m), key=lambda i: bin(graph[i] & m).count("1"))
            a = m ^ (1 << v)
            take = weights[v] + solve(a & ~graph[v])
            memo[m] = max(take, solve(a)) if graph[v] & a else take
        return memo[m]

    return solve(mask)


def quotient_ind(weights, graph, inv):
    reps = sorted(set(min(i, j) for i, j in enumerate(inv)))
    f_q = [reps.index(min(i, j)) for i, j in enumerate(inv)]
    w_q = [0] * len(reps)
    g_q = [0] * len(reps)
    for i, x in enumerate(weights):
        w_q[f_q[i]] += x
        for j in bits(graph[i]):
            g_q[f_q[i]] |= 1 << f_q[j]
    ck(min(w_q) > 0 and sum(w_q) == sum(weights), "inv_orbit_mass")
    return independent_bits(w_q, g_q)


def sp_direct(q, k):
    vs = list(itertools.product(range(q), repeat=k))
    rank = {x: i for i, x in enumerate(vs)}
    one = tuple(rank[tuple(int(i == j) for i in range(k))] for j in range(k))
    neg = [rank[tuple(-t % q for t in v)] for v in vs]
    add = [[rank[tuple((a + b) % q for a, b in zip(v, w))] for w in vs] for v in vs]
    multiples = [[0] * len(vs), list(range(len(vs)))]
    for j in range(2, q):
        multiples.append([add[v][multiples[-1][v]] for v in range(len(vs))])

    def images(cols):
        t = [0]
        for v in cols:
            t = [add[b][multiples[a][v]] for b in t for a in range(q)]
        return t

    def pair(u, v):
        h = k // 2
        return sum(u[i] * v[i + h] - u[i + h] * v[i] for i in range(h)) % q

    def tran(v, a):
        return tuple(add[j][multiples[a * pair(vs[v], vs[j]) % q][v]] for j in one)

    def mul(a, b):
        return tuple(a[j] for j in b)

    def negm(x):
        return tuple(neg[j] for j in x)

    def sympinv(cols):
        h = k // 2
        rows = list(zip(*(vs[v] for v in cols)))
        return tuple(rank[tuple((rows[(j + h) % k][(i + h) % k] * (1 if (i < h) == (j < h) else -1)) % q
                                for i in range(k))] for j in range(k))

    seeds = [v for v in range(1, len(vs)) if vs[v].count(1) in (1, 2) and set(vs[v]) <= {0, 1}]
    gs = [tran(v, 1) for v in seeds]
    ia = [images(g) for g in gs]
    ig = [sympinv(g) for g in gs]
    ck(all(mul(t, u) == one for t, u in zip(ia, ig)), "sp_inverse")
    group = [one]
    seen = {one}
    for x in group:
        for m in ia:
            y = mul(m, x)
            if y not in seen:
                seen.add(y)
                group.append(y)
    ord_sp = q ** ((k // 2) ** 2) * math.prod(q ** (2 * i) - 1 for i in range(1, 1 + k // 2))
    ck(len(group) == ord_sp, "sp_order")

    def quotient_rep(x):
        return min(x, negm(x))

    groupq = [x for x in group if x == quotient_rep(x)]
    ck(2 * len(groupq) == ord_sp, "sp_quotient")
    nc = {}
    classes = []
    for x in groupq:
        if x in nc:
            continue
        c = [x]
        j = len(classes)
        nc[x] = j
        for y in c:
            t = images(y)
            for a, b in zip(ia, ig):
                z = quotient_rep(mul(a, mul(t, b)))
                if z not in nc:
                    nc[z] = j
                    c.append(z)
        classes.append(c)
    w = [len(c) for c in classes]
    inv = [nc[quotient_rep(sympinv(c[0]))] for c in classes]
    members = [(nc[x], sympinv(x)) for x in groupq]
    full, closed = [], []
    for c in classes:
        target = images(c[0])
        g = [0] * len(w)
        for a, y in members:
            b = nc[quotient_rep(mul(target, y))]
            g[a] |= 1 << b
            g[b] |= 1 << a
        full.append(independent_bits(w, g))
        closed.append(quotient_ind(w, g, inv))
    idc = nc[quotient_rep(one)]
    ext = (max(x for i, x in enumerate(full) if i != idc),
           max(x for i, x in enumerate(closed) if i != idc))
    ck(ext == ((13, 13) if k == 2 else (3725, 3725)), "sp_extrema")
    print("Sp/PSp direct", q, k, ord_sp, sum(w), len(w), "matrix extrema", *ext)

    if k == 4:
        # 1) Hyperbolic cyclic class H = A (+) A^(-T) of size 6480 squares to all 51840 elements.
        H = tuple(rank[v] for v in [(0, 1, 0, 0), (1, 1, 0, 0), (0, 0, 2, 1), (0, 0, 1, 0)])
        cls = {H}
        todo = [H]
        for x in todo:
            t = images(x)
            for a, b in zip(ia, ig):
                y = mul(a, mul(t, b))
                if y not in cls:
                    cls.add(y)
                    todo.append(y)
        ck(len(cls) == 6480, "sp4_hyperbolic_size")
        hi = images(H)
        covered = {mul(hi, x) for x in todo}
        orbit = sorted(covered)
        for x in orbit:
            t = images(x)
            for a, b in zip(ia, ig):
                y = mul(a, mul(t, b))
                if y not in covered:
                    covered.add(y)
                    orbit.append(y)
        ck(len(covered) == ord_sp and seen - {one, negm(one)} <= covered, "sp4_hyperbolic_square")

        # 2) Direct n = 2 counterexample S = S_+ U (-S_+) of size 80: all 6400 products omit +/-T^+.
        t_plus = tran(rank[(1, 0, 0, 0)], 1)
        t_orb = {t_plus}
        t_todo = [t_plus]
        for x in t_todo:
            t = images(x)
            for a, b in zip(ia, ig):
                y = mul(a, mul(t, b))
                if y not in t_orb:
                    t_orb.add(y)
                    t_todo.append(y)
        ck(len(t_orb) == 40, "sp4_trans_size")
        s_set = t_orb | {negm(x) for x in t_orb}
        ck(len(s_set) == 80, "sp4_s80_size")
        s_imgs = [images(x) for x in s_set]
        ck(all(mul(xi, y) not in s_set for xi in s_imgs for y in s_set), "sp4_s80_avoid")
        print("Sp4(3) H class/square", len(cls), len(covered), "n=2 counterexample |S|/prods", len(s_set), 6400)


def extract(atlas, n):
    # Parse numerical character-table records from CTblLib 1.3.4 ctoline5.tbl.
    block = atlas.split('MOT("L%d(2)",' % n, 1)[1].split(']);', 1)[0].replace(' ', '').replace('\n', '')
    z = re.search(r'\],\[([\d,]+)\],\[,\[', block)
    rr = re.search(r'\]\],(\[\[1,1,.*?\]\]),\[\(', block)
    ck(z and rr, "table_layout")
    rows = rr.group(1)
    rows = re.sub(r'\[GALOIS,\[(\d+),(\d+)\]\]', r'[@\1:\2]', rows)
    return [list(map(int, z.group(1).split(','))), re.findall(r'\[([^\[\]]+)\]', rows)]


def atlasdata():
    if '--source' in sys.argv:
        raw = Path(sys.argv[sys.argv.index('--source') + 1]).read_bytes()
        ck(hashlib.sha256(raw).hexdigest() ==
           'd8645054fc7b255254be683c8a50dcc88d73a7b1bcbb9f6db2aca4b7dc604009',
           "source_digest")
        return [extract(raw.decode('latin-1'), n) for n in (5, 6)]
    return json.loads(zlib.decompress(base64.b64decode(FACTS)))


def factors(x):
    p, out = 2, []
    while p * p <= x:
        if x % p == 0:
            out.append(p)
            while x % p == 0:
                x //= p
        p += 1
    return out + ([x] if x > 1 else [])


def tfield(data, p, e):
    cent, lines = data
    orders = {int(n) for n in re.findall(r'E\((\d+)\)', ';'.join(lines))}
    L = math.lcm(*orders)
    ck((p - 1) % L == 0 and p > cent[0] and factors(p) == [p], "splitting_prime")
    for j in itertools.count(2):
        root = pow(j, (p - 1) // L, p)
        if all(pow(root, L // v, p) != 1 for v in factors(L)):
            break

    @functools.lru_cache(None)
    def val(expr, a):
        acc = 0
        for term in re.findall(r'[+-]?[^+-]+', expr):
            m = re.fullmatch(r'([+-]?)(?:(\d+)\*)?E\((\d+)\)(?:\^(\d+))?', term)
            if not m:
                acc += int(term)
            else:
                s, c, k, v = m.groups()
                ex = (a * int(v or 1) * (L // int(k))) % L
                acc += (-1 if s == '-' else 1) * int(c or 1) * pow(root, ex, p)
        return acc % p

    tab = []
    for line in lines:
        a = e
        if line.startswith('@'):
            idx, b = map(int, line[1:].split(':'))
            line = lines[idx - 1]
            a *= b
        tab.append([val(expr, a) for expr in line.split(',')])
    ck(len(tab) == len(cent) and all(len(row) == len(cent) for row in tab), "char_shape")
    return tab


def atlas(n, data, p):
    cent, _ = data
    order, k = cent[0], len(cent)
    sizes = [order // x for x in cent]
    chars, bars = tfield(data, p, 1), tfield(data, p, -1)
    ck(sum(sizes) == order and sum(row[0] ** 2 for row in chars) == order, "atlas_order")
    for i, v in enumerate(chars):
        for j, w in enumerate(bars):
            t = sum(s * a * b for s, a, b in zip(sizes, v, w)) % p
            ck(t == (order if i == j else 0), "orthogonality")
    pair = list(zip(*chars))
    di = [pow(x[0], -1, p) for x in chars]
    scaled = [[a * pow(order, -1, p) * d % p for a, d in zip(x, di)] for x in zip(*bars)]
    hf = hashlib.sha256()
    best, targets, opts, minima = 0, [], [], []
    for h in range(k):
        weighted = [[u * v % p for u, v in zip(x, scaled[h])] for x in pair]
        T = [[0] * k for _ in range(k)]
        for i in range(k):
            for j in range(i, k):
                r = sum(map(operator.mul, weighted[i], pair[j])) * sizes[i] * sizes[j] % p
                ck(r <= min(sizes[i], sizes[j]), "frobenius_bound")
                T[i][j] = T[j][i] = r
        ck(list(map(sum, T)) == sizes, "frobenius_rowsum")
        for row in T:
            hf.update(struct.pack('<%dI' % k, *row))
        if n == 5:
            der = [i for i, u in enumerate(chars[1]) if u == p - 1]
            ck(len(der) == 8 and sum(sizes[i] for i in der) == 2887680, "der5")
            minima.append(sum(T[i][j] for i in der for j in der))
        if h:
            w, wit = opt(T, sizes)
            opts.append(w)
            if w > best:
                best, targets = w, [(h, wit)]
            elif w == best:
                targets.append((h, wit))
        if h == 1 and n == 6:
            witness = (0, 4, 19, 20, 26)
            ck(all(T[i][j] == 0 for i in witness for j in witness), "atlas_witness6")
    if n == 5:
        perm = (0, 2, 9, 7, 6, 5, 10, 8, 13, 14, 17, 18, 11, 12, 15, 16,
                4, 3, 19, 20, 21, 22, 23, 25, 24, 26, 1)
        seq = [opts[i - 1] for i in perm[1:]]
        ck(seq == [1, 466, 466, 466, 1, 466, 466, 466, 466] + [6976] * 6 + [466, 1] + [52856] * 8 + [1],
           "target_spectrum")
        ck(min(minima) == 807168 and F(best, order) == F(6607, 1249920), "alpha5")
    else:
        ck(F(best, order) == F(7367077, 447971328) and [h for h, _ in targets] == [1], "alpha6")
        ck(hf.hexdigest() == '1884edcaa1bbe6cdfae04c7cdc8367c1d0364e31d6bcdbcc5f57fab2fda5aee8', "tensor6")
    print("ATLAS1.3.4 n,p,tensor_sha,max,witnesses", n, p, hf.hexdigest(), best, targets)
    return hf.hexdigest()


ATLAS6_EXPECT = [
    (25, 22, 1),
    (1457, 1457, 1457),
    (52856, 52856, 1),
    (331518465, 331518465, 331518465),
    (13, 13, 0),
    (3725, 3725, 0),
]


def atlas6_graphs(c, inv, table, p):
    h = c[0]
    k = len(c)
    weight = [h // x for x in c]
    ck(is_prime(p) and h < p and sum(weight) == h, "atlas6_prime")
    ck(sorted(inv) == list(range(k)) and all(inv[inv[i]] == i for i in range(k)), "atlas6_inv")
    ck(sum(row[0] ** 2 for row in table) == h, "atlas6_deg")
    cols = list(zip(*table))
    graph = [[0] * k for _ in c]
    for i in range(k):
        for j in range(k):
            dot = sum(x * y for x, y in zip(cols[i], cols[inv[j]])) % p
            ck(dot == (c[i] if i == j else 0), "atlas6_orth")
    deg = [pow(row[0], -1, p) for row in table]
    ih = pow(h, -1, p)
    for i in range(k):
        for j in range(i + 1):
            scale = weight[i] * weight[j] * ih % p
            v = [x * y * z % p for x, y, z in zip(cols[i], cols[j], deg)]
            counts = [sum(x * y for x, y in zip(v, cols[inv[t]])) * scale % p for t in range(k)]
            if j == 0:
                ck(counts[i] == 1, "atlas6_ident")
            ck(max(counts) <= min(weight[i], weight[j]), "atlas6_bound")
            ck(sum(x * y for x, y in zip(counts, weight)) == weight[i] * weight[j], "atlas6_mass")
            ck(counts[0] == (weight[i] if j == inv[i] else 0), "atlas6_invcol")
            for t, num in enumerate(counts):
                if num:
                    graph[t][i] |= 1 << j
                    graph[t][j] |= 1 << i
    return weight, graph


def atlas6(indices=None):
    data = json.loads(zlib.decompress(base64.b85decode(ATLAS6_DATA)))
    for idx, (name, p, c, inv, a) in enumerate(data):
        if indices is not None and idx not in indices:
            continue
        n = idx + 3
        w, g = atlas6_graphs(c, inv, a, p)
        free = max(independent_bits(w, row) for row in g[1:])
        closed = [quotient_ind(w, row, inv) for row in g]
        ci = max(closed[1:])
        t = w.index(((1 << n) - 1) * ((1 << (n - 1)) - 1)) if n < 7 else 0
        triple = (free, ci, closed[t] if t else 0)
        ck(triple == ATLAS6_EXPECT[idx], "atlas6_extrema")
        if indices is None:
            print("ATLAS1.3.10", name, "order/classes", c[0], len(w), "max/inv/Tinv", *triple)


# Public numerical character-table entries only (CTblLib 1.3.4, L5(2) and L6(2)).
FACTS = (
    b'eNrlWluS5SgO3Ut9dWeaCMTLuL/yp1eRkb3/ZYyeGDA376OqeiZi0s4LxhhkSUhHwp+fnwf+xeK3ANmnDXIsG1eq32LFMtQt'
    b'BmzfAl1siU8oVIfEZ+a7QGecz6/t8wdsLxw/th/R0/AFD4//AQ+v//R7Hg6WJ44ASDPST6RuiQ/uDVQEOj3XbQjQKz1ogIxv'
    b'tm8ub3XLW6SKkz7Smy8c9I3jAAHw6X07th0nxwr1CNbdb+3Jc4zpeRRDLji7EuEvvafHJhaiZBzJhe/FyzTzlH//EeHPd/79'
    b'J2iZtKxaouy1kq1ntMpulUMrUcf8x/raDfBWsXGDdQWwW21cawlGVDAibEYwMsFmCI28qn1tuGJdbTRodCdk2sf+F2Qpdymi'
    b'FNoIxNlUkLOo4gfzFtkaNzBp/P3HTkzchYdYJG7i+XdhBRZFVM7RhZPeTntLGaXITrv7J4YetegDIr8DEU0KCVmphueJpkee'
    b'oeJVirNQfJQtVbI3rm7QaS10unyu3ssywiFKBl4DuH7IjkRZBmoDhhUE22oJDs+72A8A4/MoKMiokloCWCVaJWkfvQ5aJi3r'
    b'YvoPOFgNa6lIRkUzQlbEqTELRkpHyPo1DlyKGfuIPcXCLGBYmrAVJ2kIR+9QiA/0pBNbTB3DG0taCpS1VpLeQHlrJVuljNbr'
    b'uYXQMSiIch/oxEqSd+ucQ+heqi+X/sKHJE/VLY1M7Z1O/9xob9Hh8MOkq+Qram/n4aK4s7/4Qnf5GTzkuvtjx/cBHwMcgRzh'
    b'nsgPFE+ut0LCeYpPlbrgT4re1y14WirkwXdUloD9D5T5XviffXxFRxLIk8dMfp1+APAm/6SD+IfOvqCKe1p2eGJfHKedOCCe'
    b'KeuJPfEU349j0ZiezwsUkJ7d+TIy+PmDFnXYDF6QZFBL5SIo0sDG0qQuAivSN5hOnHWuBXuuP/2NY6V8DSqQeYYOMWRxL0H9'
    b'd1JvvuMxaJcLTSdn29gIC2b0VoZiZFFGZQFUs8QYSvGdwikBUzhU1sMtjE7nYdpadGGDlYFaILirFYZ4oKayMSZaSCACzpxi'
    b'M+IVE5baahUuuROqwTTleawsww0BIkE78gUQKCOHqvgHXB1b5cNGz8r4IKMeJNwszX6Qzg2TNILN+zSx+WmQ0aHdyDwdX3oj'
    b'LAmYHEyYmCz/PSAeyPQ3xd2MYTxwlkSyQTGlbBg04/xR5REH8HkiheOtBwnJrrNVkNfib463HltEu04TuojSO1rvaN4p2kTR'
    b'Zog2g/rWODHlFT/1mwHTU8/94n7kgatgNago60S4+OB/L0IPWexagxbxlPwsRRPf1hTgKnkn+MEZ1HAmQ2tJ1pJdE6bWrCFY'
    b'32gtyVqya/hkWALPAN8ZDI0IKH3D6TAp/go0vSL1tYaudNnfPhiOehF2TAwG0cTgOkH0gKFFZE/AGFWtsFcclAW0AimC20ez'
    b'36Gj2arMkf49F5pyRnuPU0X6rYlSFaSKpJJ6ku1No1n2k0MMZ2jgFz70SsRtbuUDuRMDA1M8kSIXy2j1gnCKHBdNTz4iLF7c'
    b'HPwEM+4S0btQgos7g8lE0E7uSHS15PDRneEb9t8SzuQS5mgCEHFVDORBowr0ocigg4TG19DCFFaixEmccRwl64ZclgSugcpA'
    b'lNuRT0mIQIoKR3y7V3DoVGIOttz8ZC/PtXKI8BT/+McOImiXRANn2FBx1I0GzThY2mHQKIZHU4Kpmd6hq3jk+CIt7vArYnpt'
    b'2sUQ7mYId7Pvu9m53QzcPho4pjx2Ufor4SE/PnmLFpieLuBq+W+x4b/oZOGQMPd5hfhJIXTq86IMXoU0XWqgxD/ll5MlVFLe'
    b'kMoQtSEGbYm7VlLSSqYUIFe0gbOE/HSxp8Ee8tqSs1UOrWDUyJX3iYLgJlJSsYnbYHYLSbGalpwK5Yr1gd3GsVvJqMv2BkZL'
    b'40dor2/kxDaM8SHZ22YbOMfNqLDJ4/tEBdj7B3utCG6m6+BUDPwVQSvQKlErwSqUSD0ordFyNkGSU6CXdiRJ5ljYKlEKjHm3'
    b'5pom1zBEd4+gBwAotHIoUZLodLa2kuR0zF6ew1RZWfVtDlvq28OBS32bQ5dqz9S3nwpfTrANbRk+YoFeWea/PY395Cy/oScr'
    b'r4Q6EDJF1snz9lA2/aJsBGJPTq9fcBFUOhsQvcCGW8jgLrzjUNvTCuKkIGMW8JnzSJ6zAE7hOCNyQpiDg5gxOWxwO5V8KzFw'
    b'pajslKxKwDmIhOEfQr1AabRdAR37d0G1kdY5WDq5m8v21yaovl7Yd9MjTFOI2K1Sfq2jaFeqoBFUtjlddk7wKEHfY80ri5wk'
    b'U3H2iUcgGw8wI92TQ9OtX7AVAb96P0NHe7fRrBLf22hc0cugZXq/sTnSR6Ux8SbJLOGeob2IQRchLJ3GsLv7v8vPX7/dNHC0'
    b'KEdrraSklTyzo39JCE9hmIVESfh2JqdlHYRlYKjR0LjM1iFbl1asgfcZKqcd0NYF2V1omQfXctOSLnewTCPYEp5W8SJCu7OM'
    b'a8UAuh6Fv5UQ88th4zCCS+cZlqnTW6nUdfr1dqYcjpo0QnDokFooGDhejcsY8KF3vREQ/b9/MTAvnAT6+QBWdi2jltbO2Dhk'
    b'ILxLm6oHpTpMYSTnwbsbl4yMxLKGHV1Ll1otWiW7m4AzXgDnFTzOgPOYcOYK2M7L7HEI1sFBN6Q/v4Fq7/1I6W4g+QiK+kjy'
    b'qUfYI+WgAiWgIq1YSkGFwhkqaBuFzvb8FGG7NJsXQ3YD1Luk7x7LvSxoQqOn+04jRZY3ucgjTBhuSJGIK7EaOpNWjWc1tb6t'
    b'LbRaarVK4/8ud78SXPa81MIReMup8CdpJdoOhANx/YdAgHkT4vUcSS9F+JeSJK+Of2VaYG2PIFuZasnIw+eypTlJ338SUenU'
    b'/fBF/nWxEX7dd/3mo7VAny9oXwUddaXHGoPrAavP4eZt55Xb7FPUq7xAjJQ4RwtAQ3FiwGtqoMoXHn1m4PVtrSzP5HlXy1oe'
    b'2dWyvueulrVkq5RLBOHgmS/WLgx+XB/vR40fuYhOFvraBTxLPhfGU4EXsOMrUULFVblPxS/s/ghqXgsdhSBHe+u075XFGSQJ'
    b'XXl7vW2u8/Z+vp3pl3B2XC3haX+QoOjS4IRZla+yCrd0M/FWVxoQdg/Noduw+Pbrg7th/4+vr6//AP7ZnDA='
)

# Public numerical character-table entries only (CTblLib 1.3.10: L3(2), A8, L5(2), L6(2), A5, U4(2)).
ATLAS6_DATA = (
    b"c-rM$%d+Gs4*i!}%|x(3yjjk^x4o*U|No7Vu+vBw**I_BnW(PH?AuNogLIIDBpyG1{`kxP%l-R@abUN9u9}~aiYdmMV6w@-%uj2;"
    b"IQ$(=z+XSX93TAY*}KJ1(NwJuHiu9R1Y1+AF6KHd%AT{=uxP>tEq?e5>>5jC@eGElEtV+5`>nxWzwpVA|CG*h31EIY3kjcBXKFG~"
    b"@Dl4xhyp|d&Ll#jT}OsTKt$+CF~}*_jrTp49xxg|g7y+@s|ds$Xx#HVcKFS%u|5cf022jHRgBeLRp>0zMC_ekf`Qhd1ij1(c<P$e"
    b"UK<!ZO4MHQ>}CGzTn)TlE*7wlWAq3_Ej2^*HoRY7uY*@j^%Yh_ZaoJQOk@a7xb3<Ujb{ZD0ek`Gi<k}85C!d$4}k?#AEHez2UBf|"
    b"p@x{!(^}Y@yuz)PNUC845@(LBf<kJwAatV)Op0H~XqK2e0W4fregL~!gTErPfq?c14MN3#KGAEDWPs!<Zo*)E!T+Nict;k&(GL^a"
    b"7cB-}qc+kvwx>jh@#9xBBDTE`&5ndtU2K*J;U(*2oNF~AbSOtC>G8(aTv{P-O*0%M8tG*)%*%B2Psin3uE~B8N2T%J>`oY31^&BK"
    b"aczbEom&E~MooAjV!vco2?=x8%<T@Z;w6hP+|`<tiqy>_ZxdD1<U<FxJFSINP4?98b<0DmD6maiM}}7_(yAWh2x2dpX*{Dcet}3B"
    b"2nO#{4bFxLCPT&-YA7@wXIC8*7if^hLAr!g0ycox1(L_7D9PwN_?i>=kCMd6VAOFk1bLkdPTogJQrLco-e)^*&h|s}K1<Rwp;6HL"
    b"EJ@FVMnR7T@x(~NL8>;Qn3*U=+RVC-=%u13oJ$+g0k9cxqp>`m`2IpQ7w=1Z^B!ruKGuvRjgiBtym<di8n?kY?X<x<SitEx<FE|T"
    b"G93zMAiC<r^co%*>Vy{N^v?0!i#!cHtAh~Syw@p65rk^-5sG{gKd9O02h7JPI4RzJTU<P6t%A~4K%_B%EabVRf{{WFx!C_%^Sn()"
    b"%DMTHm^P&?wC75hrO(BEtlACPjgzytRnf7Gys~H{kMY8pbBlh}nt%~09rdixP&TKR)AUk+0v@ro5nU)(l5>!(_ljq9VLCrY5u<_="
    b"H>c>rVls-*N~bV%(8T-SeQglkaHZ>S!~xcYp;2#wB78hddD^UWU@`oVO%|aW(mu{ya#*mIV?eM)o{2@C!C~*TR21r?MR$Na2Jg^k"
    b"AO|Z4a^sVwps+wdijxhLsIsK{9s^tS9mt$hsG3RLu{^d-!%G`tD40dT%8uekA1Q#PKL9yxe?lcWz^E4O14=2@g<mX-^&H<yLS;hS"
    b"zgRN)J;<fZNTC<$dy09tlI(jC0z-=g{VR%2G+IKDA+T>zaBNX<Zf)1ruxsrh8^{APjbU9j9v>ky7+VrjEmlYBG0a4(*Vslr(LAHg"
    b"irz$LFg}b(Q*Jz06U*CC_SZi&bU5=0)w`gy8*ab5hwuDpGBO9a-IXO|ePdaB`BXl0r}m#-YoD*w$*x8GjdvWy-^VW!F&>U@1yCXm"
    b"ou)gb3G1{06v53hP?}g;h`qB|*{Tu@m+)M`e+K|>(^aE+N>c8ct4=D@k~4cIYtPecSsGqv+&_|^bBBUxRihAQzQw16Vd9#BZz=pP"
    b"5w>yLbcBmd64ze*B6*Rh<YS21<U*%sj+!nfzz~89xp}B=lvc&=1{=s$mI03!TM>1qw2w-pOPW}^I*?nrCJq3*yN-X8{Z)uS<o%w&"
    b"xcL;X<XguPXmsH$?y2+vOP7rzcK%u{iYbR!+=<XxF`w``_)xxfzQ||tq&OjpWXZ-#9;~PpHnukqz?E7{@stTK8HEzv-AvamB}53d"
    b"GeGt}*HXvf2lkNq3WDM*pnWTpxOd5-rwm!<Z(euN^*sv1-J^vX9^L*Pa5<t3Xa*?9`8l{8Q3iA;K;ir5k-e|s(QQhD0LD8$Fo3HQ"
    b"*LFkN#ld}m5dv2xaF>v4wXO!58;a=M`<lq(KJam!w4kVHQ?ff=O27S747EO*8MbeRi(|x~V-RuVbhz%MzzXD^36^Frrf~VtnG6*u"
    b"zBtgrp&&&HQW#d&pPZ{K-N|8$%$nVH(w&{VQD;Z>JTi<Eg5TqxhlmkZ&J_6J-x4TJt4y+zbj6ixno$qSzK0!LVK=y>3w$n(na}-)"
    b"SW!^CYpEIhmcWpRicNQe)Wm&xLi4aDy$D)Z;_7ld_Xc;|^`;C)ZuyNsQTRUax1{u?v^n?ix_(h^*Cl`OjmB&nnh;YcT3~PS$P{SE"
    b"zzz#;{@j7^#Bak&Y$~*AbxF&J3_O<Ir>Ma+92B@5BA&qHFy%jn-11YRtTVzzL6(LnjFA*CTw<<DtE#Ii&=AeqwGTm&Qzz25=^3H$"
    b"yWcn59e-(#-xkMPrPI$t^t_hM@$?_!sCO=`vBs@K(}@7JBF-tJ^J*<A#*9Nh5&Wf59V;%*6?BPdSc06Bt)Z$sf5`3sR@gXJ48m2|"
    b"mV8GB6-Q8m?L!Xz_v+6Baq9}TCS+?d<x#v^Ujx#R(A<UKip>D%O4^8Ccy^SyMz=5dkP9M&&4rAC9tG33dTh#OAHN-~2U6D2T9U2B"
    b"Ao1w7jt~cqLBxP#2yx{8AlaIW%Ojclb7V^qmq#-9=g8J01EomZpCen343r{qgceOA_nCgSKw}Fj5+9X=h%m0Ek+y6zOmcyC8c8cL"
    b"h%&wLeYpl&3DNJlysfDYBFEZV<WTry)vTZNCoRZ0`V;gl^+gKIe=YrVQD9L;l^P!1{w%s2QiimeroKn_-CXEJfkl;m8&Y<=%`8PW"
    b"h2*vc5b;=|#Zw7w`;x!NV^E2*lvmROWv7I<Z)AnqREH(&)Rwo1pdV}$6ZTe2s_|%FiTzs|l~Q4In}44+g{k3(MYeBp0FCvOdka8o"
    b"clfMN6A2p6lF9m{s|ee)^j;ALeki5z0>(Z}s!mg2?@Xm`xOial;3)0g;m8^!`qB#oAzkD@R|tl;LAcI^-3mg_eU;I{Sr-lYo}Y^M"
    b"y%=b3K?>eRS1rvi##AHt7+NFq2O?H`-43jD`G*6>L1GYr_CThmI!X+@=PGrH)3uU;I&{FI+h-?>Ej}Sm3q^i&biN`x3q?kBO6e>>"
    b"@f19CXc$bTEzHzr9rP4^7})HK>UOKUI0G}L;O}hx>MRCZ^+GvK<82Xhx^1$qt#Un0>uP>V)#fDzXx!zbSY24cGXv(q&{PU-i>FQU"
    b"!n-C9O-#|q4paOw^?JJ8Nb88zMND5?B}khq#)QMGZ$qC_abV(-L#-y0*5``$AgWfV!P0JIjE8KfJ}2@O3#xQZInvfPmkRcEqH9#q"
    b"h@n%Wy$4htU2TZJ39p<%&bQ#N^Ue6<Z2u;_&O7R1cmF0bJnyK7-Tk}t>m$Wf`ujKG^_gNS{XJ}Gj{w$iTTRoS-T!#mvZM_6(WLW2"
    b"nAf7S5|2e^k!VBGTyb<bM)3hjuPwDVysso}j>*r$CO`eh5+&b(gW#P(!gyzpj5uhCEXF*;<YPEw&z8yr=9eSI%ok-#$wVf}?nicv"
    b"D@e8lQ(nz_WYq^d5@Yi<{SOvat*x$DM<981MZboCwhZ9pi%t-@U1tMOkPe6xd{h)R>#{8}@P3vH_(!3`5aB?H!jA&~89LRm<%E#h"
    b"i8IL`i+B$_f}#d)2z&2W_+Cy%UTXt<U|RC6RlNTvnABOwHJH9KANkhWa1Yz=p*?NR^8z^<eF-w31qvsP@#1>iws^I8@vEB>VPP-U"
    b"#kn|+w&BXRMSdh@Q!Z`9-b4FmKFO+Cne%SCcjI5anDuj0u-?<!-vbLihhwvGfrHlO3yTl~E2azm<yMQ=R+kEWt4mo(-A?zjNNch-"
    b"dMh^PeoE*YKvFhXFkm=d&p=Xa$r?zS`*;shqOI{@X_-82r;|CU>3VQ7M-nLc3x;*{YYT|499r4ipPCxmSU&>4*tWP&nFK3Vl=Ic2"
    b"SgcI;AIg20abZETHa$2P<PW&K0f%6jbZ!e+N>J9uM^Sc0uh=spxS!>Uc}5!8a`Ernhx*3E@_yK9Waqom2@{FfrQ=-1VW#4c19@7j"
    b"-=|SRjW*{T(Cdj9s5{q=Mi>kBhx{GtHF4mk^_E}Lo|ob2!NK1_9#RXH;$K?QL?>HRbO|t^r2oJcI=Ug0cA{T)^rd4UQd{ZZ+Vnq#"
    b"d+uO-17dQD>+AH1Y_`(@;K?ZvjhRj^O*B{3vsjCztsj7aNI))XV1-IsNx^^9I?Q4V_+V`{9x6rwwCD>x&*HO3GmgZC1gN3K+I=td"
    b">kWYZ279@%5_Uo+r;U+(O(r9aQ_N{&B)1Kuoit7{qm7Zgod<lhnAusM7LvI3rf&)dae%0WJWy>VSN*!3L?ar>9Sg@G+7)w)))x9#"
    b"xz_krI&(%Ir-_q#khjvWDtUA1Q97}mu&Gv-Oxm3h*%?kSG!S#@xYt3RY`gPW7RE+kI8s(hL>^ALnn}feEV5(cA*V^NcofAlzD<>f"
    b"HVAL$vHCM5V(=7DY_0$+Zfi5?o}DGOQF6iF<7;-T@pgV}&MxH|EIDHs`=GMNn(WXen>0Q(7-PGt<n5&J_8D0-Ql6UF69k%$23~eM"
    b"Oe~aQ(euXPr2;zhNL@%%5$sL+PDxR33o?WS+1;fRDXe`)){K;e=Gkp9R<jnT^QT9B?VXm6PTQwCHXrA(TY;G~nUhe*xr=sLTbzX6"
    b"E^my{AU8~C0~d#$av(i_F|%0q&J+&ztZ$?pbQ{EVxU>S3DIPj95RUEFoI0yeU*>KoI&i=K3xfNpas"
)


def run(part):
    if part in ('all', 'unit'):
        unit()
    if part in ('all', 'gu'):
        gu()
    if part in ('all', 'gl', 'gl3', 'recip'):
        a = glsmall(3)
        if part in ('all', 'gl'):
            glsmall(4)
        if part in ('all', 'recip'):
            recip(a)
    if part in ('all', 'orth'):
        orth()
    if part in ('all', 'extra'):
        extra()
    if part in ('all', 'arith'):
        arith()
    if part in ('all', 'schur'):
        schur_checks()
    if part in ('all', 'cayley_sp'):
        cayley_sp()
    if part in ('all', 'sp2'):
        sp_direct(5, 2)
    if part in ('all', 'sp4'):
        sp_direct(3, 4)
    if part in ('all', 'atlas6'):
        atlas6()
    if part == 'atlas_small':
        atlas6({0, 1, 4})
    if part in ('all', 'ct5', 'ct6'):
        D = atlasdata()
        if part != 'ct6':
            atlas(5, D[0], 10005871)
        if part != 'ct5':
            h1 = atlas(6, D[1], 20158885531)
            h2 = atlas(6, D[1], 20159373781)
            ck(h1 == h2, "independent_moduli")


def check_hygiene(raw):
    lf = bytes([10])
    cr = bytes([13])
    ck(not raw.startswith(b"#!"), "no_shebang")
    ck(raw.isascii() and cr not in raw and raw.endswith(lf), "ascii_lf")
    ck(max(map(len, raw.splitlines())) <= 115, "line_width")
    banned = (
        bytes([102, 108, 111, 97, 116]),
        bytes([97, 115, 115, 101, 114, 116]),
        bytes([119, 114, 105, 116, 101, 95, 116, 101, 120, 116]),
    )
    for tok in banned:
        ck(tok not in raw, "banned_token")
    tree = ast.parse(raw.decode("ascii"), feature_version=(3, 9))
    allowed = (int, str, bytes, bool, type(None))
    for node in ast.walk(tree):
        ck(not isinstance(node, (ast.Assert, ast.Div)), "banned_ast")
        if isinstance(node, ast.Constant):
            ck(type(node.value) in allowed, "const_type")


MUTATIONS = [
    ('unit', 'den *= 1 - F', 'den *= 1 + F', 'local_partition'),
    ('unit', 'if h >= 2', 'if h >= 3', 'unit_small'),
    ('unit', '(t - exponent * j) % 3', '(t - exponent) % 3', 'fourier_sign'),
    ('unit', 'tri[k - j]', 'tri[k]', 'coset_deconvolution'),
    ('unit', 'det[k][0] - det[k][1]', 'det[k][0] + det[k][1]', 'fourier_sign'),
    ('unit', '(0 if k % 3 else bm)', '(bm if k % 3 else bm)', 'fourier_sign'),
    ('unit', '(r * (r + 1) // 2)', '(r * (r - 1) // 2)', 'fourier_sign'),
    ('unit', 'S[k] + 2 * A[k]', 'S[k] + A[k]', 'normalizer'),
    ('unit', 'F(2, 3 ** 10)', 'F(2, 3 ** 3)', 'unit_gap'),
    ('gu', 'z & 4', 'z & 8', 'gu_cosets'),
    ('gu', 'for t in (1, 2, 3)', 'for t in (1, 2)', 'gu_cosets'),
    ('gu', 'm(x, m(y, y))', 'm(x, y)', 'gu_cosets'),
    ('orth', 'detinv(plus(eye(4), g))[0]', 'detinv(g)[0]', 'calib_spinor'),
    ('orth', 'plus(I, X, -1)', 'plus(I, X, 1)', 'cayley_eigen'),
    ('orth', 'mm(B, Y)', 'Y', 'cayley_isom'),
    ('orth', '([[0, 1], [2, 0]], 1)', '([[0, 1], [2, 0]], 2)', 'calib_spinor'),
    ('orth', 'F(1, 27) ==', 'F(1, 9) ==', 'cayley_union'),
    ('extra', 's = signs[u] * Q % 3', 's = signs[u] % 3', 'orth4_order'),
    ('extra', 'trc[add(mul(a, a), mul(d, mul(b, b)), -1)]',
     'trc[add(mul(a, a), mul(1, mul(b, b)), -1)]', 'minus_type'),
    ('gl3', 'if T[i][i] == 0', 'if T[i][i] != 0', 'extreme_small'),
    ('gl3', 'if T[i][j] == 0', 'if T[i][j] != 0', 'extreme_small'),
    ('gl3', 'mul(inv[z], a)', 'mul(z, a)', 'tensor_small'),
    ('gl3', '(ident ^ 2) and', '(ident ^ 1) and', 'trans_base'),
    ('gl3', 'if labels[b_mat] == labels[rep]:', 'if labels[b_mat] != labels[rep]:', 'singer_self_square'),
    ('recip', '(b if dual else a)', '(b if dual else b)', 'dual3'),
    ('recip', 'set(G) - set(I + J)', 'set(G) - set(I)', 'union_sharp_m3'),
    ('recip', '2 * rank2(rows[pol', '1 * rank2(rows[pol', 'rank_two_blocks'),
    ('recip', '(8 ** 2 - 8)', '(8 ** 2 - 1)', 'global_ratio'),
    ('ct5', 'tfield(data, p, -1)', 'tfield(data, p, 1)', 'orthogonality'),
    ('ct5', '(a * int(v or 1)', '(int(v or 1)', 'orthogonality'),
    ('ct5', 'sizes[i] * sizes[j] % p', 'sizes[i] * sizes[i] % p', 'frobenius_bound|frobenius_rowsum'),
    ('arith', 'return F(1, 2 ** n) * frac_inv(denom)', 'return F(2, 2 ** n) * frac_inv(denom)', 'primary_mass'),
    ('arith', 'return exact[n] // n', 'return exact[n]', 'self_recip_count'),
    ('arith', 'ck(bound * bound * (n * n) * (2 ** n) <= 34 * 34',
     'ck(2 * bound * bound * (n * n) * (2 ** n) <= 34 * 34', 'bound_34'),
    ('arith', 'h = sum(q ** j for j in range(5))', 'h = sum(q ** j for j in range(4))', 'unitary_5d_norm'),
    ('arith', 'c_sz = (3 ** 4 - 1) // 2', 'c_sz = (3 ** 4 - 1) // 1', 'psp3_density'),
    ('arith', 'tau = (1 << (n - r)) - 2', 'tau = (1 << (n - r)) - 1', 'binary_tau'),
    ('arith', 'F(Q ** (k - 1), Q ** k - 1)', 'F(Q ** k, Q ** k - 1)', 'cycle_index_gf'),
    ('arith', 'u = (k + ki) * inv2 % q', 'u = (k - ki) * inv2 % q', 'd1_field_lift'),
    ('schur', 'return (u[0] * v[1] - u[1] * v[0]) % q',
     'return (u[0] * v[1] + u[1] * v[0]) % q', 'schur_orient'),
    ('schur', 'D = (1 - b * sp2_pair(z, Z, q)) % q', 'D = (1 + b * sp2_pair(z, Z, q)) % q', 'schur_det'),
    ('schur', 'ap = (-a + b * u * u * invD) % 3', 'ap = (a + b * u * u * invD) % 3', 'schur_ap'),
    ('schur', 'L_chk = (u + sp2_pair(z, w, q)) % q', 'L_chk = (u - sp2_pair(z, w, q)) % q', 'schur_L'),
    ('cayley_sp', '1 - h * inv2 * val', '1 + h * inv2 * val', 'cayley_sp_det'),
    ('sp2', '(1 if (i < h) == (j < h) else -1)', '(1 if (i < h) == (j < h) else 1)', 'sp_inverse'),
    ('sp2', 'return min(x, negm(x))', 'return x', 'sp_quotient'),
    ('atlas_small', 'w_q[f_q[i]] += x', 'w_q[f_q[i]] = x', 'inv_orbit_mass'),
    ('atlas_small', 'weights[v] + solve(a & ~graph[v])', 'weights[v] + solve(a)', 'atlas6_extrema'),
]


def mutants():
    src = Path(__file__).read_bytes()
    check_hygiene(src)
    head, trailing = src.decode('ascii').split('\nMUTATIONS = ', 1)
    with tempfile.TemporaryDirectory(prefix='larsen_s4_') as tmp:
        for i, (part, a, b, why) in enumerate(MUTATIONS, 1):
            ck(head.count(a) == 1 and a != b, "invalid_mutation_%d" % i)
            target = Path(tmp).joinpath('mut%02d.py' % i)
            mut_src = head.replace(a, b, 1) + '\nMUTATIONS = ' + trailing
            ast.parse(mut_src, feature_version=(3, 9))
            target.write_bytes(mut_src.encode('ascii'))
            wanted = ['FAIL ' + x for x in why.split('|')]
            for flags in ([], ['-O']):
                args = [sys.executable, '-B', '-S'] + flags + [os.fspath(target), '--part', part]
                ans = subprocess.run(args, capture_output=True, check=False, timeout=30)
                last = ans.stdout.decode('ascii').splitlines()[-1:]
                ck(ans.returncode == 1 and not ans.stderr and last and last[0] in wanted,
                   'mutant %d %s %s %s' % (i, flags, last, ans.stderr[:100]))
    print('killed physical semantic mutants', len(MUTATIONS), '/', len(MUTATIONS),
          'in both -B -S and -B -S -O modes')


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    args = sys.argv[1:]
    part = args[args.index('--part') + 1] if '--part' in args else 'all'
    do_mutate = (part == 'all') and ('--no-mutate' not in args)
    try:
        run(part)
        if do_mutate:
            mutants()
        print('PASS')
        return 0
    except ValueError as exc:
        print('FAIL', exc)
        return 1


if __name__ == '__main__':
    sys.exit(main())
