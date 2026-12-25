"""Exact algebraic verifier for ICM 2022 Larsen Section 4 classical group bounds.

Standalone Python 3.9+ standard-library certificate (offline, zero external
dependencies). Run without arguments to execute all verification modules and
30 physical temporary-file source-mutation tests in both -B -S and -B -S -O
modes. Pass --source <path/to/ctoline5.tbl> to verify character tables directly
from the unpacked CTblLib 1.3.4 distribution file.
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
    print("GL", n, len(group), len(reps), "maximum,witness,minD2", *best, mn)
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
    print("ATLAS n,p,tensor_sha,max,witnesses", n, p, hf.hexdigest(), best, targets)
    return hf.hexdigest()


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


def run(part):
    if part in ('all', 'unit'):
        unit()
    if part in ('all', 'gu'):
        gu()
    if part in ('all', 'gl', 'recip'):
        a = glsmall(3)
        if part != 'recip':
            glsmall(4)
        if part != 'gl':
            recip(a)
    if part in ('all', 'orth'):
        orth()
    if part in ('all', 'extra'):
        extra()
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
    ('gl', 'if T[i][i] == 0', 'if T[i][i] != 0', 'extreme_small'),
    ('gl', 'if T[i][j] == 0', 'if T[i][j] != 0', 'extreme_small'),
    ('gl', 'mul(inv[z], a)', 'mul(z, a)', 'tensor_small'),
    ('recip', '(b if dual else a)', '(b if dual else b)', 'dual3'),
    ('recip', 'set(G) - set(I + J)', 'set(G) - set(I)', 'union_sharp_m3'),
    ('recip', '2 * rank2(rows[pol', '1 * rank2(rows[pol', 'rank_two_blocks'),
    ('recip', '(8 ** 2 - 8)', '(8 ** 2 - 1)', 'global_ratio'),
    ('extra', 's = signs[u] * Q % 3', 's = signs[u] % 3', 'orth4_order'),
    ('extra', 'trc[add(mul(a, a), mul(d, mul(b, b)), -1)]',
     'trc[add(mul(a, a), mul(1, mul(b, b)), -1)]', 'minus_type'),
    ('gl', '(ident ^ 2) and', '(ident ^ 1) and', 'trans_base'),
    ('ct5', 'tfield(data, p, -1)', 'tfield(data, p, 1)', 'orthogonality'),
    ('ct5', '(a * int(v or 1)', '(int(v or 1)', 'orthogonality'),
    ('ct5', 'sizes[i] * sizes[j] % p', 'sizes[i] * sizes[i] % p', 'frobenius_bound|frobenius_rowsum'),
]


def mutants():
    src = Path(__file__).read_bytes()
    check_hygiene(src)
    head, trailing = src.decode('ascii').split('\nMUTATIONS = ', 1)
    with tempfile.TemporaryDirectory(prefix='larsen_s4_') as tmp:
        for i, (part, a, b, why) in enumerate(MUTATIONS, 1):
            ck(head.count(a) == 1 and a != b, "invalid_mutation")
            target = Path(tmp).joinpath('mut%02d.py' % i)
            target.write_bytes((head.replace(a, b, 1) + '\nMUTATIONS = ' + trailing).encode('ascii'))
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
    part = sys.argv[sys.argv.index('--part') + 1] if '--part' in sys.argv else 'all'
    try:
        run(part)
        if part == 'all':
            mutants()
        print('PASS')
        return 0
    except ValueError as exc:
        print('FAIL', exc)
        return 1


if __name__ == '__main__':
    sys.exit(main())
