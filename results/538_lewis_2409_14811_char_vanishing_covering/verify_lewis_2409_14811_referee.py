"""Independent finite group checks; zero-based class indices, identity first."""

import ast
import itertools as it
import math
import random
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def ck(test, tag):
    if not test:
        raise ValueError("check: " + tag)


def pop(x):
    return bin(x).count("1")


def unit(i):
    return 1 << i


def binary():
    pairs = list(it.combinations(range(4), 2))
    c = [[sum(unit(k) * ((v >> i) & (w >> j) & 1) for k, (i, j) in enumerate(pairs))
          for w in range(16)] for v in range(16)]

    def mul(x, y):
        return x ^ y ^ (c[x % 16][y % 16] << 4)

    def inv(x):
        return x ^ (c[x % 16][x % 16] << 4)

    for v, w, u in it.product(range(16), repeat=3):
        ck(c[v][w] ^ c[v ^ w][u] == c[w][u] ^ c[v][w ^ u], "binary cocycle")
    classes = set()
    for x in range(1024):
        ck(mul(x, inv(x)) == 0 == mul(inv(x), x), "inverse")
        orbit = frozenset(mul(inv(t), mul(x, t)) for t in range(16))
        classes.add(orbit)
        ck(len(orbit) == (1 if x % 16 == 0 else 8), "orbit")
        ck(len({mul(x, y) for y in range(1024)}) == 1024, "latin")
    ck(len(classes) == 184, "classes")
    incidence = [0] * 1024
    deg = Counter()
    for label in range(1, 64):
        def lam(z):
            return pop(z & label) % 2

        def form(v, w):
            return lam(c[v][w] ^ c[w][v])

        rad = {v for v in range(16) if not any(form(v, w) for w in range(16))}
        # Construct a linear character on the preimage of a maximal isotropic subspace.
        phase = {0: 0}
        for v in range(1, 16):
            if v in phase or any(form(v, w) for w in phase):
                continue
            phase.update({w ^ v: (a + lam(c[v][v]) - 2 * lam(c[w][v])) % 4 for w, a in list(phase.items())})
        for v, w in it.product(phase, repeat=2):
            ck((phase[v ^ w] + 2 * lam(c[v][w]) - phase[v] - phase[w]) % 4 == 0, "extension")
        reps = []
        covered = set()
        for v in range(16):
            if v not in covered:
                reps.append(v)
                covered.update(v ^ w for w in phase)
        deg[len(reps)] += 1
        norm = 0
        for x in range(1024):
            coeff = [0, 0, 0, 0]
            for t in reps:
                y = mul(inv(t), mul(x, t))
                if y % 16 in phase:
                    coeff[(phase[y % 16] + 2 * lam(y >> 4)) % 4] += 1
            a, b = coeff[0] - coeff[2], coeff[1] - coeff[3]
            norm += a * a + b * b
            ck(bool(a or b) == (x % 16 in rad), "induced radical")
            if a or b:
                incidence[x] |= unit(label)
        ck(norm == 1024, "irreducible")
    ck(deg == {2: 35, 4: 28}, "binary ranks")
    ck(all(a & b for a in incidence for b in incidence), "all ordered pairs")
    ck(not incidence[1] & incidence[2] & incidence[4], "binary triple")
    print("binary: 1024 elements, 184 classes, 63 induced irreducibles, 1048576 ordered pairs")


def pack(digits, p):
    return sum(x * p ** i for i, x in enumerate(digits))


def vectors(p, d):
    return [tuple((v // p ** i) % p for i in range(d)) for v in range(p ** d)]


def projective(p, d):
    vs = vectors(p, d)
    pairs = list(it.combinations(range(d), 2))
    zz = vectors(p, len(pairs))
    ck(len(vs) * len(zz) == {(2, 5): 32768, (3, 4): 59049}[(p, d)], "exterior order")
    # Pack two summands with a carry-free guard digit; reduction to F_p is a lookup.
    base = 2 * p
    red = {}
    for row in it.product(range(2 * p - 1), repeat=len(pairs)):
        red[pack(row, base)] = pack([u % p for u in row], p)
    vvsum = [[pack([(a + b) % p for a, b in zip(v, w)], p) for w in vs] for v in vs]
    coc = [[pack([(v[i] * w[j]) % p for i, j in pairs], base) for w in vs] for v in vs]
    for u, v, w in it.product(range(len(vs)), repeat=3):
        lhs = red[coc[u][v] + coc[vvsum[u][v]][w]]
        rhs = red[coc[v][w] + coc[u][vvsum[v][w]]]
        ck(lhs == rhs, "all projected cocycle triples")
    # Powers and inverses in the complete central extension, with all possible lifts.
    exponent = 0
    for v in vs:
        vv = tuple(v[i] * v[j] % p for i, j in pairs)
        for s in zz:
            invz = tuple((a - b) % p for a, b in zip(vv, s))
            ck(all((a + b - c) % p == 0 for a, b, c in zip(s, invz, vv)), "exterior inverse")
            last = tuple((p * a + ((p * (p - 1)) // 2) * b) % p for a, b in zip(s, vv))
            exponent = max(exponent, p * p if any(last) else p)
    ck(exponent == (4 if p == 2 else 3), "exterior exponent")
    points = [v for v in vs if next((a for a in v if a), 0) == 1]
    radmask = [0] * len(vs)
    seen = set()
    q = 4 if p == 2 else 3
    step = q // p

    def dot(x, y):
        return sum(a * b for a, b in zip(x, y)) % p

    def qm(x, y):
        a, b, t = x
        c, e, u = y
        return (a + c) % p, (b + e) % p, (t + u + step * b * c) % q

    for f, g in it.combinations(points, 2):
        z = tuple((g[i] * f[j] - f[i] * g[j]) % p for i, j in pairs)
        norm = pow(next(x for x in z if x), -1, p)
        key = tuple(x * norm % p for x in z)
        if key in seen:
            continue
        flag = unit(len(seen))
        seen.add(key)
        gens = [(a, b, a * b if p == 2 else 0) for a, b in zip(f, g)]
        images = []
        for v in vs:
            x = (0, 0, 0)
            for i in reversed(range(d)):
                for unused in range(v[i]):
                    x = qm(x, gens[i])
            images.append(x)
            a, b, t = x
            # Exact trace of the shift and diagonal matrices, via cyclic cancellation.
            exps = [(t + step * b * j) % q for j in range(p)] if a == 0 else []
            if p == 2:
                nonzero = any(exps.count(j) != exps.count(j + 2) for j in (0, 1))
            else:
                nonzero = len({exps.count(j) for j in range(3)}) > 1
            ck(nonzero == (dot(f, v) == dot(g, v) == 0), "Schrodinger trace")
            if nonzero:
                radmask[pack(v, p)] |= flag
        for i, generator in enumerate(gens):
            for v, x in zip(vs, images):
                w = list(v)
                w[i] = (w[i] + 1) % p
                a, b, t = images[pack(w, p)]
                extra = sum(v[k] * z[n] for n, (k, j) in enumerate(pairs) if j == i)
                ck(qm(x, generator) == (a, b, (t + step * extra) % q), "quotient on generators")
        # The central coordinates supply only nonzero root-of-unity phase factors.
        freq = Counter(dot(s, z) for s in zz)
        ck(set(freq.values()) == {len(zz) // p} and len(freq) == p, "all central lifts")
    ck(len(seen) == {(3, 4): 130, (2, 5): 155}[(p, d)], "dual planes")
    ck(all(a & b for a in radmask for b in radmask), "rank two pairs")
    hits = sum(not (a & b & c) for a, b, c in it.product(radmask, repeat=3))
    expected = 0 if p == 2 else (81 - 1) * (81 - 3) * (81 - 9)
    ck(hits == expected, "independent triples")
    common = radmask[0]
    for i in range(d - 1):
        common &= radmask[p ** i]
    ck(not common, "basis cover")
    print("exterior p=%d d=%d: planes=%d projected triples=%d covers=%d" %
          (p, d, len(seen), len(vs) ** 3, hits))


def perm(cycles, n):
    r = list(range(n))
    for cyc in cycles:
        for a, b in zip(cyc, cyc[1:] + cyc[:1]):
            r[a - 1] = b - 1
    return tuple(r)


def permutation_table(gens):
    identity = tuple(range(len(gens[0])))
    group = [identity]
    idx = {identity: 0}

    def prod(a, b):
        return tuple(a[i] for i in b)

    for x in group:
        for y in gens:
            z = prod(x, y)
            if z not in idx:
                idx[z] = len(group)
                group.append(z)
    return [[idx[prod(x, y)] for y in group] for x in group]


def closure(rows, generators):
    out = [0]
    seen = {0}
    for x in out:
        for y in generators:
            z = rows[x][y]
            if z not in seen:
                seen.add(z)
                out.append(z)
    return seen


def derived(t, inv, sub):
    gens = []
    part = {0}
    for x in sorted(sub):
        for y in sorted(sub):
            k = t[t[inv[x]][inv[y]]][t[x][y]]
            if k not in part:
                gens.append(k)
                part = closure(t, gens)
    return part


def orbit_table(t):
    inv = [row.index(0) for row in t]
    ids = [-1] * len(t)
    classes = []
    for x in range(len(t)):
        if ids[x] < 0:
            cc = sorted({t[t[inv[s]][x]][s] for s in range(len(t))})
            for c in cc:
                ids[c] = len(classes)
            classes.append(cc)
    return inv, classes, ids


def multdata(t, cc, ci, der):
    lens = list(map(len, cc))
    cube = []
    uniform = []
    for i, a in enumerate(cc):
        mat = []
        for j, b in enumerate(cc):
            freq = Counter(t[x][y] for x in a for y in b)
            coset = {t[t[a[0]][b[0]]][s] for s in der}
            ck(set(freq) <= coset, "derived coset")
            flat = len(freq) == len(der) and len(set(freq.values())) == 1
            if i <= j:
                uniform.append(flat)
            coef = [freq[c[0]] for c in cc]
            ck(all(n == coef[ci[x]] for x, n in freq.items()), "class constants")
            ck(sum(x * y for x, y in zip(lens, coef)) == len(a) * len(b), "class mass")
            mat.append(coef)
        cube.append(mat)
    return cube, uniform


# Finite-field splitting is only a discovery method; final equalities use exact cyclotomic integers.
PRIME = 1009


def modinv(a):
    return pow(a % PRIME, -1, PRIME)


def nullvector(m):
    a = [r[:] for r in m]
    piv = []
    n = len(a)
    for j in range(n):
        k = next((i for i in range(len(piv), n) if a[i][j] % PRIME), None)
        if k is None:
            continue
        r = len(piv)
        a[r], a[k] = a[k], a[r]
        fac = modinv(a[r][j])
        a[r] = [v * fac % PRIME for v in a[r]]
        for i in range(n):
            if i != r and a[i][j]:
                c = a[i][j]
                a[i] = [(x - c * y) % PRIME for x, y in zip(a[i], a[r])]
        piv.append(j)
    if n - len(piv) != 1:
        return None
    free = next(j for j in range(n) if j not in piv)
    v = [0] * n
    v[free] = 1
    for i, j in enumerate(piv):
        v[j] = -a[i][free] % PRIME
    ck(v[0] != 0, "identity scalar")
    return [x * modinv(v[0]) % PRIME for x in v]


def eigenrows(cube):
    n = len(cube)
    rng = random.Random(4957)
    for unused in range(24):
        weights = [rng.randrange(PRIME) for i in range(n)]
        mat = [[sum(w * a[k] for w, a in zip(weights, b)) % PRIME for k in range(n)] for b in cube]
        b = [[int(i == j) for j in range(n)] for i in range(n)]
        cols = list(zip(*mat))
        cf = [1]
        # Faddeev-LeVerrier, in characteristic greater than n.
        for k in range(1, n + 1):
            b = [[sum(x * y for x, y in zip(row, col)) % PRIME for col in cols] for row in b]
            c = -sum(b[i][i] for i in range(n)) * modinv(k) % PRIME
            cf.append(c)
            for i in range(n):
                b[i][i] = (b[i][i] + c) % PRIME
        roots = []
        for v in range(PRIME):
            s = 0
            for c in cf:
                s = (s * v + c) % PRIME
            if not s:
                roots.append(v)
        if len(roots) == n:
            return [nullvector([[(x - v * int(i == j)) % PRIME for j, x in enumerate(row)]
                                for i, row in enumerate(mat)]) for v in roots]
    raise ValueError("not split")


# Q(zeta_24), modulus X^8 - X^4 + 1. zeta_8 maps to X^3.
def reduce24(a):
    a = list(a) + [0] * 8
    for k in reversed(range(8, len(a))):
        a[k - 4] += a[k]
        a[k - 8] -= a[k]
    return tuple(a[:8])


def rs(a):
    return (a,) + (0,) * 7


def rt(k):
    return reduce24([0] * (k % 24) + [1])


def times(a, b):
    c = [0] * 15
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                c[i + j] += x * y
    return reduce24(c)


def lin(ws, vals):
    return tuple(sum(w * x for w, x in zip(ws, co)) for co in zip(*vals))


def gale(a, k):
    return lin(a, [rt(j * k) for j in range(8)])


def powers(t, cc, ci):
    out = []
    for c in cc:
        a = [0]
        k = c[0]
        while k:
            a.append(ci[k])
            k = t[k][c[0]]
        out.append(a)
    return out


def lift(t, cc, ci, cube, inv):
    lens = list(map(len, cc))
    maps = powers(t, cc, ci)
    opposite = [ci[inv[c[0]]] for c in cc]
    z = next(i for i in range(2, PRIME) if pow(i, 24, PRIME) == 1
             and pow(i, 12, PRIME) != 1 and pow(i, 8, PRIME) != 1)
    rows = []
    for omega in eigenrows(cube):
        s = [x * modinv(n) % PRIME for x, n in zip(omega, lens)]
        norm = sum(n * x * s[k] for n, x, k in zip(lens, s, opposite))
        ds = [d for d in range(1, math.isqrt(len(t)) + 1) if (norm * d * d - len(t)) % PRIME == 0]
        ck(len(ds) == 1, "unique degree")
        d = ds[0]
        row = []
        for power in maps:
            n = len(power)
            ck(24 % n == 0, "exponent")
            val = [d * s[i] % PRIME for i in power]
            ms = []
            for j in range(n):
                a = sum(x * pow(z, (-j * k * (24 // n)) % 24, PRIME) for k, x in enumerate(val))
                ms.append(a * modinv(n) % PRIME)
            ck(sum(ms) == d, "multiplicities")
            chi = lin(ms, [rt(j * (24 // n)) for j in range(n)])
            ck(gale(chi, 17) == chi, "octic field")
            row.append(chi)
        ck(row[0] == rs(d), "positive degree")
        rows.append(tuple(row))
    return sorted(rows)


def certify(rows, cc, cube):
    n = len(cc)
    lens = list(map(len, cc))
    size = sum(lens)
    conj = [[gale(x, -1) for x in row] for row in rows]
    ck(len(set(rows)) == n, "completeness")
    for i, j in it.product(range(n), repeat=2):
        terms = [times(x, y) for x, y in zip(rows[i], conj[j])]
        ck(lin(lens, terms) == rs(size * int(i == j)), "row orthogonality")
        terms = [times(r[i], s[j]) for r, s in zip(rows, conj)]
        ck(lin([1] * n, terms) == rs((size // lens[i]) * int(i == j)), "column orthogonality")
        for row in rows:
            d = row[0][0]
            left = times(row[i], row[j])
            right = lin([d * a * b for a, b in zip(cube[i][j], lens)], row)
            ck(tuple(lens[i] * lens[j] * x for x in left) == right, "central character")


def cover_data(rows, uniform):
    n = len(rows)
    bycol = [{i for i, r in enumerate(rows) if r[0][0] > 1 and r[j] != rs(0)} for j in range(n)]
    pairs = list(it.combinations_with_replacement(range(n), 2))
    ck(len(pairs) == 231 and not any(uniform), "convolution pairs")
    ck([not (bycol[i] & bycol[j]) for i, j in pairs] == uniform, "two methods")
    triple = next((s for s in it.combinations(range(n), 3) if not set.intersection(*(bycol[j] for j in s))), None)
    ck(triple is not None, "three-column cover")
    families = [[i for i, r in enumerate(rows) if r[0] == rs(d)] for d in (4, 3, 2)]
    acceptable = {0, 3, 11, 19, 25, 26, 4}
    found = None
    for a, c, b in it.product(it.combinations(families[0], 2), families[1], it.combinations(families[2], 2)):
        seq = a + (c,) + b
        masks = {sum(unit(k) for k, i in enumerate(seq) if i not in active) for active in bycol}
        if masks == acceptable:
            found = seq
            break
    ck(found is not None, "five rows")
    nonlinear = [i for i, r in enumerate(rows) if r[0][0] > 1]
    survivors = {sum(unit(x) for x in bycol[i] & bycol[j]) for i, j in pairs}
    counts = []
    for length in range(1, 6):
        total = 0
        for seq in it.combinations(nonlinear, length):
            mask = sum(unit(i) for i in seq)
            total += all(mask & live for live in survivors)
        counts.append(total)
    ck(counts == [0, 0, 0, 0, 48], "minimum row obstruction")
    return triple, found


def check384(gens, name):
    t = permutation_table(gens)
    ck(len(t) == 384, "order")
    inv, cc, ci = orbit_table(t)
    ck(len(cc) == 21, "number of classes")
    sub = set(range(len(t)))
    ds = []
    for expected in (192, 64, 4, 1):
        sub = derived(t, inv, sub)
        ck(len(sub) == expected, "derived series")
        ds.append(sub)
    cube, uniform = multdata(t, cc, ci, ds[0])
    rows = lift(t, cc, ci, cube, inv)
    certify(rows, cc, cube)
    triple, five = cover_data(rows, uniform)
    print("384.%s: 21x21 table; 231 pairs; triple=%s; five rows=%s" % (name, triple, five))
    if "--tables" in sys.argv:
        print("classes: BFS representatives", [c[0] for c in cc], "sizes", list(map(len, cc)))
        for row in rows:
            print(row)


# Permutation images from public SmallGrp 1.4.1, SmallGeneratingSet(Image(IsomorphismPermGroup(...))).
# The fourth representation uses only the manuscript's cycles.
def witnesses():
    public = [
        [
            (2, 4, 1, 5, 7, 3, 8, 6, 10, 11, 13, 15, 17, 12, 19, 14,
             21, 16, 22, 23, 20, 24, 9, 18),
            (1, 3, 4, 2, 6, 8, 7, 5, 9, 12, 14, 16, 13, 18, 20, 10,
             17, 11, 21, 22, 24, 15, 23, 19),
        ],
        [
            (2, 4, 6, 3, 8, 9, 11, 13, 12, 15, 10, 14, 7, 1, 16, 5,
             18, 19, 21, 23, 25, 20, 27, 22, 29, 24, 30, 31, 28, 32, 17, 26),
            (1, 3, 5, 7, 2, 6, 10, 12, 14, 4, 9, 16, 13, 11, 15, 8,
             17, 20, 22, 24, 21, 26, 28, 18, 25, 19, 29, 30, 32, 23, 31, 27),
        ],
        [
            (2, 4, 6, 3, 8, 9, 11, 13, 12, 15, 10, 14, 7, 1, 16, 5,
             18, 20, 21, 19, 22, 24, 17, 23),
            (1, 3, 5, 7, 2, 6, 10, 12, 14, 4, 9, 16, 13, 11, 15, 8,
             17, 19, 20, 18, 21, 23, 24, 22),
        ],
    ]
    gens = [[tuple(x - 1 for x in v) for v in pair] for pair in public]
    a = perm([(2, 3, 4), (5, 6, 8), (10, 11, 13), (12, 14, 16)], 16)
    b = perm([(1, 2, 3, 5, 7, 6, 8, 4), (9, 10, 12, 13, 15, 16, 11, 14)], 16)
    return gens + [[a, b]]


def boundary():
    # UT3(Z/4): non-elementary derived group. The faithful and imprimitive central labels differ.
    es = list(it.product(range(4), repeat=3))
    def ringprod(x, y):
        a, b, c = x
        u, v, w = y
        return (a + u) % 4, (b + v) % 4, (c + w + a * v) % 4
    rt4 = [[es.index(ringprod(x, y)) for y in es] for x in es]
    rinv, rcc, rci = orbit_table(rt4)
    rd = derived(rt4, rinv, set(range(64)))
    ck(rd == {0, 1, 2, 3} and rt4[1][1] == 2, "cyclic derived group")
    for x in range(64):
        comms = {rt4[rt4[rinv[x]][rinv[y]]][rt4[x][y]] for y in range(64)}
        ck(closure(rt4, comms) == comms, "image subgroup")
        a, b, c = es[x]
        for label in (1, 2, 3):
            # Faithful case: dimension 4. For label 2 use the pullback of the two-dimensional model.
            d = 4 // math.gcd(4, label)
            phases = [(label * (c + b * u)) % 4 for u in range(d)] if a % d == 0 else []
            charnz = any(phases.count(j) != phases.count(j + 2) for j in (0, 1))
            ck(charnz == all((label * k) % 4 == 0 for k in comms), "non-elementary support")
    # Unitriangular matrices, elementary generators; row action on all sixteen binary vectors.
    gs = [tuple(x ^ (((x >> (i + 1)) & 1) << i) for x in range(16)) for i in range(3)]
    t = permutation_table(gs)
    inv, cc, ci = orbit_table(t)
    g = set(range(len(t)))
    comm = derived(t, inv, g)
    def lower(h):
        return closure(t, {t[t[inv[x]][inv[y]]][t[x][y]] for x in h for y in g})
    ck([len(g), len(comm), len(lower(comm)), len(lower(lower(comm)))] == [64, 8, 2, 1], "class three")
    ck(max(map(len, cc)) == len(comm), "anticentral")

    # Explicit tensor products on S3 x S4: S3 has h=1, S4 has h=2. Include linear rows.
    a = [(1, 1, 1), (1, -1, 1), (2, 0, -1)]
    b = [(1, 1, 1, 1, 1), (1, -1, 1, 1, -1), (2, 0, 2, -1, 0),
         (3, 1, -1, 0, -1), (3, -1, -1, 0, 1)]
    def hit(rs):
        support = [{k for k, r in enumerate(rs) if r[0] > 1 and r[j]} for j in range(len(rs[0]))]
        for h in range(len(support) + 1):
            for cols in it.combinations(support, h):
                if not any(r[0] > 1 for r in rs) or (cols and not set.intersection(*cols)):
                    return h
    def tensor(u, v):
        return [tuple(x * y for x, y in it.product(r, s)) for r, s in it.product(u, v)]
    for u, v in [(a, b), (a, a), (b, b), (a[:2], a[:2])]:
        ck(hit(tensor(u, v)) == max(hit(u), hit(v)), "tensor cover")
    ck((hit(a), hit(b)) == (1, 2), "factor covers")
    print("boundary: UT4(2) class=3 h=1; direct products h=2,1,2,0")


def part(name):
    if name == "binary":
        binary()
    elif name == "planes":
        projective(3, 4)
        projective(2, 5)
    elif name == "boundary":
        boundary()
    elif name == "table":
        check384(witnesses()[-1], "18127")
    elif name == "other":
        for j, gens in enumerate(witnesses()[:3], 18124):
            check384(gens, str(j))
    else:
        raise ValueError("bad section")


# Physical mutation catalogue (section, unique source fragment, replacement).
MUT = [
    ("binary", "unit(k) * ((v >> i)", "unit(0) * ((v >> i)"),
    ("binary", "return x ^ y ^ (c[x", "return y ^ (c[x"),
    ("binary", "return x ^ (c[x", "return x ^ 0 * (c[x"),
    ("binary", "return pop(z & label)", "return pop(z | label)"),
    ("binary", "return lam(c[v][w] ^", "return lam(c[v][w] &"),
    ("binary", "in range(1, 64):", "in range(2, 64):"),
    ("binary", "if v in phase or any(", "if v in phase or not any("),
    ("binary", "a + lam(c[v][v])", "a + 2 * lam(c[v][v])"),
    ("binary", "a + lam(c[v][v]) - 2", "a + lam(c[v][v]) - 0"),
    ("binary", "coeff[0] - coeff[2]", "coeff[0] + coeff[2]"),
    ("binary", "norm += a * a + b * b", "norm += a * a - b * b"),
    ("binary", "incidence[x] |= unit(label)", "incidence[x] |= unit(1)"),
    ("planes", "p * (p - 1)) // 2", "p * (p + 1)) // 3"),
    ("planes", "return sum(a * b for a, b in zip(x, y))", "return sum(a + b for a, b in zip(x, y))"),
    ("planes", "t + u + step * b * c", "t + u - step * b * c"),
    ("planes", "g[i] * f[j] - f[i]", "g[i] * f[j] + f[i]"),
    ("planes", "a * b if p == 2", "0 * b if p == 2"),
    ("planes", "for i in reversed(range(d)):", "for i in range(d):"),
    ("planes", "v[k] * z[n]", "v[k] + z[n]"),
    ("planes", "if a == 0 else []", "if b == 0 else []"),
    ("planes", "radmask[pack(v, p)] |= flag", "radmask[0] |= flag"),
    ("table", "k = t[t[inv[x]][inv[y]]][t[x][y]]", "k = t[t[inv[x]][inv[y]]][t[y][x]]"),
    ("table", "freq = Counter(t[x][y]", "freq = Counter(t[x][x]"),
    ("table", "a[k - 4] += a[k]", "a[k - 4] -= a[k]"),
    ("table", "a[k - 8] -= a[k]", "a[k - 8] += a[k]"),
    ("table", "c[i + j] += x * y", "c[i + j] -= x * y"),
    ("table", "val = [d * s[i]", "val = [s[i]"),
    ("table", "a * modinv(n) % PRIME", "a * n % PRIME"),
    ("table", "gale(x, -1) for x in row", "gale(x, 1) for x in row"),
    ("table", "d * a * b for a, b in zip(cube", "d * a + b for a, b in zip(cube"),
    ("table", "and r[j] != rs(0)", "and r[j] == rs(0)"),
    ("table", "if i not in active", "if i in active"),
    ("table", "freq[c[0]] for c in cc", "freq[c[0]] + 1 for c in cc"),
    ("boundary", "c + w + a * v", "c + w + a + v"),
    ("boundary", "(c + b * u)", "(c + a * u)"),
    ("boundary", "if a % d == 0 else []", "if b % d == 0 else []"),
    ("boundary", "for x in range(16)) for i in range(3)", "for x in range(16)) for i in range(2)"),
    ("boundary", "x * y for x, y in it.product(r, s)", "x + y for x, y in it.product(r, s)"),
]


def modes():
    f = sys.flags
    return [f.dont_write_bytecode, f.no_site, f.optimize]


def mutate():
    f = Path(__file__)
    src = f.read_bytes().decode("ascii")
    head, tail = src.split("# Physical mutation catalogue", 1)
    flags = (["-B"] if sys.flags.dont_write_bytecode else []) + (["-S"] if sys.flags.no_site else [])
    if sys.flags.optimize:
        flags.append("-" + "O" * sys.flags.optimize)
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (partname, old, new) in enumerate(MUT, 1):
            ls = head.splitlines()
            targets = [i for i, line in enumerate(ls) if old in line]
            ck(len(targets) == 1 and old != new, "mutation anchor %d" % idx)
            pos = targets[0]
            ls[pos] = ls[pos].replace(old, new)
            payload = "\n".join(ls) + "\n# Physical mutation catalogue" + tail
            ast.parse(payload)
            name = Path(tmp).joinpath("changed_%02d.py" % idx)
            name.write_bytes(payload.encode("ascii"))
            tag = ",".join(map(str, modes()))
            args = [sys.executable] + flags + [str(name), "--flags", tag, "--part", partname]
            result = subprocess.run(args, capture_output=True, timeout=90)
            ck(result.returncode == 1 and b"ValueError: check:" in result.stderr
               and b"flags mismatch" not in result.stderr, "mutant survived or abnormal: %d" % idx)
    print("physical single-line mathematical mutations rejected: %d of %d" % (len(MUT), len(MUT)))


if __name__ == "__main__":
    if "--flags" in sys.argv:
        if ",".join(map(str, modes())) != sys.argv[sys.argv.index("--flags") + 1]:
            raise RuntimeError("flags mismatch")
    if "--part" in sys.argv:
        part(sys.argv[sys.argv.index("--part") + 1])
    else:
        for section in ("binary", "planes", "boundary", "table", "other"):
            part(section)
        if "--mutations" in sys.argv:
            mutate()
