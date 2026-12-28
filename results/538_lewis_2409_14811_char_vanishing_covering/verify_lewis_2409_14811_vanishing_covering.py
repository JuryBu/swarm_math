"""Exact audit of alternating central extensions; optionally kill physical mutants."""
import argparse
import hashlib
import itertools
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter


class Rejected(Exception):
    pass


def check(test, name):
    if not test:
        raise Rejected(name)


def parity(x):
    return bin(x).count("1") % 2


def tri(x):
    return x * (x + 1) // 2


def span(vecs):
    out = [0]
    for x in vecs:
        if x not in out:
            out += [v ^ x for v in out]
    return out


def basis(items):
    out = []
    s = {0}
    for x in items:
        if x not in s:
            out.append(x)
            s.update([v ^ x for v in s])
    return out


def cocycle(x, y, pairs):
    return sum((((x >> i) & (y >> j)) & 1) << a for a, (i, j) in enumerate(pairs))


class Group:
    def __init__(self, d):
        self.d = d
        self.pairs = list(itertools.combinations(range(d), 2))
        self.n = 1 << d
        self.z = 1 << len(self.pairs)
        self.mask = self.n - 1
        self.size = self.n * self.z
        self.c = [[cocycle(x, y, self.pairs) for y in range(self.n)] for x in range(self.n)]
        self.w = [[self.c[x][y] ^ self.c[y][x] for y in range(self.n)] for x in range(self.n)]

    def mul(self, a, b):
        return a ^ b ^ (self.c[a & self.mask][b & self.mask] << self.d)

    def inv(self, a):
        return a ^ (self.c[a & self.mask][a & self.mask] << self.d)

    def conj(self, a, b):
        return self.mul(self.inv(b), self.mul(a, b))

    def columns(self):
        seen = set()
        cols = []
        for a in range(self.size):
            if a in seen:
                continue
            orb = {self.conj(a, b) for b in range(self.n)}
            check(not (seen & orb) and a in orb, "partition")
            size = len(orb)
            check(size == (1 if not (a & self.mask) else self.n // 2), "class size")
            seen.update(orb)
            cols.append((a, size))
        check(len(seen) == self.size, "all elements")
        return cols


def group_laws(g):
    n = g.n
    unit = [1 << i for i in range(g.d)]
    for i, j in g.pairs:
        a, b = unit[i], unit[j]
        k = g.pairs.index((i, j))
        check(g.mul(a, b) == (a ^ b ^ (1 << (g.d + k))), "oriented relation")
        check(g.mul(b, a) == a ^ b, "reverse relation")
    for a in range(g.size):
        check(g.mul(a, 0) == a and g.mul(0, a) == a, "identity")
        check(g.mul(a, g.inv(a)) == g.mul(g.inv(a), a) == 0, "inverse")
        check(g.mul(a, a) & g.mask == 0 and g.mul(g.mul(a, a), g.mul(a, a)) == 0, "fourth power")
    for x, y, z in itertools.product(range(n), repeat=3):
        check(g.mul(g.mul(x, y), z) == g.mul(x, g.mul(y, z)), "associativity")
    for x, y in itertools.product(range(n), repeat=2):
        h = g.mul(g.inv(x), g.conj(x, y))
        check(h == g.w[x][y] << g.d, "group commutator")


def classify(g, a):
    return [x for x in range(g.n) if all(parity(a & w) == 0 for w in g.w[x])]


def phases(g, a, bs):
    # The multiplicative scalar of an ordered product of radical generator lifts.
    # Exponents modulo four encode 1,i,-1,-i. Extra central parity fixes the section.
    vals = {0: (0, 0)}
    for i, b in enumerate(bs):
        q = parity(a & g.c[b][b])
        for x, (phase, mask) in list(vals.items()):
            m = mask | (1 << i)
            e = (phase + q + 2 * parity(a & g.c[x][b])) % 4
            vals[x ^ b] = (e, m)
    return vals


def induced(g, a, rad):
    # Extend the radical to a maximal isotropic subspace. Normal-subgroup induction
    # computes each trace by an integer sum over coset representatives.
    bs = basis(rad)
    plane = span(bs)
    for x in range(g.n):
        if x not in plane and all(parity(a & g.w[x][b]) == 0 for b in bs):
            bs.append(x)
            plane += [u ^ x for u in plane]
    reps = []
    used = set()
    for y in range(g.n):
        if y not in used:
            reps.append(y)
            used.update([u ^ y for u in plane])
    deg = len(reps)
    check(deg * deg * len(rad) == g.n, "degree by induction")
    trace = {}
    for x in range(g.n):
        s = sum(1 - 2 * parity(a & g.w[x][y]) for y in reps) if x in plane else 0
        check(s == (deg if x in rad else 0), "induced trace support")
        trace[x] = s
    return deg, trace


def witness(g, supports):
    masks = [sum(1 << a for a in range(1, g.z) if x in supports[a]) for x in range(g.n)]
    n = 0
    for xs in itertools.product(range(g.n), repeat=g.d - 2):
        shared = (1 << g.z) - 2
        for x in xs:
            shared &= masks[x]
        rank = len(basis(xs))
        required = (1 << tri(g.d - rank - 1)) - 1
        check(bin(shared).count("1") == required and shared != 0, "all tuple witnesses")
        n += 1
    shared = (1 << g.z) - 2
    for i in range(g.d - 1):
        shared &= masks[1 << i]
    check(not shared, "one explicit upper cover")
    return n


def table(g):
    cols = g.columns()
    stats = Counter()
    supports = []
    digest = hashlib.sha256()
    degrees = []
    mass = [0] * len(cols)
    for a in range(g.z):
        rad = classify(g, a)
        supports.append(set(rad))
        bs = basis(rad)
        deg, direct = induced(g, a, rad)
        vals = phases(g, a, bs)
        check(set(vals) == set(rad), "radical basis")
        for x, y in itertools.product(rad, repeat=2):
            lhs = (vals[x][0] + vals[y][0]) % 4
            rhs = (vals[x ^ y][0] + 2 * parity(a & g.c[x][y])) % 4
            check(lhs == rhs, "scalar cocycle")
        active = []
        for j, (h, size) in enumerate(cols):
            x = h & g.mask
            if direct[x]:
                base, m = vals[x]
                phase = (base + 2 * parity(a & (h >> g.d))) % 4
                active.append((j, phase, m))
                mass[j] += len(rad) * deg * deg
        check(sum(cols[j][1] * deg * deg for j, e, u in active) == g.size, "row norm")
        for t in range(len(rad)):
            row = bytearray(len(cols))
            for j, e, u in active:
                h = (e + 2 * parity(u & t)) % 4
                row[j] = (deg << 2) + h
            check(row[0] == 4 * deg, "identity column")
            digest.update(row)
            degrees.append(deg)
            stats[deg] += 1
        # Orthogonality for equal central label is the full radical Fourier transform.
        for t in range(len(rad)):
            s = sum(1 - 2 * parity(t & m) for e, m in vals.values())
            check(s == (len(rad) if t == 0 else 0), "radical orthogonality")
    check(all(m * size == g.size for m, (h, size) in zip(mass, cols)), "column norm")
    check(sum(d * d for d in degrees) == g.size, "regular representation")
    check(len(degrees) == len(cols), "complete table")
    # Central Fourier cancellation proves orthogonality between distinct labels.
    for a in range(g.z):
        s = sum(1 - 2 * parity(a & z) for z in range(g.z))
        check(s == (g.z if a == 0 else 0), "central orthogonality")
    expected = {2: {1: 4, 2: 1}, 3: {1: 8, 2: 14}, 4: {1: 16, 2: 140, 4: 28},
                5: {1: 32, 2: 1240, 4: 1736}}
    check(dict(stats) == expected[g.d], "degree multiplicities")
    return len(cols), sorted(stats.items()), witness(g, supports), digest.hexdigest()


def sharp_bounds():
    # Greedy recurrence using the breadth lower bound, not a group census.
    bound = [0]
    for m in range(1, 101):
        b = next(j for j in range(1, m + 1) if tri(j) >= m)
        bound.append(1 + max(bound[:m - b + 1]))
        r = max(j for j in range(m + 1) if tri(j) <= m)
        check(bound[-1] == r, "triangular greedy recurrence")
    for t in range(1, 13):
        check(t + 1 + tri(t) == tri(t + 1), "extremal order exponent")


def odd_probe():
    # Real Heisenberg multiplication over F_3 and its induced degree-three row.
    points = list(itertools.product(range(3), repeat=3))
    def product(a, b):
        return ((a[0] + b[0]) % 3, (a[1] + b[1]) % 3, (a[2] + b[2] + a[0] * b[1]) % 3)
    def inverse(a):
        return (-a[0] % 3, -a[1] % 3, (a[0] * a[1] - a[2]) % 3)
    for a in points:
        check(product(product(a, a), a) == (0, 0, 0), "odd exponent")
        cs = {product(inverse(b), product(a, b)) for b in points}
        check(len(cs) == (1 if a[:2] == (0, 0) else 3), "odd classes")
        hits = [0, 0, 0]
        for r in range(3):
            if (r + a[0]) % 3 == r:
                hits[(a[2] + r * a[1]) % 3] += 1
        zero = hits[0] == hits[1] == hits[2]
        check(zero == (a[:2] != (0, 0)), "odd trace")
    for a, b, c in itertools.product(points, repeat=3):
        check(product(product(a, b), c) == product(a, product(b, c)), "odd associativity")


def basic():
    check([tri(i) for i in range(5)] == [0, 1, 3, 6, 10], "triangular numbers")
    check([parity(i) for i in range(8)] == [0, 1, 1, 0, 1, 0, 0, 1], "parity")
    check(span([1, 2, 3]) == [0, 1, 2, 3] and basis([0, 1, 2, 3]) == [1, 2], "span and basis")
    g = Group(3)
    check((g.n, g.z, g.mask, g.size) == (8, 8, 7, 64), "normal forms")
    group_laws(g)
    check(classify(g, 1) == [0, 4] and classify(g, 3) == [0, 6], "known radicals")
    check(phases(g, 7, [7]) == {0: (0, 0), 7: (1, 1)}, "imaginary phase")
    check(phases(g, 0, [1, 2])[3] == (0, 3), "fourier twist")
    check(phases(Group(4), 31, [7, 11])[12] == (0, 3), "nontrivial radical cross term")
    check(table(g)[0] == 22, "small table")
    sharp_bounds()
    odd_probe()


def unitriangular(p):
    # Coordinates follow the superdiagonals: 12,23,34;13,24;14.
    def prod(x, y):
        a, b, c, u, v, w = x
        e, f, g, h, i, j = y
        return ((a + e) % p, (b + f) % p, (c + g) % p, (u + h + a*f) % p,
                (v + i + b*g) % p, (w + j + a*i + u*g) % p)
    def inv(x):
        a, b, c, u, v, w = x
        return (-a % p, -b % p, -c % p, (a*b - u) % p, (b*c - v) % p, (-w + a*v + u*c - a*b*c) % p)
    points = list(itertools.product(range(p), repeat=6))
    e = (0,) * 6
    regular = (1, 1, 1, 0, 0, 0)
    conj = set()
    for y in points:
        check(prod(y, inv(y)) == prod(inv(y), y) == e, "unitriangular inverse")
        conj.add(prod(inv(y), prod(regular, y)))
    check(conj == {g for g in points if g[:3] == (1, 1, 1)}, "unitriangular derived coset")
    return len(conj)


PERM_DATA = [
    (
        "023157648bdfchj9gaklnemi",
        "130462759acegbidkflmjn8h",
        (0, 180, 381, 1, 243, 156, 344, 63, 116, 172, 18, 2, 271, 7, 193, 235, 242, 29, 382, 203, 26),
        (
            (-8, 0, 0, 0),
            (-6, 0, 0, 0),
            (-4, 0, 0, 0),
            (-2, 0, 0, 0),
            (-1, 0, 0, 0),
            (0, 0, 0, 0),
            (1, 0, 0, 0),
            (2, 0, 0, 0),
            (3, 0, 0, 0),
            (4, 0, 0, 0),
            (6, 0, 0, 0),
            (8, 0, 0, 0),
            (0, 0, -2, 0),
            (0, 0, 2, 0),
            (0, -1, 0, -1),
            (0, 1, 0, 1),
        ),
        (
            "666666666666666666666",
            "666664444664444666666",
            "777445555445555777777",
            "77744555566eeff555333",
            "77744555566ffee555333",
            "848554664554664484848",
            "848556446556446484848",
            "888554444556666444888",
            "888556666554444444888",
            "848554664556446448848",
            "848556446554664448848",
            "999665555445555555222",
            "952645cd5465555555259",
            "952645dc5465555555259",
            "95264c55d645555555952",
            "95264d55c645555555952",
            "a3a555555555555733a3a",
            "a3a55555555efef555171",
            "a3a55555555fefe555171",
            "b50465555465555555b50",
            "b5046555564555555505b",
        ),
    ),
    (
        "0246159bd38fcae7gjlnkprhoistvmuq",
        "135278acbe9d60f4hikmojqlsnturvgp",
        (0, 188, 383, 1, 250, 2, 99, 4, 328, 219, 337, 7, 202, 336, 6, 349, 213, 86, 285, 371, 26),
        (
            (-8, 0, 0, 0),
            (-6, 0, 0, 0),
            (-4, 0, 0, 0),
            (-2, 0, 0, 0),
            (-1, 0, 0, 0),
            (0, 0, 0, 0),
            (1, 0, 0, 0),
            (2, 0, 0, 0),
            (3, 0, 0, 0),
            (4, 0, 0, 0),
            (6, 0, 0, 0),
            (8, 0, 0, 0),
            (0, 0, -2, 0),
            (0, 0, 2, 0),
            (0, -1, 0, 1),
            (0, 1, 0, -1),
        ),
        (
            "666666666666666666666",
            "666664444444466666666",
            "777445555555577744777",
            "77744ee5555ff55566333",
            "77744ff5555ee55566333",
            "848554664466448455848",
            "848556446644648455848",
            "888554466664444455888",
            "888556644446644455888",
            "848554646646444855848",
            "848556464464644855848",
            "999665555555555544222",
            "952645553755555546259",
            "952645557355555546259",
            "9526455c55d5555564952",
            "9526455d55c5555564952",
            "a3a555555555573355a3a",
            "a3a55ef5555ef55555171",
            "a3a55fe5555fe55555171",
            "b50465555555555546b50",
            "b5046555555555556405b",
        ),
    ),
    (
        "0246159bd38fcae7gijhkmnl",
        "135278acbe9d60f4hjkilngm",
        (0, 173, 383, 1, 241, 256, 2, 307, 309, 4, 47, 7, 198, 315, 6, 326, 350, 83, 374, 338, 26),
        (
            (-8, 0, 0, 0),
            (-6, 0, 0, 0),
            (-4, 0, 0, 0),
            (-2, 0, 0, 0),
            (-1, 0, 0, 0),
            (0, 0, 0, 0),
            (1, 0, 0, 0),
            (2, 0, 0, 0),
            (3, 0, 0, 0),
            (4, 0, 0, 0),
            (6, 0, 0, 0),
            (8, 0, 0, 0),
            (0, 0, -2, 0),
            (0, 0, 2, 0),
            (0, -1, 0, 1),
            (0, 1, 0, -1),
        ),
        (
            "666666666666666666666",
            "666664444444466666666",
            "777445555555577744777",
            "77744ee5555ff55566333",
            "77744ff5555ee55566333",
            "848554666444648455848",
            "848556444666448455848",
            "888554466664444455888",
            "888556644446644455888",
            "848554644664644855848",
            "848556466446444855848",
            "999665555555555544222",
            "952645555375555564952",
            "952645555735555564952",
            "9526455cd555555546259",
            "9526455dc555555546259",
            "a3a555555555573355a3a",
            "a3a55ef5555fe55555171",
            "a3a55fe5555ef55555171",
            "b50465555555555546b50",
            "b5046555555555556405b",
        ),
    ),
    (
        "023157648acd9feb",
        "124067539bdce8fa",
        (0, 197, 383, 1, 20, 107, 54, 233, 243, 284, 122, 354, 46, 142, 317, 311, 95, 169, 248, 291, 26),
        (
            (-8, 0, 0, 0),
            (-6, 0, 0, 0),
            (-4, 0, 0, 0),
            (-2, 0, 0, 0),
            (-1, 0, 0, 0),
            (0, 0, 0, 0),
            (1, 0, 0, 0),
            (2, 0, 0, 0),
            (3, 0, 0, 0),
            (4, 0, 0, 0),
            (6, 0, 0, 0),
            (8, 0, 0, 0),
            (0, -1, 0, -1),
            (0, 1, 0, 1),
        ),
        (
            "666666666666666666666",
            "666664444446644666666",
            "777445555554455777777",
            "777445555cc66dd555333",
            "777445555dd66cc555333",
            "848554664465546484848",
            "848556446645564484848",
            "888554444665566444888",
            "888556666445544444888",
            "848554664645564448848",
            "848556446465546448848",
            "999665555554455555222",
            "952643557556455555952",
            "952645375554655555259",
            "952645735554655555259",
            "952647553556455555952",
            "a3a555555555555733a3a",
            "a3a555555cd55dc555171",
            "a3a555555dc55cd555171",
            "b50465555554655555b50",
            "b5046555555645555505b",
        ),
    ),
]


def cycprod(x, y):
    coeff = [0] * 4
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            s = i + j
            coeff[s % 4] += a * b * (1 if s < 4 else -1)
    return tuple(coeff)


def subgroup(mult, gens):
    points = [0]
    used = {0}
    for a in points:
        for b in gens:
            z = mult[a][b]
            if z not in used:
                used.add(z)
                points.append(z)
    return points


def derived(mult, inv, pts):
    rem = set()
    for a in pts:
        for b in pts:
            rem.add(mult[mult[inv[a]][inv[b]]][mult[a][b]])
    gens = []
    current = {0}
    for a in sorted(rem):
        if a not in current:
            gens.append(a)
            current = set(subgroup(mult, gens))
    return sorted(current)


def mixed(data):
    alphabet = "0123456789abcdefghijklmnopqrstuv"
    first, second, reps, vals, encoded = data
    gens = [bytes(map(alphabet.index, word)) for word in (first, second)]
    n = len(first)
    identity = bytes(range(n))
    pts = [identity]
    lookup = {identity: 0}
    for a in pts:
        for b in gens:
            z = bytes(b[i] for i in a)
            if z not in lookup:
                lookup[z] = len(pts)
                pts.append(z)
    check(len(pts) == 384, "permutation group order")
    tails = [b + bytes(range(n, 256)) for b in pts]
    tab = [[lookup[a.translate(b)] for b in tails] for a in pts]
    inv = [r.index(0) for r in tab]
    ser = [list(range(len(pts)))]
    while len(ser[-1]) > 1:
        sub = derived(tab, inv, ser[-1])
        check(len(sub) < len(ser[-1]), "derived series")
        ser.append(sub)
    check(len(ser[1]) == 192, "derived order")
    cls = [sorted({tab[inv[z]][tab[a][z]] for z in range(384)}) for a in reps]
    flat = sorted(x for orb in cls for x in orb)
    check(len(cls) == 21 and flat == list(range(384)), "actual conjugacy classes")
    index = {x: i for i, orb in enumerate(cls) for x in orb}
    sizes = [len(orb) for orb in cls]
    check(sum(k == 1 for k in sizes) == 4, "center")
    rows = [[vals[alphabet.index(v)] for v in word] for word in encoded]
    zero = (0, 0, 0, 0)
    check(len(rows) == len(cls) == len(set(tuple(r) for r in rows)), "distinct rows")
    for row in rows:
        degree = row[0][0]
        check(degree > 0 and row[0][1:] == (0, 0, 0), "positive degree")
        norm = [0] * 4
        for k, z in enumerate(row):
            conj = (z[0], -z[3], -z[2], -z[1])
            y = cycprod(z, conj)
            for a in range(4):
                norm[a] += sizes[k] * y[a]
        check(norm == [384, 0, 0, 0], "exact character norm")
    pairfail = 0
    nonlin = [u for u in rows if u[0][0] > 1]
    misses = [{u for u, row in enumerate(nonlin) if row[i] != zero} for i in range(21)]
    for i, j in itertools.combinations_with_replacement(range(21), 2):
        counts = Counter(index[tab[a][b]] for a in cls[i] for b in cls[j])
        block = sizes[i] * sizes[j]
        # Homomorphisms on the class algebra: degrees and row norm fix the normalization.
        for row in rows:
            out = [0] * 4
            for k, hits in counts.items():
                for h in range(4):
                    out[h] += hits * row[k][h]
            lhs = cycprod(row[i], row[j])
            check(all(block * lhs[h] == row[0][0] * out[h] for h in range(4)), "class multiplication")
        survives = bool(misses[i] & misses[j])
        uniform = sum(sizes[k] for k in counts) == 192 and all(
            hits * 192 == sizes[k] * block for k, hits in counts.items())
        check(survives and not uniform, "two independent pair failures")
        pairfail += 1
    cover = next((s for s in itertools.combinations(range(21), 3) if not set.intersection(
        *(misses[i] for i in s))), None)
    check(cover is not None and pairfail == 231, "optimal triple")
    # Five actual rows suffice: the third can only be hit alone.
    chosen = (13, 14, 6, 4, 3) if n == 16 else (15, 13, 6, 4, 3)
    patterns = {tuple(i for i, r in enumerate(chosen, 1) if rows[r-1][k] == zero) for k in range(21)}
    check(patterns == {(), (1, 2), (1, 2, 4), (1, 2, 5), (1, 4, 5), (2, 4, 5), (3,)}, "five-row table")
    return tuple(map(len, ser)), pairfail, tuple(i + 1 for i in cover)


MUTANTS = [
    ('return bin(x).count("1") % 2', 'return bin(x).count("1") % 3'),
    ('return x * (x + 1) // 2', 'return x * (x - 1) // 2'),
    ('out += [v ^ x for v in out]', 'out += [v | x for v in out] + [0]'),
    ('s.update([v ^ x for v in s])', 's.update([x for v in s])'),
    ('((x >> i) & (y >> j))', '((x >> j) & (y >> i))'),
    ('self.n = 1 << d', 'self.n = 2 << d'),
    ('self.z = 1 << len(self.pairs)', 'self.z = 2 << len(self.pairs)'),
    ('self.mask = self.n - 1', 'self.mask = self.n - 2'),
    ('self.size = self.n * self.z', 'self.size = self.n + self.z'),
    ('self.c[x][y] ^ self.c[y][x]', 'self.c[x][y] | self.c[y][x]'),
    ('return a ^ b ^ (self.c', 'return a ^ b | (self.c'),
    ('return a ^ (self.c', 'return a | (self.c'),
    ('return self.mul(self.inv(b), self.mul(a, b))', 'return self.mul(b, self.mul(a, b))'),
    ('range(self.n)}', 'range(1)}'),
    ('all(parity(a & w) == 0', 'all(parity(a & w) == 1'),
    ('q = parity(a & g.c[b][b])', 'q = 0'),
    ('m = mask | (1 << i)', 'm = mask | 1'),
    ('e = (phase + q + 2 * parity', 'e = (phase + q + 3 * parity'),
    ('used.update([u ^ y for u in plane])', 'used.update([y for u in plane])'),
    ('deg = len(reps)', 'deg = len(reps) + 1'),
    ('s = sum(1 - 2 * parity(a & g.w', 's = sum(1 + 2 * parity(a & g.w'),
    ('shared &= masks[x]', 'shared |= masks[x]'),
    ('tri(g.d - rank - 1)', 'tri(g.d - rank)'),
    ('shared &= masks[1 << i]', 'shared &= masks[0]'),
    ('phase = (base + 2 * parity', 'phase = (base + 1 + 2 * parity'),
    ('mass[j] += len(rad) * deg * deg', 'mass[j] += len(rad) * deg'),
    ('row[j] = (deg << 2) + h', 'row[j] = (deg << 1) + h'),
    ('degrees.append(deg)', 'degrees.append(deg + 1)'),
    ('stats[deg] += 1', 'stats[deg] += deg'),
    ('s = sum(1 - 2 * parity(t & m)', 's = sum(1 - parity(t & m)'),
    ('s = sum(1 - 2 * parity(a & z)', 's = sum(1 - parity(a & z)'),
    ('1 + max(bound[:m - b + 1])', '1 + max(bound[:m])'),
    ('a[2] + b[2] + a[0] * b[1]', 'a[2] + b[2] + a[0] * b[0]'),
    ('(a[0] * a[1] - a[2]) % 3', '(a[0] * a[1] + a[2]) % 3'),
    ('if (r + a[0]) % 3 == r:', 'if (r + a[1]) % 3 == r:'),
    ('coeff[s % 4] += a * b * (1 if s < 4 else -1)', 'coeff[s % 4] += a * b'),
    ('rem.add(mult[mult[inv[a]][inv[b]]][mult[a][b]])', 'rem.add(mult[inv[a]][a])'),
    ('tab[inv[z]][tab[a][z]] for z in range(384)', 'tab[inv[z]][tab[z][a]] for z in range(384)'),
    ('conj = (z[0], -z[3], -z[2], -z[1])', 'conj = z'),
    ('out[h] += hits * row[k][h]', 'out[h] += row[k][h]'),
    ('if rows[r-1][k] == zero', 'if rows[r-1][k] != zero'),
]


def variations():
    original = pathlib.Path(__file__).read_bytes().decode("ascii")
    main, tail = original.split("\nMUTANTS = ", 1)
    flags = ["-B", "-S"] + ["-O"] * sys.flags.optimize
    mode = str(sys.flags.optimize)
    with tempfile.TemporaryDirectory() as td:
        for i, (a, b) in enumerate(MUTANTS, 1):
            check(main.count(a) == 1 and a != b, "unique mutation site " + str(i))
            child = pathlib.Path(td).joinpath("variant_%02d.py" % i)
            changed = main.replace(a, b) + "\nMUTANTS = " + tail
            check(sum(x != y for x, y in zip(original.splitlines(), changed.splitlines())) == 1, "one line")
            child.write_bytes(changed.encode("ascii"))
            extra = ["--mixed-probe"] if i > 35 else []
            cmd = [sys.executable] + flags + [str(child), "--probe", mode] + extra
            p = subprocess.run(cmd, capture_output=True)
            check(p.returncode == 23 and p.stdout.startswith(b"REJECT ") and not p.stderr, "mutant " + str(i))
    print("physical one-line mutants rejected:", len(MUTANTS))


def run():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutations", action="store_true")
    parser.add_argument("--probe")
    parser.add_argument("--mixed-probe", action="store_true")
    args = parser.parse_args()
    if args.probe is not None:
        if not (str(sys.flags.optimize) == args.probe and sys.flags.no_site and sys.flags.dont_write_bytecode):
            return 9
        try:
            basic()
            if args.mixed_probe:
                mixed(PERM_DATA[-1])
        except Rejected as exc:
            print("REJECT", exc)
            return 23
        return 0
    basic()
    for d in (4, 5):
        g = Group(d)
        group_laws(g)
        print("dimension", d, "order", g.size, "columns, degrees, tuples, exact table digest:", table(g))
    print("odd Heisenberg order 27; sharp triangular recurrence through derived exponent 100: passed")
    print("unitriangular rank-four class-three regular classes:", [unitriangular(p) for p in (2, 3)])
    print("smallest solvable witnesses: derived orders, failed unordered pairs, optimal triple columns")
    for idx, data in enumerate(PERM_DATA, 18124):
        print("group", (384, idx), mixed(data))
    if args.mutations:
        variations()
    return 0


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    sys.exit(run())
