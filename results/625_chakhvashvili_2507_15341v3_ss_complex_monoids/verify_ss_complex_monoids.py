"""Offline finite checks, not a proof of the general theorem. See manuscript.md."""
import argparse
import base64
import hashlib
import itertools as it
import lzma
import os
from operator import itemgetter
from pathlib import Path
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict


def ck(b, why):
    if not b:
        raise ValueError(why)


def comp(f, g):
    return tuple(f[y] for y in g)


def inv(f):
    return tuple(f.index(i) for i in range(len(f)))


def conjugate(f, g):
    return comp(comp(f, g), inv(f))


def product(t, x, y):
    return (t[x[0]][y[0]], comp(x[1], y[1]))


def action(g, x):
    return (g[x[0]], conjugate(g, x[1]))


def good_table(t):
    n = len(t)
    if any(t[0][i] != i or t[i][0] != i for i in range(n)):
        return False
    return all(t[t[x][y]][z] == t[x][t[y][z]] for x, y, z in it.product(range(n), repeat=3))


def opposite(t):
    return tuple(zip(*t))


def center(t):
    return {i for i, row in enumerate(t) if all(a == t[j][i] for j, a in enumerate(row))}


def units(t):
    return {i for i, row in enumerate(t) if any(a == 0 and t[j][i] == 0 for j, a in enumerate(row))}


def twisted(t, a, h):
    return all(b == t[h[i]][a] for i, b in enumerate(t[a]))


def autos(t):
    n = len(t)
    cols = opposite(t)
    groups = defaultdict(list)
    for i, row in enumerate(t):
        key = (i == 0, row[i] == i, len(set(row)), len(set(cols[i])), row.count(i), cols[i].count(i))
        groups[key].append(i)
    blocks = tuple(groups.values())
    for blockperm in it.product(*(it.permutations(block) for block in blocks)):
        h = list(range(n))
        for block, new in zip(blocks, blockperm):
            for i, j in zip(block, new):
                h[i] = j
        if all(h[a] == t[h[i]][h[j]] for i, row in enumerate(t) for j, a in enumerate(row)):
            yield tuple(h)


def typed(t):
    return [(a, h) for h in autos(t) for a in range(len(t)) if twisted(t, a, h)]


def cyclic(n):
    return tuple(tuple((x + y) % n for y in range(n)) for x in range(n))


def leftzero(n):
    return tuple(tuple((i if i else j) for j in range(n)) for i in range(n))


def sym3(zero=False):
    pp = tuple(it.permutations(range(3)))
    t = tuple(tuple(pp.index(comp(f, g)) for g in pp) for f in pp)
    if zero:
        return tuple(row + (6,) for row in t) + ((6,) * 7,)
    return t


def finite_obstruction(t, c, d):
    # Even arbitrary M-valued factors, ignoring types, cannot factor these four entries.
    for u, row in enumerate(t):
        for v, other in enumerate(t):
            if not any(a == b == 0 for a, b in zip(row, other)):
                continue
            if any(a == c and b == d for a, b in zip(row, other)):
                return True
    return False


def six(t, c, d, w):
    # ct=dt, c!=d. c,d,w belong to the graded monoid, not just to M.
    E = tuple(range(len(t)))
    I = (0, E)
    D = action(c[1], w)
    C = product(t, c, w)
    ck(C == product(t, d, w) and c != d, 'not a cancellation witness')
    f = {ij: E for ij in it.combinations(range(6), 2) if ij != (0, 3)}
    f[1, 2] = inv(w[1])
    f[2, 3] = f[2, 4] = f[2, 5] = inv(c[1])
    f[4, 5] = inv(D[1])
    a = {s: I for s in it.combinations(range(6), 3) if not {0, 3}.issubset(s)}
    a[0, 1, 2] = w
    a[0, 2, 4] = c
    a[0, 2, 5] = d
    a[0, 4, 5] = a[1, 4, 5] = a[3, 4, 5] = D
    a[1, 2, 3] = a[1, 2, 4] = a[1, 2, 5] = C
    a[2, 4, 5] = w
    return f, a


def check_boundary(t, f, a):
    for (i, j, k), (v, h) in a.items():
        ck(twisted(t, v, h), 'bad twisted element')
        ck(comp(h, comp(f[i, j], f[j, k])) == f[i, k], 'bad degree')
    count = 0
    for i, j, k, l in it.combinations(range(6), 4):
        if 0 in (i, j, k, l) and 3 in (i, j, k, l):
            continue
        lhs = product(t, a[i, k, l], a[i, j, k])
        rhs = product(t, a[i, j, l], action(f[i, j], a[j, k, l]))
        ck(lhs == rhs, 'bad tetrahedron')
        count += 1
    ck(count == 9, 'wrong visible tetrahedron count')


def additive_edges(low, high, b12, b45, p=0, q=3):
    e = {s: 0 for s in it.combinations(range(6), 2) if s != (p, q)}
    for j in (1, 2):
        e[j, q] = low[j - 1]
        for k in (4, 5):
            e[j, k] = high[k - 4]
    for k in (4, 5):
        e[p, k] = high[k - 4]
    e[1, 2] = b12
    e[4, 5] = b45
    return e


def delta(e, i, j, k):
    return e[i, k] - e[i, j] - e[j, k]


def numeric():
    e = additive_edges((0, 1), (3, 4), -3, -2)
    s = lambda x: x == 0 or x >= 2
    present = [ijk for ijk in it.combinations(range(6), 3) if not {0, 3}.issubset(ijk)]
    ck(all(s(delta(e, *ijk)) for ijk in present), 'input outside numerical monoid')
    for i, j, k, l in it.combinations(range(6), 4):
        if {0, 3}.issubset((i, j, k, l)):
            continue
        ck(delta(e, i, k, l) + delta(e, i, j, k) == delta(e, i, j, l) + delta(e, j, k, l), 'cocycle')
    entries = tuple(delta(e, 0, j, k) + delta(e, j, 3, k) for j in (1, 2) for k in (4, 5))
    ck(entries == (3, 4, 2, 3), 'wrong rectangle')
    counts = []
    for member in (s, lambda x: x >= 0):
        fac = [v for v in it.product(range(5), repeat=4) if all(member(x) for x in v)]
        hits = [v for v in fac if tuple(v[j] + v[2 + k] for j in (0, 1) for k in (0, 1)) == entries]
        counts.append(len(hits))
    ck(counts == [0, 3], 'incorrect nonrefinement or N control')
    return entries


def shapes(n):
    v = range(n + 1)
    return tuple(it.combinations(v, 2)) + tuple(it.combinations(v, 3))


def projection(n, j):
    S = shapes(n)
    return tuple(i for i, s in enumerate(S) if j not in s)


def dims(t, H, N):
    # Every edge value is an automorphism index, every triangle value an ungraded M index.
    nM = len(t)
    V = range(nM)
    sizes = [1]
    facet = [b'']
    stat = []
    D = {}
    for i, f in enumerate(H):
        for j, g in enumerate(H):
            for k, h in enumerate(H):
                fg = comp(f, g)
                D[i, j, k] = [a for a in V if all(t[a][fg[x]] == t[h[x]][a] for x in V)]
    for n in range(1, N + 1):
        S = shapes(n)
        old = shapes(n - 1)
        previous = {a: i for i, a in enumerate(facet)}
        new = []
        for base in facet:
            labels = dict(zip(old, base))

            def grow(k):
                if k == n:
                    new.append(bytes(labels[s] for s in S))
                    return
                for fkn in range(len(H)):
                    labels[k, n] = fkn
                    fill(k, 0)

            def fill(k, j):
                if j == k:
                    grow(k + 1)
                    return
                for x in D[labels[j, k], labels[k, n], labels[j, n]]:
                    def ok(i):
                        lhs = t[labels[i, k, n]][labels[i, j, k]]
                        rhs = t[labels[i, j, n]][H[labels[i, j]][x]]
                        return lhs == rhs
                    if all(ok(i) for i in range(j)):
                        labels[j, k, n] = x
                        fill(k, j + 1)

            grow(0)
        sizes.append(len(new))
        ck(len(set(new)) == len(new), 'duplicated simplex')
        if n >= 2:
            def project(j):
                idx = projection(n, j)
                if len(idx) == 1:
                    return [previous[bytes((a[idx[0]],))] for a in new]
                ix = itemgetter(*idx)
                return [previous[bytes(ix(a))] for a in new]

            pf = [project(j) for j in range(n + 1)]
            counts = [Counter(column) for column in prevfaces]
            pairs = []
            for p, q in it.combinations(range(n + 1), 2):
                full = sum(v * counts[p][k] for k, v in counts[q - 1].items())
                reached = len(set(zip(pf[p], pf[q])))
                ck(reached <= full, 'image not contained in fiber product')
                pairs.append((p, q, full, reached))
            stat.append(pairs)
            prevfaces = pf
        else:
            prevfaces = [[0] * len(new) for _ in (0, 1)]
        facet = new
    return sizes, stat


def gap_counts(stat):
    return [sum(x - y for p, q, x, y in layer) for layer in stat]


def check_six():
    t = sym3(True)
    pts = typed(t)
    E = tuple(range(7))
    p = next(x for x in pts if x[0] == 1)
    q = next(x for x in pts if x[0] == 2)
    c = p
    d = (6, p[1])
    w = (6, q[1])
    ck(comp(p[1], q[1]) != comp(q[1], p[1]), 'fixture must not commute')
    f, a = six(t, c, d, w)
    check_boundary(t, f, a)
    target = {(c[0], d[0])}
    ck(len(pts) == 12 and len(set(autos(t))) == 6, 'S3 zero twisted count')
    ck(not finite_obstruction(t, c[0], d[0]), 'unexpected factorization')
    for x, y in it.product(pts, repeat=2):
        ck(product(t, x, y) == product(t, action(x[1], y), x), 'Peiffer identity')
    for x in pts:
        ck(action(E, x) == x and inv(inv(x[1])) == x[1], 'actions')
    return target


def direct(name, t, full, top):
    H = tuple(autos(t)) if full else (tuple(range(len(t))),)
    sizes, stats = dims(t, H, top)
    gaps = gap_counts(stats)
    return (name, sizes, gaps, [(k + 2, p, q, x - y) for k, L in enumerate(stats)
                                for p, q, x, y in L if x != y])


def gm(a, b):
    return (comp(a[0], b[0]), a[1] + b[1], a[2] + b[2])


def gi(a):
    return (inv(a[0]), -a[1], -a[2])


def glabel(e, i, j, k):
    return gm(e[i, k], gi(gm(e[i, j], e[j, k])))


def le(a, b):
    return a[1] <= b[1] and a[2] <= b[2]


def chart_checks():
    # S3 times Z^2, with cone S3 times N^2. All spoke positions, including mixed signs.
    perms = tuple(it.permutations(range(3)))
    I = (perms[0], 0, 0)
    cnt = 0
    for n in range(2, 9):
        V = range(n + 1)
        tris = tuple(it.combinations(V, 3))
        edges = tuple(it.combinations(V, 2))
        original = {(i, j): (perms[(3 * i + j * j) % 6], (j - i) ** 2 + 5 * (i - j),
                             (j - i) ** 3 + 13 * (i - j)) for i, j in edges}
        A = {s: glabel(original, *s) for s in tris}
        ck(all(le(I, a) for a in A.values()), 'starting simplex outside cone')
        for p, q in edges:
            for r in V:
                if r in (p, q):
                    continue
                u = [I if i == r else original[i, r] if i < r else gi(original[r, i]) for i in V]
                vis = {s: gm(gi(u[s[0]]), gm(a, u[s[0]])) for s, a in A.items() if not {p, q}.issubset(s)}
                e = {}
                for i, j in edges:
                    if (i, j) == (p, q):
                        continue
                    if r in (i, j):
                        e[i, j] = I
                    elif r < i:
                        e[i, j] = gi(vis[r, i, j])
                    elif j < r:
                        e[i, j] = gi(vis[i, j, r])
                    else:
                        e[i, j] = vis[i, r, j]
                ck(all(glabel(e, *s) == a for s, a in vis.items()), 'cannot reconstruct chart')
                L = [gm(e[p, j], e[j, q]) for j in range(p + 1, q)]
                U = [gm(gi(e[i, p]), e[i, q]) for i in range(p)]
                U += [gm(e[p, k], gi(e[q, k])) for k in range(q + 1, n + 1)]
                ck(all(le(v, w) for v in L for w in U), 'incompatible known inequalities')
                z = [max(v[b] for v in L) if L else min(w[b] for w in U) for b in (1, 2)]
                e[p, q] = (perms[(p + 2 * q + r) % 6], *z)
                all_a = {s: glabel(e, *s) for s in tris}
                ck(all(le(I, a) for a in all_a.values()), 'new triangle not positive')
                for i, j, k, l in it.combinations(V, 4):
                    left = gm(all_a[i, k, l], all_a[i, j, k])
                    act = gm(e[i, j], gm(all_a[j, k, l], gi(e[i, j])))
                    ck(left == gm(all_a[i, j, l], act), 'new tetrahedron')
                cnt += 1
    return cnt


def decode(n, data):
    w = (n - 1) ** 2
    for i in range(0, len(data), w):
        d = data[i:i + w]
        yield (tuple(range(n)),) + tuple((k,) + tuple(d[(k - 1) * (n - 1):k * (n - 1)]) for k in range(1, n))


def census():
    want = [(2, 2, 1, 1), (6, 5, 2, 1), (27, 19, 7, 2), (156, 78, 34, 1),
            (1373, 421, 334, 1), (17730, 2637, 4410, 1)]
    for n in range(2, 8):
        b = lzma.decompress(base64.b85decode(TABLES[n]))
        total = [0] * 4
        for t in decode(n, b):
            ck(good_table(t), 'not a monoid')
            Z, U = center(t), units(t)
            yes = Z <= U
            actual = all(a in U for a, h in typed(t))
            ck(actual == yes, 'finite criterion')
            ck(center(opposite(t)) == Z and units(opposite(t)) == U, 'opposite criterion')
            if not yes:
                e = next(i for i in Z - U if t[i][i] == i)
                ck(not finite_obstruction(t, 0, e), 'finite obstruction unexpectedly factors')
            for i, v in enumerate((True, len(Z) == n, yes, yes and len(Z) == n)):
                total[i] += int(v)
        ck(tuple(total) == want[n - 2], 'catalog totals')
        print('order', n, 'monoids,commutative,AutSS,commutativeKSS', *total)


def probe():
    t = sym3()
    z = ((0, 1), (1, 1))
    E = tuple(range(2))
    ck(opposite(leftzero(3)) != leftzero(3), 'opposite')
    ck(center(leftzero(3)) == {0} and units(z) == {0}, 'center and units')
    ck(cyclic(3)[2][1] == 0 and leftzero(3)[2][1] == 2, 'arithmetic')
    ck(good_table(z) and not good_table(((0, 0), (1, 0))), 'monoid axioms')
    ck(not good_table(((0, 1, 2), (1, 2, 0), (2, 2, 1))), 'associativity')
    g, h = (1, 0, 2), (0, 2, 1)
    ck(comp(g, h) == (1, 2, 0) and inv(comp(g, h)) == (2, 0, 1), 'composition')
    ck(conjugate(g, h) == (2, 1, 0), 'conjugation')
    ck(finite_obstruction(z, 1, 1) and not finite_obstruction(z, 0, 1), 'rank one')
    ck(len(tuple(autos(t))) == 6 and len(typed(leftzero(3))) == 1, 'graded cardinality')
    check_six()
    numeric()
    ck(shapes(2) == ((0, 1), (0, 2), (1, 2), (0, 1, 2)), 'skeleton')
    ck(projection(3, 1) == (1, 2, 5, 8), 'face projection')
    ck(direct('join', z, True, 4)[1:3] == ([1, 1, 2, 10, 154], [0, 0, 0]), 'join degrees')
    ck(direct('L', leftzero(3), True, 3)[1:3] == ([1, 2, 4, 8], [0, 0]), 'outer horns')
    ck(direct('C3', cyclic(3), True, 3)[1:3] == ([1, 2, 12, 216], [0, 0]), 'twisted faces')
    edge, a = six(z, (0, E), (1, E), (1, E))
    check_boundary(z, edge, a)
    ck(len(edge) == 14 and len(a) == 16, 'domain sizes')
    ck(not any({0, 3}.issubset(s) for s in a), 'hidden triangle')
    sample, = decode(3, bytes((1, 1, 2, 2)))
    ck(sample == leftzero(3), 'table decoding')


def main():
    probe()
    z = ((0, 1), (1, 1))
    nil = ((0, 1, 2, 3), (1, 3, 3, 3), (2, 3, 3, 3), (3, 3, 3, 3))
    cases = [('C2-K', cyclic(2), False, 6), ('join-K', z, False, 5), ('join-A', z, True, 5),
             ('L3-A', leftzero(3), True, 6), ('S3-A', sym3(), True, 3),
             ('C3-A', cyclic(3), True, 4), ('nil4-A', nil, True, 3)]
    for name, t, a, n in cases:
        _, size, gaps, misses = direct(name, t, a, n)
        if name.startswith('join'):
            ck(misses == [(5, 0, 3, 30), (5, 1, 4, 30), (5, 2, 5, 30)], 'missing pair counts')
        else:
            ck(not any(gaps), 'unexpected low-dimensional failure')
        print(name, 'simplices', size, 'misses', misses)
    print('numerical monoid rectangle', numeric(), 'factorizations: 0; N: 3')
    print('nonabelian fraction charts and two projected N coordinates:', chart_checks())
    census()


def mutate():
    original = Path(__file__).read_bytes().decode('ascii')
    head, tail = original.split('# PHYSICAL SITE LIST', 1)
    with tempfile.TemporaryDirectory() as temp:
        file = Path(temp).joinpath('different.py')
        for i, (before, after) in enumerate(CHANGES):
            ck(head.count(before) == 1, 'ambiguous physical site: ' + before)
            mutant = head.replace(before, after) + '# PHYSICAL SITE LIST' + tail
            ck(sum(a != b for a, b in zip(original.splitlines(), mutant.splitlines())) == 1, 'not one line')
            file.write_bytes(mutant.encode('ascii'))
            args = [sys.executable, '-B', '-S'] + (['-O'] if sys.flags.optimize else [])
            rec = subprocess.run(args + [str(file), '--probe'], capture_output=True, timeout=35)
            ck(rec.returncode != 0 and b'SyntaxError' not in rec.stderr, 'survivor ' + str(i) + ' ' + before)
    print('killed', len(CHANGES), 'physical single-line mutants')


def cli():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding='utf-8', newline='\n')
    ap = argparse.ArgumentParser()
    ap.add_argument('--mutate', action='store_true')
    ap.add_argument('--probe', action='store_true')
    flags = ap.parse_args()
    if flags.probe:
        probe()
    else:
        main()
        if flags.mutate:
            mutate()


# PHYSICAL SITE LIST
CHANGES = [
    ('tuple(f[y] for y in g)',
     'tuple(g[y] for y in f)'),
    ('tuple(f.index(i) for i in range(len(f)))',
     'tuple(f)'),
    ('comp(comp(f, g), inv(f))',
     'comp(f, g)'),
    ('(t[x[0]][y[0]], comp(x[1], y[1]))',
     '(t[y[0]][x[0]], comp(x[1], y[1]))'),
    ('(g[x[0]], conjugate(g, x[1]))',
     '(x[0], conjugate(g, x[1]))'),
    ('t[t[x][y]][z] == t[x][t[y][z]]',
     't[t[x][y]][z] == t[t[x][y]][z]'),
    ('return tuple(zip(*t))',
     'return t'),
    ('if all(a == t[j][i] for j, a in enumerate(row))',
     'if any(a == t[j][i] for j, a in enumerate(row))'),
    ('if any(a == 0 and t[j][i] == 0',
     'if any(a == i and t[j][i] == i'),
    ('all(b == t[h[i]][a]',
     'all(b == t[i][a]'),
    ('(x + y) % n',
     '(x * y) % n'),
    ('(i if i else j)',
     '(j if j else i)'),
    ('if not any(a == b == 0',
     'if not any(a == b == 1'),
    ('if any(a == c and b == d',
     'if any(a == c and b == c'),
    ('D = action(c[1], w)',
     'D = w'),
    ('C = product(t, c, w)',
     'C = product(t, w, c)'),
    ('f[1, 2] = inv(w[1])',
     'f[1, 2] = E'),
    ('f[2, 3] = f[2, 4] = f[2, 5] = inv(c[1])',
     'f[2, 3] = f[2, 4] = f[2, 5] = E'),
    ('f[4, 5] = inv(D[1])',
     'f[4, 5] = E'),
    ('a[0, 1, 2] = w',
     'a[0, 1, 2] = I'),
    ('a[0, 2, 4] = c',
     'a[0, 2, 4] = I'),
    ('a[0, 2, 5] = d',
     'a[0, 2, 5] = I'),
    ('a[1, 2, 3] = a[1, 2, 4] = a[1, 2, 5] = C',
     'a[1, 2, 3] = a[1, 2, 4] = a[1, 2, 5] = I'),
    ('a[2, 4, 5] = w',
     'a[2, 4, 5] = I'),
    ('comp(h, comp(f[i, j], f[j, k]))',
     'comp(comp(f[i, j], f[j, k]), h)'),
    ('lhs = product(t, a[i, k, l], a[i, j, k])',
     'lhs = product(t, a[i, j, k], a[i, k, l])'),
    ('action(f[i, j], a[j, k, l]))',
     'a[j, k, l])'),
    ('e[j, q] = low[j - 1]',
     'e[j, q] = low[0]'),
    ('e[j, k] = high[k - 4]',
     'e[j, k] = 0'),
    ('e[p, k] = high[k - 4]',
     'e[p, k] = high[0]'),
    ('e[1, 2] = b12',
     'e[1, 2] = 0'),
    ('e[4, 5] = b45',
     'e[4, 5] = 0'),
    ('e[i, k] - e[i, j] - e[j, k]',
     'e[i, k] + e[i, j] - e[j, k]'),
    ('x == 0 or x >= 2',
     'x >= 0'),
    ('tuple(it.combinations(v, 3))',
     'tuple(it.combinations(v, 2))'),
    ('if j not in s)',
     'if j in s)'),
    ('fg = comp(f, g)',
     'fg = f'),
    ('labels[k, n] = fkn',
     'labels[k, n] = 0'),
    ('lhs = t[labels[i, k, n]][labels[i, j, k]]',
     'lhs = t[labels[i, k, n]][labels[i, k, n]]'),
    ('rhs = t[labels[i, j, n]][H[labels[i, j]][x]]',
     'rhs = t[labels[i, j, n]][0]'),
    ('if all(ok(i) for i in range(j)):',
     'if all(ok(i) for i in range(max(0, j-1))):'),
]

# Finite tables adapted from GAP Smallsemi; see report for attribution and pinned source.
TABLES = {
    2: (
        '{Wp48S^xk9=GL@E0stWa8~^|S5YJf50RRC20RR91=mqUkDFHt5009~T+%BblAGY&-0RR9100dcD'
    ),
    3: (
        '{Wp48S^xk9=GL@E0stWa8~^|S5YJf5-~bl@6I}oR==}@-lz||$(t*)Yga9xdRdN6T22D3bmf;qC00A!;5Eb?zAGY&-'
        '0RR9100dcD'
    ),
    4: (
        '{Wp48S^xk9=GL@E0stWa8~^|S5YJf5-~jRfUR?kH0O`90l-L<AkIhzvO9c)~Sq6h+vg!L3g8U5StDT05s}f2~t7C)r'
        'Wt^yXvq9~Ck_I_Ma=M(*IIUbgnMN&$j8E<NO<HC`CqOG4S;alVNpC#LKLxyw4^$oyV*mgE5ZC>tx*}T@00DaQ0RR91'
        'lDEX(vBYQl0ssI200dcD'
    ),
    5: (
        '{Wp48S^xk9=GL@E0stWa8~^|S5YJf5;0eD0&s_ij?h;B+E`K71?D$PT#DjpnvXvz2i)2)7>1&L5c{XG@NV9~DWK!9T'
        'gQF^XMc@Z!YN-X`mCzAd!jt8ThYTusE*9gHxK5m~f^f3fmdDfXRQ<TO>{1|*1$(T${O#eB4KsGz04vE#2Q#_N*3X-|'
        'b?5xGvh5?6V=&TUyzDDD8Kl#6i$KSGlT`z=ta2$fg$5(o7bD<8ZB5xK`~J5ZB%$OY?qzmSusvi%YKL`@yUU0r18buT'
        '6mN#oU}$AC<aaAwLCxM3Y!bYuSdl}MV1Sdl($2GD-zKrw45MBWUMXvw7BUXgGMV}6q<C<zUSHGNbNhmhX7)nV(o3~S'
        'WJ_Kb-0hmT$3T~n(Ba*+qLNP|Tj7si7Ew}$K_KH6MCf&vyv>Q^DFU5?CwVcP)2kfNG$S#%@Y^EH=j;l6N)0YrmdR3)'
        'AT^gA%kM=SUWkRVM4@o7j8c&3zwmz5X<Q<aW5iXFQh<>21(M=G%qauTR)6VlMVU>4?lm52u{Zi6Q?^>mu<25s?==}7'
        'ZY9=c+8A^Gya1{hv}^nB+lJp6=_s|9^3t{-v#%IX^*(O>kDQ>y8HB^>+wL;csmwf@7Zs;e`GaB4l%)Uw^e)D%&TxO2'
        '00HX*z!LxfW42q6vBYQl0ssI200dcD'
    ),
    6: (
        '{Wp48S^xk9=GL@E0stWa8~^|S5YJf5;D!_pCtUyl?lwutS9XK*JY*95mJz9Vl%l*o2|8m~n{$9~GiOc$75s5M5_%OL'
        'P~gok|L&n+!=Ok`w7S!N6W$VObt`KxRh|5<<H1%yGxUWOj%%+L6Qrq$Tj4z3u9D;FVSR>qoZ&C6)w2B-RL==}BFZpz'
        '<;)rt5Y#FD7sf1_h792QpUnfEish?7LuP+cosACDgIv==IDilMJ*^(|LyvF_t3OqD+L3*;s+s-Kkea~MadQ;nLnW=8'
        'dRTDo(^V*u5W&Qs*6>5|lnNQxk%A*go@&4&?bJsNB$(g`Y-88yACowcE0*9Z=qhI)9#@odJ#V$!2fO5G%IQY?+i%*('
        'K`dX)J4L+1+0s-Q<c`fXZVKCQsgjPV8qwi=?9jh0@_N$c_ScKCs2}>|b{ou$tc*4G?R?$aY>?k`O3KuxLV|oh?+LYj'
        'u_`+)rF-jCtn~T?5S0>I3TbCF6mc`lpmn>nk0bJEJrpundLh-T)G(+p6nana%1bIk_UUuy%?;d^rSfcdn1{A;AB$Kz'
        'C10Y;a9niJA{6`cOItV8BT1>-;OPZ>(zUc(QTYLPxJ$U3k&x(;#Jy6Z{FX`GkefbJ=T;=eIQ_4T+(qsMcswmrPaTcn'
        '=+ljld)}lXZB)jCB0HREG9w*Z?9tO}_YTcX3N^de(7aEP;cM#D3sLb?xcdp-Xiwlx_M=(&w{kR_97dkaOY)9QAN)^M'
        'owXt2(Mf;k*$Ep_RTYypwDsoKX9sEhkIAc2im}#*HP=)cms^V*E!6%GVjfANZVoO-;CL?%o0^}XFD&@!P|u_STrT;h'
        '#Oe1+(_qVhNr8+T5kbYfMuA6?YCr)b%}NLYB3ynAuQV)!3Q8T&E+I!Hi33IF6l&T#ME|!&9wt8FqpX+)z&2ltR}+_5'
        '(=<dq#2Z`51ouqke0sAx^o=f@Lb_g$T;V@|B|w&{SQH?>p&gx<sWJmX#<9WqF6$s*%KMu({99To0$kzmP1f7ep@Aby'
        'jA4G0Gbnzk!oe3vG~4j4`;-TO0kfQi?c^{2qp+(c;}hFywFfCgs3?1AJKZ5XV2rgiGkPS~|NTwMDsCN5KCq>+5&;t;'
        'zwEqh$?gLuUMkD$-O*NhG@{~suPgn8=nGz5v{lFMmkM3Gwi%-}-eW#N4E2$CPq`J=zYlTs7wXny4DyCppFAfEMI%4j'
        'CGhgme8JH$qpy)Lz%>n(p?Q`=XQ0Qndht!Pygabcr=)|7P-!jCVYy)L@rM3k&gBTB2NO51=Ett*brBm`U&4`i54Lo|'
        '1!J;NH+Llja~x-7syrinVgISJf3vZ^MWUBrC`O#%=<P)E5zG*6YXta5ET@v^hQb((ibrmpsb8wg*Y+>Nb}g}*JR~|l'
        'LS(K&)t(Wdkf<>v-?gkjqGs79)GvnTdL+P)ov<6<=yQ?RK@5Rx-@)+yz4S_WkZy(?9~({T*ny!P&}(v(!Qr@T*YDZ-'
        'Z2~*N=b`$fto~iJcQKI*s2U9SK7w){+OzE3dcEb91X(3hhcH7M#Md+Qd%`jki$<d2dFls}%D^7qR0PyR3hS9&1IfWw'
        '6HN{F;)>LJ^_8upa_RTdb&&np8t@I!4Qod4HbtK6PZQd2n=%Q&8J(!Mp8&xw@lZs8OBpCA1Gqc$2u#mGylM_$ye2Ia'
        '`zq?7b#n^LB=EX}-T{3CY2!hI3I4e$#H8d)SVdLpCXn#xuBqfh`j``n|5Ne7m3#oYHZs0l4F}G__J<F$Yl4%}<zQF6'
        'vmZl=Z%}_vDT~=a5(@ZK=&IeluS{gT;mr0&u~}mW(*i;Gmt*z$hH=!>>G6S|n{Z4JaJbWDznom5FC#$Zs$p^d<dfd)'
        '=-XidW+t!d<kG6J1-{M#uLWMx0hN3mEqjKDL;9?%9@7@0PmZj@`$?&E?iX#umWjpXo-_2}zeG|=aS?)<F)&ckekqGd'
        'k~V)Jd{U6DX`8dyDv-)4_xu9ijpRb)TMIB)aZD$ZY5e>8*DB`86Kg7U_Y4wZV81|NauiN*hQ8`{5k)Evk&T$jWLH3l'
        'H*YKb9HW)K$l#ThHwcMYsosT_6n>~~!Za!(B9Ga5iMnJ3qV2EZ^b(#ZSozGHgqN5cZXi=bjz?4-3tyoHi#_HEC&xYn'
        '85lL0uHo1Jr{ToX&mEM2qr_a<XDl%iO432}wc4d|$0R|G=gbA5+XpVII3G7P4Je)sq#o{v0pG_Q7_xQ9b(Lc;ea?2c'
        'SoRwEBz9@9er0o_5g$^6Ywh4^eymuSRG-U1_xj00bUY)P_g}+fp$;Vjdojdp43~R<qs1uUTO}~}+9f6`zI~G!9!U$4'
        '+VbzMXqu)xJP3=@e=CQPg-CN}cn*G1>pyZ_JSgO|%Nzs*jTUNT-<ZE(t)X!J+$N51kJ1sPDnBec2G@TWV3YL%t*|r~'
        'u(TvFOleGB4dU$!W5D;_&ByteWOXl@S9ck}VhVebP37EW>R}g?SC$1R-EsqOIzxy{8Q;Q@l6#gU9{MdT!l@~^5F`&~'
        'T`OX=68q$n5sfn}`AEHEFl@?WmiJ6oRd?w#khsr!BEV{kZ91iPOvvmh!6=@Z6ig#wyqw}!r|2SAWYL9aVBeNu?#fDj'
        '=Xthj$P>r~1_sE2a8IstZ7$cWaD>cMplQ;o!802&;=A#{`(79vV5L<+gYA4_`1th(EoW4>+wb*aUs7;xib}}dQe@7S'
        'dE;5ltpO!4<o`Z*cO@L&6gp)jhg{)3^1pbxmWxcLc)rrlgkZkJh$iQP{jirORpmEB@hRTex?4=SBi99OtF96DCn}<0'
        'HYk?qwkl8Lg>@eTq2DjbBizL2*^OSJbptuR4i%)uKTg)IFPG@f@wzFoY1NH-_!W+@=_k$MH&{lP-8cN)Wz<}D&=kK#'
        'tS|Ak$NRqr%I&a3v-~^|6KJoljBDJem(a-e;G{3wD$F!LTI#ExSp-YVWjt+7mX?MB+~hWgndmd0z+HZH?+kBC>`sg{'
        'zpkHSn|v_wQnPcVs0cTfX!K~4xEx9TC!T)1f%c4Lx7CrVe+x8y&!ieEXttG(9r-BAo!hnetPuLY(0VUsm@z6Las1=w'
        'JH^;!_Lq*qh;<+fFk~F;?t)O~@u)<HJ1V%BOr=2u?ou|(7Kqiu^HbB*0_<qDi^X91Mou`rs1QjMk2@(}83gXDd{kDM'
        'Hh<<TUvy&6=74#IZOpWYQZEw_PeeqDe`Khld>WVg5+j|XA^m%QO^a@`35^%zxJ?Y+2m~zR6WRFiCyS*FfNVr@b>2hA'
        'y8cib?xq(|EvJG0cbugXLvA^~Hxd3Y1ypcB&xFBev{KR?8tH09=QYhYVWe@UG3&S%Wd)7%9pVIU^w*GLDF^@`uu}%0'
        'Dvq!dWlyn*E?bOm7?Z-W1jxm_Hm8G14m2c!Cj`vNS#}A#a){H}fcV7<Oeco!*;*U|H_VbT6pO{jxGDJ6{Zi-@&GrEK'
        '*FKdhtE{;;mMZfolZ7<OTdl+6SYFPL12G2gGu=pc7;EC9<U2<55g1(kYfh}@Ye(I|CwktlntcuDtuAOL32t)3VL0l&'
        '6ra4vwrV(k%JA*9C`07wlQNMXOhtuh{W6hF`4l_y8Td>TB_DS9nSd=7RqYI*wxT4B+1s&lW0rER`9M_bD8VOOpn_&3'
        'eJdKq&=V3j<UYwIp`I2n#*GrZw7L)(N9`C<G22$_HAOcK=e5OrIOuP*GHkm$U?t(6wpAR<UOP$*X_jnBwdJ>NDom``'
        'Ubd#HZ+KSk_>RFC5*s`gbvR060OaS5?JOlm3Xb{^NGp%s*6FJHSk_#f{u<o?vDM?Hj#iN{8dLS4dA8&kR93U8eK;a='
        'D`<(K^RfHkS6~b{P?yI_w5HAH+%6JkjSQRJ20WxBREF+`jca6607WXunFV(e(^gHpABq?z=ezdFS%mQ8O%>GyR#M%5'
        'qXD$ZbnDqTg45(Vy6R@yXF+9%#K{G>PAKpg>n-sAvWJXbzzwL1@L{^N)ghuZ__Ln_ept5wQ~j>dv(5(|0KR?zodm3V'
        '?>0rz>w>uNGUdit%gqxa8zwh!$ZWNTKCAz8?x@&9NYij2gl6<1B!~urH}nw3vZc}0Jk~nkBUt<5rxSI)tdcXmcw6kZ'
        'xd&~cN(#wtPw@fgvCwcIN)wL8_zoh)YC`2{k=w{aL6vIbajUaYndDF?9l7$<SaF$%w#tAa-!D$5Gr2nHyB`y_;T?(u'
        'ZTE@_16|ckP6UZum@AV$xyy!u%sBGw%O8SxkU<F?hC%}W9tj)1lT9?VO{hYt<I(`=qu2_r5KP{@P$~y&ujtI83<)lr'
        '4G<qJjp~5Z(o8%KRF(RSWgLpn9@(cROh<aMM!w$5&}D?yGYoIUbL0ioj1z9cQ%=>3)WleS*Q4RgVq>fAW(S9eWNi#a'
        '$5%ndtXbFs^AAD)dlUcwC2nQM#b5Rb00F}qm5c%a6sG<zvBYQl0ssI200dcD'
    ),
    7: (
        '{Wp48S^xk9=GL@E0stWa8~^|S5YJf5>AgpJ?Ogx>?qW$92hMij+RL3HM)AB84IXkFE{1qSTQp%PC94g4&~K=y;UgA;'
        'PsJsz<fKP0ls5{{S|*Fic?{vp7uoGG4%HXphrcR+dTv#x6-S#c;^`TL{i_1ui>pslr5&u0jDrO1m!jkUcjwkf<M=9}'
        'Ax$Oc!!MPdr73bCNG5}rn&~wHJa6_PY+nyt)ZSr~K8PP-DH^!<r|irj<oZ8(!|`k+n1S@|F$^G^(NyjCH-tOuHI8CI'
        'cizfmA446?B?BoBX2P6uT-$1zMoLST_M(+LuN4jnmN9;~4Lji-qOy?|4^CL+&`?gY*lOr81utw>4;ac~6y{4A9}wVx'
        '(Wv;R!^X{o5L^{mS{1o#uu2X~fO*dK^8olgF>pYg5C!y$*UZgDMR=(d)I;n*>$ItnMSz_hEWrvqh=4G2_0KI;Ub!%C'
        'pl}%jLENoc@+4MN)ot{86T9$)&_XOLdGFU%uvZG#$5u^NnFyi5MmnB+5gX=(04iBEbHUNV!V+Ls8nPY`IaDs1i(1rc'
        'p_IZ8W>>H!21$;8p%$%BS;=aLtTC@3-6EA`t<tE3q#v5*<%5ic5-x9r{<LWZW8T%F_3d_cb50v?Kr8;7z1^sR<m5?{'
        '*?Zwe2b(E`oXN8Ozv(b6ZuLfb#Xf6oKXJ1-7xW$x#z^ov(DYNXtex%D9%?Imd;_IR7E_)kNG=5LMuYyVTHwNV%)p(o'
        'Il)keG>)+yG(!)yw*>VDVWIjgAC$8dto##NR0{ewhG_pb;+1vC`m=1hAjo*(MsdV^s&V1-x21@03R4TZiBX<^9#mtx'
        '_O_$P8uuuTH9^mlYE{GnK&r6My+D_Xs*y})I!s4d!P_*z4zim#MMs_ZJ>`}~f(1p8X*AgJV&II;oAc4R(3a4rCJzH$'
        '6D{AfapS=F0GpMJPip9Ic>>V=W8DuvBYGo5DB2?7ajUA{V+_4|d$^LpWEAPf%Lc2MEV@aTZ9q>9NS2LvT&mqc2Y_0='
        'I2{5R`<;sq$m-fW($wD)l+ZOEJBM&i^T3J07JcITYZ3H^6E}fUe<yRhPnn;quvYPF9(h+P;^3oe(NN%k4=>FR6kQj*'
        'U^tZ|*6OT8iK*FDU+Vj=j^M9{c?4qm+~0Uh#I$8u<(UAdj?+(V>)xqAngJdoi%=9L+5nmtO6Cg-=Fs~>))m)pPQ9dP'
        '(@h!$)Z<T%s}S3Xe`tzD0|cI;P$#g|!B1Ty1U^6OfabyElQDl8N*g;nyJZ6dcnq>$>6G%^^DltJB_Nuxl4LrL7V+vI'
        '=fTJ<bGLr>bTyEnp&?)~Aa{_qC)GKRs>t{AidV~&aY=pgVvn|IY&Hd%OQS8W(AA4riDW|{qxyq>@@Zsqm!shB=6B*0'
        '=yCazTxovZXIzv{hKaK@hB^^S;00ASgGah{23e6@l$;N5f~m)Wxs3~%2GW##2lV*Z=K`!R20gm?;A`k<^-vr-opP%>'
        'fnT!{df;RdlRjf`J>{1&HA9TfUniwx9;lIj>QFu(5e0VJ;atO+1Nwqv#&l|1+`m-q5uaX`W1k}8@_5rTur0BzsDTj&'
        'iD9OA9C95X^mfp?`moUASQE>SDHzp%$78BB30RvEm%M7(0b5u&vvD7^Mv-u+t7gh9)~UBA$@VB&*v&d&n;i}%@VJTh'
        'OfFBPDT^>!z-ie<=ng7oRD0L5Ikl_XzC6`H_4z!JV+-dN^uf~lT36bP$50Ko6*y?V?J;BO48vL2{}yIVAQ}c*?Qxwj'
        'j8y1XX-Tkf3f?MpWrS_PrrgS8ERf|yzPkH)^1O0lb@T4*T8ILe3|VM)>*pY{cC;|0&P7TOZvF|}_w4E)>Dstc8b-n@'
        'aQ;W*VFkiQw<Dsu1&L0OMt<`zFu7)&)+S3#F4QCQJ88KyG|HZOx4Td6OU?zv8&@G!P0YK~i@7tq{_dHNPcXeP%H9yL'
        '8PDyH-}qvaWjZ-=K7H-fEYA<fT`?Q3G++nt+)>^^Xzb<_b}~}|v2@Wzuw|F5rACBlS#)3Ml>#rZA4MhlF@uF19q@t~'
        '!zp-H0ZFHszd^ZG;*V7tCn|S;|1f`10b$bTf7@^VSjJ<oPOW8T-!i_uE<RljnZ>{UaMnOo+!QQ24D!n%NlnXr(c=xc'
        'yFs(#u}+LNKL!W2aJS9%$~fEnTel(kH4)VWD1x&Qn0P&wgKTu2*x`;#Jpt_b81sIq4QIR;@<$X?`;JQ?8#^jz+#LfD'
        'ICF#Q_nnzUnr@2r(qefDcvgx@8#t8R#dfkZ+AHxBT)Hk<i7CzV50;wl%C~(?rnCAh@c7zaeOw%{q>w>f%;U9XnuHr*'
        'c6arH`&EXYyqs9BqLS>%L1=hQxWm4bg6JL5gaQD=%naL}*Z#EiRfcS1h&tjfA~4z=3Qvu)%tyD4LT=ZBSYf2niXmFY'
        'dr?O{Mf-7ZP`Hz}Stzc@)d16A(Srn!|Hp*?86Rjz)YlV^-!&RmQ88b<5GncDdRn}Nj&QEe{KZ!FW98x`@C_6DxMDWs'
        'VF#Qu-<gM)KA(B%DogqlhoR@59^QB%jsFVuw*!E+)2<icp##e2Hw3jTdskwj9mph8lqTM7;0T{JVq_meBMme7)%9yu'
        'h;c*;{aAmnFjF^LL{xcQKg38b=Wsom-k~*EAPcmPN=|{16QOCR*Sx*uG=B8~RWm0sp)qjH9LEykxM*!g9yB(SNEQbi'
        '{=QB#Tb1D7kr$|hisnN8TYVox;Io=Dgl<UkR2At53wjSuOGwD3B(n45G{pV6J52!}|CI})@YR0c?F2+0%o&@7oM&55'
        '+=QSc(Xzb2emG7(Be%|K&B}#;;gohOu!0aIa~D&rHPx?sE<a?$NwOUhD|xe%{RS*z(lg<;Qu>^R2a?F_mAguGGOZ^g'
        'G#fBFC{3coY<sD=Yx)YYkfHc;;LirWBm=cY?U=GxVo8mb7d?useTTA5C9^w-*tkg<NZtxllL>vrW_Wl7b4$C46Hd&n'
        'a7`NSX$A_`ZycXfC)A&)-LGv=FKoI?DC6ddh+K{wTVR^}|Dkj=GyyH}Y_HXLjK$QCr_kHQ{)c{eo>wDsw1$J{6bCZA'
        '_~}xNV3M<wEO5jcYCIjW|G2wDPvGMBV_GhJ!R4S+S0i}8i)x1HBJofCiYSr2FpMIYLoPga_V+U$hE-FDqyaB^=0Dio'
        'GZGAYrMbqosyZi+JDsKyD7mqx&z}16%CiaNAl>ZLI}7?n_uHV@g^gDE`NYU?sHY>Td?*OAgDqGk8mV2xummkCZHJ8%'
        'MU=L&Zopd6Eo)49@1?o4tQ&}5HkWE)mptfLbfOrfedA^!klE@1tF9+#i$fV#BYhVVPXPEb-uixLUY8@JWCo3FQ;+UY'
        'lNP)Z)TU3<zo%jI^+K+b8p9yiwZI_g=)ign4L}I;bl|tPKb}DQ0R@E#k8sT=?;fYLXgs&8%<emQ7cj~#b{D!z`^4c&'
        'F}BXFbM~qXu)?g<s%Y0uHq}9G%%IHo@oZo=Mr<Vom!RK6=4+*{?{%!2R~*q4<$dh#xjIHgVINAa4dqs(8YyEq5%gyJ'
        'B~4ymnaSC0U1Ygck(bPKG>9^S4;II>-4cN&Mhg;Uo291%ppfzUL1}@?csukcrQUM4tFs&x$Q51ICpNc+BN{B(%L7Xf'
        'hOOodFRv*^or!JBR<O*Zj*-hIs8HuR&{0s0Pc3SORkAG?K7pJE-W!}~a3HmC_{l&5m0h?Tk6=4<jJ_<+Seot8psds5'
        'hIB&5Pwb!U(7vZLr`#(VjQw$pU7p@8ybHE^57bvISl?9MM`mpQM-L;o;<w!p<fbb)kq1Z{NK3&uVVx?jVN43G?!5i+'
        'xBL81)^a>2?F4A-Hnj@Z=08VOLw`T(Kcdhr7Ex?-bAv@Z(17oCj1zq`=YO8kZUZ)u<RUvp(U^vGv9dVwBdSh-pmN7)'
        '2j%^nTXvK^qRC9c3_893O4@ZnJlFAE2#=_46sd^eLU4g50tJ^t*c~y4?i}i@8sBhimVBXHNo?Ceuz`ps<0N&ctif4p'
        'MCFd(14aAgBib98_oq6nF4s~@lbJW<+R9qoBZ&mQ?mk*=B*w;UrBikMLVnklU7sFIsL>`gxAtaDo5D1S7@}`Ef&ni}'
        '-jHRELLb({^<3YBGt3FoND26-Qnnqwh`h>z&6Kq5ynNP|sc;5`R-s<a<^%fuESl&?kMMFN_R9_fIMEEQ{b|V%1H&`{'
        'r&3ooB_dmnj~Y>kZP#-)%Hqm7qiHT2Wv>ISW`pb7bOyraADQ8{LJ+3Zz*4MSf*@O+0C{`TGa<=yNNwy}{OOL-sMP&z'
        'u{ACSF23WtpRD-A^=cZ=36MOuDLR-wVwDO{N}~h1GT@F-76whaEn5g-lZwd(be#@)B2r4D{jNN_r{M0~POe9jfMp^C'
        '>D2OFM2@fuOaWFNsRua$6N4S$)l||82oEtQEOT6|ZRi(rEGYgDNL;<LgIU=Uj9sJAtZY``PS}2cWUW9uHJ4&mD*#Gd'
        'G-5_w<``4El7FYRKz{&|2TEE8uZpG1G%Sa>Rw4j}Dfa$UGCRn_2)&vK6S3Hcj`7_lzpb_-Zs<yNjajm73apEY)ze&A'
        'Hjf8Z2P`g6rj^(b8Gb4$JyV<|0bhp|ZPAh6w`Z-udhjX564yf<n=hc3%f%_L(u_+#$=pbpsKayeTZeeh<cCya4+y}i'
        '|45Ht`!TL?b?ur9=50VD4(=DlC<&Q_p$W5_CKHbu?lRbCVmqyG=;10XyZWTE#PXMj2yKW_1m8K>KeRhn?cKAAk*<l$'
        'sjz{*Z(;l+=pdyQKmnWTVG^(gMQ(c_ZX=FvszGIp@_H6;eH$^pN!>g$x<E`CBzjQ}l`=?^rsCP`J{(h0rnb#j*Y|+-'
        'b#8Pmg$KIq2cQL8hD4k_483*@h_av8BrGwy<W&11V$3sBWSA82F`Z#B4DiK2t>l`^jzU7o&<Rn2j#`>k9Z(Y_hG%5G'
        'C>acBhxL&_FP1fAV#Li(VPGMjwNk`#sx%vGj#o!qnFuk#e(rYiJ9Al?ugrkNSqAd+jc(zrOJD8x_izA!Xx`e3_arLy'
        'a%*cCEa~K~1(+8G8!lSCSsZ9xiySMIV@IZbIsN1jS{zLxGlmoaU92a_0&(xABmQQBSP+Sk@lfoBt*Q~9zHb;?jRFn`'
        'Q(dpZ)glnBtcv*P1a$<y-2WDu`8S*%7E3+~w1TNWiD7jqAX7MkC&8FF1|Mg-!@{+Vok8@^eAgL*APpQYv3sQB3=B*^'
        'oP=IZqm}Z8MABN@!3X12&bmJOj$;T7CvKQy94YjO()Z3Cp1~j<aBv8vv{K)&JYyU5se;UH#h#Ug@o8qgb&fXFp}8-?'
        'b4<L<1=su5_y>xjD2+ZPqqTHWBOQve7#n^cSef@;fBa2X=zWu*uxf~E)AJ4p3UtX%XJ>k^mDU^DVrIp5xF^)->k3h%'
        '@3A#Cyo2=h)C3m_9(nTNYGmlbEM)t)K6zCpZe<4_!G4=183DTxH|ntY+iIOo`M=w&)LG?X55~%+3}L<qIF&pp*hfhK'
        '`p$zOErk>f<nHq(1IU1DBq%9`5=c-akeKjL+UPjOFAOQo7S|hrtvcI7k#AMnOv!Tj0m9#5j?eA}eH&@vOD`9)FLA*;'
        'Trs$bZAT-D_O{c6`3S)jka>jUM+H78hXf;t_oVB#A_DGLw&?%&#3xKQ<Q8}AD$2Z%aYSWGjW4A+M0SO+O0XwHVHn{+'
        ';?$1XPa88$%~o7O!lz`x3?y+4(XM_R9Z?bJ$2{WpDyphaO12Tb>^FXO3+!?3J*`8?7E%w?1dcgMnaigp;18)AEeABY'
        ';P(zmO!M>3ycSf+8@dR_w6y*HyUReftOJ}N!J%6)m(%Kerk6MF=bNmo4)mE!{cmd!Is*k5w9VE*ZVFU3QvDhe=pM-d'
        'ZMqz14K_qTsgRqtBIX&^a!hb&huyDyH>kC06K)7(PZdG3c2x7!>~buMD656vjnuPeRo8Lo-@pDkz4oNb;Cf9RrlaV7'
        'n&M7TZYo~PlTp(d{EV>?;g&HuC=w=i9_nEbIo8B&fK0I&dR6McegPvJe*i6Gfwz28P>2(2XCPNW$FQTcB*J@e2C$Q!'
        '5jL(^{XS@}2U~OwjBB~}pn%7dC<G@*yAp1~p?8o6{H4<J=oM8RL{=({85(clAU~DH6ndai_@-!YDWxw6q{lN{gk!UF'
        'E`3kbF-Yh)_`6YFK4oL?d}dG}+ZrmnxcETITw80!m~iNtp%rvi5676+Lx2lmO?ArdmH?6-+TW6$CbCmkiXTY{$CZ8x'
        'kdbMep%1oxiU>U@?ja3_R|mF<c0nIY1pZ++eKt35xF|9Mez{VLWRp?<Fu~=}Di~3fTWUJ%z6dunHlwc64@@htBz5Jp'
        '0CAd3Z9W=b)_X4P;vU!x%=d+WPmG6dKYNw&WKjlxzUi#7#_bimfkN~`OH1u5yWZ3#^ulPmbEl>1_(%hkEpH7GW~Et9'
        '{NMQbu^Ygu#i*V%g%hzcb`YN-P4x}nV_S{Kx^lrt;-izGybm#2^-N3|xZbR(&G2>}Y+>VH2r-bKRx!W~fQ{2~>O`Z?'
        'C=#t;>#AUh4BJ1tPtTV^8x^pK!T%zO_Kf}}IC+)sMg5R05vJ%LWlVt$^wCgT3lzw83J%SRL}uUe;}PcZFZa2x{6#zN'
        'N~*VG;9m@yrF^I}J_o};=D1_&kx9@Bf0ZQO6#V0*{|x>E_EW?FP)eS3G&B|B8Ii&Mx5lTlD=WKPBx?*Xt`dM~C6to;'
        'e%(<viQ6!;xyXh>TX;DlTN26g5GX7eOCAH5E7@bq^{{FE9;4)W?)JmWqXX@|twH{{VAfB`!Hy`<u!!)qk4&zRH<x)B'
        'tkIMU>*?YekW-~&3(y}rfxUH7*}0La?u||W8u>?&STWf011~3d9a8z@A51$Mav5Z}kJMs0NCV^g!%tR}YPm0fAdeN4'
        'Hg``2GzRf(Aa?-ue)vr6iWYBhBK!8Zbivp;RBkbUS&A4*BvHsg@8MAu)X#$xpi~gT$KbysT;Y4K@<3D(0IBU$Fek__'
        '#?5$Dp66Z>Uz}3W(NZ$mC-uy%<1D{^6RyNbDCq(TiLUp<6wMzR-uc+=BWTN>RI`+Ku8Ac$3b%c=0k6EYtp5j};ZIf?'
        'Uhn^kgyek?8CBK&p<B~$*_RAX0kKvWRPJ@AfjTH-0_sLm3u*gRO*fe9EA4jDGnSMYMglI#PMK!pB(&t47RO3hpq=p}'
        '3$Sv<;|S>hF-kt;Gq@VQ-3byan3#+tPjhLD&s#k=w66-jToVK#WG>vKhj*+}!nDO6y@6J`lAGS*!5N#^FdI|grjZcZ'
        'cd6|{#Jo&QL$ibM&BzNBg0QK{MYTnEUP-}ZIY*>1v+fq99(AZ%TKS_7T)dF3{NvcXJ##p|%T5fvFbB39eSJJ^+^Ml('
        'PRm7^AX5^07}b@$dTYOKBi4<3W)g2<&1BBL{>GS_&bS(X6#)2k-$4~(jHNC-WXJl9_v2e^KbaKKp9H%7dff*b<mADr'
        'P-9|*xBOCaYJkdso(U1SC;~=K4TBUvUDOZE?8*l)IAPG+4NrnN#0pG=s?^N&@><|J@9Bc0v06bQxs0K=a(|LwuNI^1'
        'g4az!-|#DrF`lpS?4I&B4_ZdnqVbeJ{^511vs1qXn~F`UP)L<$XXgz#eD>FIl#w87ZyPJg1AEpXMH!p^2L-y#V83v^'
        'NG|xgygD%dYy;>vc82rAw*ereBw@-Mx9=|bA?*e4MgaIKc~h0OZ|H7sHoN}Z*tFtf!7zL-0{`|#bU>?t%o)AiWinkC'
        'I+egkbXSx@-nplVMcCYEu=<P!;%?DTOCz+f5y7}@%dgvW8AJORs@_$442w)-Rnc9$LB<}BN3@@DURfELDQ{WCa>&?6'
        'ylNb+uY?A;W_L{N)LjPIp^>&i=d;cQ4Pix(4%fDO=m5}h*r^It#{0cenS;K8+#f6DWgMeE|EsD5T>5Oi>jVo?!c><&'
        'v4329*3A7$n*BX5mwY=l33Qy;faf&Sh$9{1t?akbzkE_rM3{H|b{6N|!Rktew))cFp3B~X!+@ZDa8N$uP=5VeTE+y>'
        'xpSvM@AcR7?eUo2Em1eLz3RH>DZN{?<*}cv9vjcR(!u<%#WWP3p7a{`Jr1jTHZ!>{V~>#1kV2DCEXBgwjxcZaF@DD!'
        '$tg<Y^ei2$c1@{cklGX9aegmO+hH<@zOo>AepYgqCQu-R&!ON&q;THWEddt=X%Zy9+dM0*Z?NT3RkjsDy_XEgMk=<o'
        '8qiE~{|c!%hbIWvuIviDit#NiyC$mXl!b;*bK1ZhrQlD0Xmn^>gH$pqf~w^t`ydAKm#Bhh`j(A_35Qao10!IJBl2g<'
        '1Ye-^AhV=mh)1VI_bS6<$X19bn_7WTWHN9er#&FJO+&BQ9CfbFfX_9C=!xZ|?jtQBvkvYkB<$bN6N*GUC#$N0WHTVa'
        '5HQ4F!iZ*NP0PSt5<S7%u(E#`nVGLw@3#KY!)ANeaA5KZOvdmQk-j)Js)X7D9~-PD@9))re~RoCi|Be_Kfh(O;)Sre'
        'mJ@Y&d0hv(H($aAna%YDE6?aJqlH9u`HSR)JW1w(9IF3A-sbM>(^iFbvj<AzfptdF`)09|sShJ$=M($0rGfzRlHrIV'
        '?~veh+-(msNBaf9>gS@;(J1FkdH`P1{5(?JVu1qL*J6K&xNYF89bI<?p7>5M@iy}{qQ|9br^!HJ{O!!OCEcpk$;OhR'
        '@Yy4nGbaTFmo7M2@}|AAg|2rkhs|!opY<&~uID9Gc<cV10U^x+i(&|$X>d1AItCbBZ@1lFcP%;e1}@_bVEB{<Hn?7q'
        'jSO+zo)NU+FD%6_o|{y73=W^An6|xWicugoeNe%c&*gPr6P?`VbqZE9Nio>jKj2ycKdKKCrJ^nD75n4=dDTe<<*l#E'
        'FGz<0Z+Wv^Mtkd(Ae{){85%Nfu9Y6Aygggup5+?$HwQuK^f!J?wStvf6uUAnWhDI%4j)E*M6?xAKOOt9%IX2=Ww0sY'
        'ScViEvo5rfyaI@?0!F{MoghSb`x#qeAPdmbiD{HS?ou+z#fI<wGU~fgeF9ssabaiL@Y-y2DXe=8n()~052n@1n-&Y<'
        'ouU}4seBu~Dl9!zgu9`u-pL0z0Q?d6FOPuNFhw%G%zzadZ{;7#D0wxa@G@o+q=P95l}HgUp6}%cW*Rp73?;;VXMVsQ'
        'Bh)u@hz*RXJoqJ*%zrj5n|_PAOL}oChhZHtPn5t5s=vSVNu(4WsK8~ZD2GE8TtY#ktSHK_r`>}ZNS!Nd{CXwsBb`=Y'
        's$S-fXU)u1*hGjTCeJ5;V}#H-S1{7Sb5z;PhCBX%GES!cC4$8v9*s=k2SM@q8>4mfc_k5J7s4CQkfd>`TPATao9iPx'
        '5q9C_h&g~al{f^fvk4BjfDMnH$jQIdi`AF2cg$2vG(tCDDeW<6<`4;qZOystEf5}C!s0kBxSG7XY5UkV{=UQ5zkR8-'
        'g8aB2`8rW6zk%`i#QBp;J)=PHY<K49%0eZ~Q8*j&t{X1awvikeV|M!c7MIbD<8*tgH4x;?cH(UO#3lc00g-@@6oM>*'
        '8u{m&Y81I-dmj6WHiNfYqs8x-R03`jA@KM5LhYL1;AVk^nMji81h&39M>;e6mvZ$NOGN@7e}50oETpJSxFud5RyQ~g'
        '$uAQ#MlEMl?&~b*N!XZK>#Y4yxlPTYhPm|6!JKq}g$h-I1rOmsf{Gm7<ald{Mk(NZ1#h$jcQb7Y&enfcwe$zC?S<a6'
        'T9u5?W%#Ipa=*<REBW*aF#il{5d2ZB1QOX_e>U3a*$0k41;i-~;4}zJMeWB(W-lh4&Lrg^edVoM5~E<TwBnloe#thK'
        '9coUud9Am>U3v>_)l-^T?P5Jpym5;|QiSG1;4-fT1xi&DD}ens``x=W{JUabW(9yezspseyg1pNp^Zsc#ZR;AQ1|e#'
        'q;6UY8RgS>8TRKfvrj>3evIpfzP7latzRW|&khblUN&ZYrsB!aECUcnF00jR*3_=;gsqyIx?pef#z{~8lTk3eP_hci'
        'FxY}JPiqFv0gyyGWtaA#NvX!6jQ<?yRRaR4nG6afQ|<=v)y?w<xiHD?cOmMlYBFwTgh>zf>oNc$0lKL7?k}Y`W3dK4'
        'A#_mh)&novId0WhsKTi(YWQCA>Xzp3J*9D5$&Q(Di3IT-`QZl6@=3BXy>y%C^g7hnZ!l1|{nf1W+99i<+lg#mE9~2)'
        'EqxQ4#xN(MFCUZ_l}d304qyTx;cK7Fq$?<VeA>TAENJDA&0Z{#C8p{}OxA37?*K2ze}3>GBjXr)uWBq->TO(F1j1F)'
        '1-G*no^P$siZTozmiuEF2As6l4)*#Qxq5hN9?`a68ku=qj3ChX8M?{1-oPurESdF9l}41+>`l>k3|PaTs#j7@nIi^P'
        'kDEmXzL;A~I$p&37BLqZ-P`a2Ke~;Xe60Ud#<_s9o$~wKlGb@ZV8MaH`^9wUOp3|*Ds`)=i-?spD<MN(L^5!UE0%r^'
        'f$Mcg1e&caT<g^Y(8QN(Dvj+whjg$Fc^xEPkvg|7s==FNGfMZ-a%hMJu_6FGNp2sj+7o(HLb%^@QvZP~?y1%1xriSO'
        'x23tgPtdzXSz|qhGl8;SJJ3c@<^6AVlJM>BP-SD?xgu{HaI@}~@k6(OemrFXFpjgf0rW9?78;DOpeYT4|9l=8R`2C?'
        'z#O4OiJXv^`^iPal`KRsJMThewS@@Fj3Jw{<`IkL5@bdv1!`^!%lAvKqZMUv{Z3w{a~rON63}Mvx%o!-h{7Qw)K$BD'
        '8s*=?V)CUq(AH}7v(PLzFeuuuWnr-2(2tN<PAS;#A!Xp}GExArqfk+xg%R0JSSsJ$>B?xJ{c%L3bKAt|#mq^ug6Uhn'
        '_$jLYNA|o58N7bd>eBv_g6mAKm4IOaFRUK;L;|n|O7va=PxL(&@T>Cg)pwHfMtan(J5v<Gqh25)dr?uYEE+_6p5lk!'
        'px$D~iI4CzrnxSULhNN_l$kNKbO5I{Q<zR;P~{$tx4m#XGNmt@Ri1I8G{EK$;rZ>sPbdQQ;n&b`Xac#O+~L4iL6nUq'
        ';!i9mb|D?bf6*Jo6HrSw*JCOinMM&N=Vngx@~#k#d<16yfKAuOQj~NiVOFkNEQuS>Kuc%~UafHF0js_23;MS}GZCE4'
        '00Ip;LBi-J71>0i7z-l__o0OeqLrsm*VEfkO4`2>R_JkiMWt8@ukQNDn#Q)m385?fHF}rX$EN`FtX39@0IZ#WyCB%u'
        '^c2eS?rKn7q1Jr`-mNj|<lSzYxlwLo=-L552#61<|0E@-08Lk}68f43BEgMBDOMHkDI&i4fBf3!qoc}C0JdU1V6d3%'
        '>R;y+kb|Y5YmjWLKe4ldMC1FXFjJIDSoCNwU>a%x+r(!Y8eB(e(*R(T>fe}+A*<SyOc-r>bZYoa2c6)DgIvq*De&tI'
        '3KD(>GEQj>k%%nKkqV7*dNJBOI_eA`CLO#N4&6z8IwqpkRYp>9pJ}<4We*t@dCL4x%i9X9MaCUe5kp&dXbbSNg21d)'
        'TqpelRFm+*YF3=`>DyUF^j@+3ctFyu`?Dw*0!@u9AIh5AuIx2-1RuZAqs;7fis%Y5eI~6xhkR4t@#Q@)VUK_%2`@3`'
        '>+A=1MmBx@s>QfmHq2qz;Ll`xH}V&|k_UR84i^}!_bWUDS6+9NQPfp#5pFpx$~D}ab!Q~5RyGJ9Ts&Ahz4ooQ!JSLI'
        ')d#A^@!qGC^91<&x2tu!<I6mO{wpu!;aUMaUwUcWMNDYc`+>i$W0oTR$BLx7?-LXZ<4Ul@%bFSA3OjP)Dj`)}_jfZ0'
        '=`kmzkl>iRYyU(bC!}e(Qs~$#U^+<tPjH*lA*VDr0WmqPyLI!nJ_V-wwwSTVEQSX%GghFJeMKN{`WW)oiv{I<CkB@~'
        'pZ1Uv&iVn6r_?RhBATE3>_XH%1pj3;67Q<kc2fRi3g5zNuP4-qBLm_uS8R(t%#OfK#0QWvzc!rVmejrx@|2Ul9N`HI'
        '`*P%@hjZF;w=7zV^;O>rj*vAb-XRWv9ey>)G*H)(!;9Er5Xz~5bPT4c*m5$nTAtF%sghce<bR+BnD2(md-UrR$r@Aj'
        '<f=Fm&UH~C;gUeqIaR9yJ0v0K@D~n;*%6Nw$?XgXpvqSdJ1JcBps&HfG}5gVQio#>S@lxJZ}1p;f1mYbmob+FZv|<X'
        'o>KnKHHkX(W(7iiV*X5Gcz92jk@_~5ze79U2X4HxOr<xVki@rHrC}oKgtfXR9fqO^6@u*BLIA)rChLyz1m3}4wppCj'
        'YAybZXcf;{T}Hx&J6_(WmpsF1e`N`51ZJzZ!JU5Ah{qrwi|kJ~R&VU@D-4Cs|Lod*hu7>B&Z%4%C7Si)u%(c-0Wb;w'
        'V><JTSQ^34Eo?ryuGM&fgiY}cB4&O{cs$h;BPkvt^!<%mn&wtR{N?M6DB%z-ep6>kZBe4Np1ng|B)KESfiDjMQXF_%'
        '!=K^trRu+010k#8jYC`|T^`w4AD10=knt1WOld_l`hfY_H6X_pa`@Znfdb6vlmQFj-eDys*M`+E>gr3&ThHDo#)~&C'
        'NPt;bodBEur@?`f=eP8rVJj8h+qM0UZzTN9d^-6iIVEKl+t+7vO+3J@M8h($8V|gBs3}Znw=-HikBQ><j3d9ot+}Od'
        'a*!{p=GNi{^uSTx`4x?hs#F@?VEMZ`J|saMk<gSuE#6g*nXxL0N^n;$$=*+FI6)CIm0>spqYbL@`6c+V$K)Q|#d#WV'
        'qnLFa1Dd0=Ga5xt)~|u1wEyg&H~*qr7}9|#p{?rgC!5cO<ir`}BEy<hzWOm1wl$xXqUu+rr)8)W_(LY=S4P~cY~cHX'
        'pU>ySD~Y>)DBTjndk+Vt+T1o0O|l9hVl$&}oT&0t&gNdy9fr`A#Z0TbDm>c(YZ;$gUi>PS8!%|7t1+pr7?VWpB$-Lo'
        'qP6)xSc>Cv5h_%|F1hd&b)`w&gSvHoPCl7!uW>-NNz;<OOOg6h;G%wR`0q_4Qm&yX(zH#Whw*DN<`9-nh~xty&HycU'
        '_V|1;2pid0GW4gbsTlBfh!=@{thQ-<@K%Q0K_%DJqeXrmBIK{tt|MDMIlC`Hy+0rIx!I{53_jhIJF!4xE$#H=Ls@>r'
        'vm=F^7?-=CFhuF3!T&xUHE@qlC%Jj%BFV6WRb{zwBXFcnSE*Fw+85pis{pXZ#Kk)L%VX~YD~Bcr+v}AaH+mQJu|qg4'
        'eB{P%nCje@NoH|~vHW$S!}DLPxEjK!yeMsO2{qjhz7ZX!=wV-hJ^Cx$E=G*$$Yqb$O%D8cDINuvAHVcajzd@I%{nZy'
        'GXi_^ynu4wS_CFJ>$=Kx4U8mvy$V=<pi{1$-b$v?R()bOC`!+C1w9bFfcoP<t0%F<yQ(Ddbu;wXUg%kggjhGH5J;s}'
        ';<<ltWT6^Zi|I**D{^GI!3+<eL7<NXp#8^0)Hhu6;En3?Pa|o@G0kw16s^2d7t#LIV4+Ff2Feb{CZw1%LG&vyc(09*'
        '%W^8^0Q@hR(xGks!gn`jW|QGG<S~4}-YY+`93-9-?o!)IkvG;}p~&ay>b2QaiuRZma^7=~y~h3bB<C<!)xb#x^a65s'
        'z|G#APWpR2$L)wW9-<`LAx+MfgP5zVQMw49g;u388JhzLY1T0DuRIgvUNUzkvQNAyFy4tiZ~G;<Q<kW;I46Ag1p9NY'
        '3pn1ty5|3|17ymP<V~;Y+}yBs;!^plMN8OXD*{#Gnq>XO8<VVG9jpbwzhEfMvXH1Z!Lv%;6z`%!rV~cZvJ4PDqlpBg'
        'APK>EO-wa{hbWs)sv(i#ZmJj&M_Y-}F|Nk-m+o@)Jo<|!VG8!^Q|fMg>)V<<&RfUwiI6mjAnjVF7|2!PAdQ=kYVf}8'
        'Rc+r)6u+<N6W=LcV1D2}g3gt^OVI(-@1dUefAc=$9jq;#o@6q8oyEomLnI`sGS~LPE6PRJsuKgnnCW-dPtUOpz6YqI'
        'Jg4gqXl6G&m+75r^x81P6RRwqkJ!25;#J`YD_$>6CY3yE1&3`^)iMMC#OBPWkNQDB`sZj5C-(*ovEntRH&0Yx$N>}1'
        'ixpY8H52>}4gF#`dT*k&lb7h@R9L!1C<-4$Jsd13_tBNuSID`GIaLJ^y4o*|4#GtAw8OneXeB4S4%bwQ7q0SA83hrD'
        'n^$N5BcjBKj!_1H5p5tui3g-DSEd2;357Np?Yf|Mb%oq<i))zxFdmWFZ1{jW<(%Znb37A4$$-Sy7Ef5*V`z#5icnQ*'
        'CYmIv|L|zNEl^wUb(^XZVMbi87i`RAu}-(w%GlSb*E?4(R^ZZfoz%-*L<XEJ^piqdmW~Mpy_0j11r-W$`dr1XzZ5{l'
        '@t>6EHE??7UMqSK90Zd9$UlVlWR<pk?BZce|F%k9r+U(GBw~uW%euvd9-Rr3Uv5SR6$uee*G_GAC#D({ZRLu{4I}VS'
        '0_APlhZp4J?P-)^jGy~+8+%!`wFc99n@#)0nKTN=#Q};BA<NG?_RA|CXr>;Y+IxMMuFk$$Kl+FNg_!s6lzCwh(N-_z'
        'SS9;dQ7bJqc2+%*VWte6!J3qwl#sspaUCoY-I-VClOT@N|F6|i*V9nrYE_pS;^*(Dy0ZQXg@T#1>>=yEu^#RVr94{N'
        'TRRmh-OFVyet3-u@u@4Olp-*{2@VWe%F9y#Mu^Mg;;#)4kPuWNKTXdJLV`bOUr^iZPN>S__C&L;KXl{|+HT>`WPY~6'
        '1fRx?V<u`46~qr6<1&*Hx(j=)yM#gv4O<P1;lG+&w*@xZ7O6zQI|g@L82XVjqst57_<q(|j@OOpYNrMcBXSqIukcKU'
        'ru(+~2o0rTF6-Lp5W{$t$KcC4rXOR5nt?9{OyoMo^WJI6BKiR00~y{kw)?5Ji_^lGfvWQL{Bfk|a-uaw6A_K5ciDpu'
        '$B>u#3(95B=*_*{5EIH{|ACxyfi6R11$HYmu3Cj-m4kd+Vl$xEPjgm2#w%XOaZHp+p)MvT;)i?%23vf6kI9@<Q;ouu'
        'FOW}n`f3iq_S|3!!hSJ<Rx%KtGN+7Nd5y7^Bn*fPAl{GmC-(^H;iWs8Uo9v`kG579uDUGOkkFN3*;WAbcaBfTCetu%'
        '??P90J)L75X^9#f)7?U-y9+*JdT?sxox#qXn-dcX<?h7aa&B%`Uh8H1<$=u;ExNpk)y?+=9K0)VRr${svy|vY))k(w'
        'bCUmynx*dQ^wFYA`#Z#jLxL{myu0#SI{YTo)AI=~Ot^XLpwFUtpy7e>@eb1o8m?F#PX69Gu}a!$vLZwIqr;OA7+5ZZ'
        '|F>6Zr2Hv;P&>rX*UJ+l1A5QM0om7ZqDPSC!gens_^(v=l_bdkyL~5Ha(P|Q)~M=;Ze9<vyr|m1k7{b%`3LEpc1btU'
        '-sr1X)E>(Z+FlZ_NA%<M@`oE^mPV=DZq_F+%H$dHX2b&u@{kAI2@{=5T{btgsfB4zE%VZ}`DR0CkGhOL+b6~%H7Ex1'
        '<YUKd-sIZ=3tfjXb&@7Y<Wc(-Ng~<#g8`@Kv!~wGVlCdnK{q(U|EP%@$-ZcC#LOUlXvFOpx2=_@B?-WxYSz|Fh9)hd'
        '$jT_~R1*HSj7YE7JhiuO0Q2B;T$c;l(4nyAm{{*BkAx~U0G#ff0^Wjmr`xG8wz05!0;%$6*8+%dZv8kYpqt`A2a?y)'
        'L53B_1LdJoi%4aRD&8|BBYD4E<4c!htSPv!hwu9kIKeC?*K^YZD7Wh-0eA<^Y(u`#Y2@&tgdm>o>niQIkZ{o`UnM2e'
        'eS7P0*oxyHATrl|e>Pnn3zOLR$8~}S^i!$Cqv<V5;NkeKeJfdIn@;eOy0zUqV>g&i7y(P#H~lY8h2urkn%jo~ya3x;'
        'PbgH<)gFX6U32hZk?}*#YmF5npAFCVy-)GdT&3B25Hj`lySxxaXr_+%@xzqXmD;!AK(c?gaVbhbWnV4%vtfi8@L1^k'
        '>&`+H+-7)pw6y$QU0f&b><Xp3xYFyI)1?F>xy=@=v^-$4nY7`P&A7Q5xqh!uIsag_mHl`D7gPSmO{|#BcmO~b2c4iX'
        'N**@SP_1*ot_~L6plV*pMmNyi*SDj+tG1YDE1bIOnC7bzQia__i@FWJ!+Fh7m^bSfjPCIE=`8fN*%9bXiKVImI0B8z'
        'djZ|CC(kcA%X1>i@*J%+tR;efJv#3VHUve&j2bxMKeU>(gsNLkdSuRwiw3lto@HJ96PVuZRmLlTOR{JD(#@(g*4Li7'
        'K@jQ{8lZKS3;VeN9(<Bfe*kF7dAWUK7TSkb%S3@C3DOK-Q@WQ!EDuqY+0%7<%-*j^`KaD>a31hmp;>6EGc6F@V7f;o'
        'IPi{tnIoNPgARQX7gU18{QWD1Sgcc})R4Knd?$~FL(((kKdawZKcK7G%a0_XtG8zUs&*u>5~koxS)ThH*T?cD))&I<'
        'WD;+Td&~5FU_HPQNz^b#+!XaIyCmo`R>Z^cW3^ct91nmLN1|gXO~nhV+(#qq*8yo(?(RNxT+`a8WkjEkt#B77fkcGr'
        'sm>=<?WSX+=HZ79^hr9NQ;5vp*XRouDJQ4@>cGr@Uxw}?6Mx`;62OddG(V<!>BxNK^n+)G&UPx^&3RahD3azS&!%+s'
        'lTI8rT^bz-B_;j++uY$mHgZGXRme8{F_k=;ub!x8Q>B?$=*1qcE@Q4aV1@G06^IFNd)Z3*1qif(D2)|7l#e6K{%R4;'
        '66tQ7iE>al!PIp`F7eb)sh7u)3WU?;2E1frHzYo~%ZpSq{emNWuFUFe|9>3at$)s>M!9-%^NBzg!io{}H*dspPzO@Q'
        '(ME*sx2{;duYQ_zhJI82!sII>VH-2hbw}R7=?N&3v?vx)vu!0LtDht{4vvj;b18usDlB0h&PrYY@uREuhlMVB^(P>x'
        'aHKkg@Wb2~W)V+HS&jQ8P^_OjRiT$J=xQ-&zULXTB>nr5p%a+c?X}a4nO3+DKD0H|M_P=2adeMFxD0TF51JhW%4#ZP'
        'p;9?m^`0QPFNs=}POu0;gD(!zi%xu%uw_H&iu;O&sVbaIZkjWeY~u&7#Vd<!MNWQ!2B>bb!*6H9DGq_}uVtEB`09{q'
        '^NUsgMawo3N~Gm(bb#XO7<boq2fSg5Ti0UKaZ%%CC8?5sR9g==Z8&M+7c?nZv6AbLgwC_Mx#(Xf@yGX|&`gVvCgu%a'
        'TH1UkZCQhZtK(SMpA^_mYI7UYb0l_G-*bz#{sFY_*QjpvYoj!k#Ll^?5rCP(ME+5aSr>F<cBTpp1s(7V30ABIs4Qkd'
        'Bbf>K2@xAF7y&foq8>D353pEs*W*UQv20S0J39zF$OTIU+U2zpl`t>9S_7V|vGKipea<3AL=r}?w*OvzZ*A1YoA}Ah'
        'l{(sS(@Vhv4(`Qh!x?;L`(`w|vdH!Z(Xz7G^kZlx`5u*rZJHq|;Anc*WB|`4;e{f+vBWKprwDiz(8k?ZiRCl5qCw{n'
        '9gEMw<I;ngGd}78?Pc9DuGPIXt_2ez<w<;WU*>m$OWO+Xu2cLinH9)RZ||N38Z~!lxrR;AADCBH-?M$!MBZTH-o^z!'
        'q7P2f{M2dAD3MI|e~N*MkC60fM}tj9j3pwhR~kP$fJRu#_w0Nq)L1Gw?<1X(7Q{MjD9-z**CLl0HtSOqTU~C*^tru!'
        'CVkt_`tOjPEh*t2mB|i<YSGkF)1rhjdmxcxQL@ZHb;0zqrP@o=W!=OhvJrfD3L57lG5^-ROtw%?cWoJGx+f<JDF!F7'
        '!I1yE=56AgZ8OJ0d@J|Jsb!O8@a4ewZXp#)pnB|5@cLU7BNv(6SpdvI^)d%VpOnkGbUvaf;DH&LaH^u7uU=0D=ek^-'
        'U>SdK*DP8&-$Oc%w_RicxyuDJ?M3nYmnS*s-Si;eHT2jC;(iaX$-Iu|D!L!pUeCgU{G#lphLeSvEp&qYeu*O*Y{);n'
        'Ujd)0SYfIrQ2Cv>yc1iPe-!&ylXyiaSlkt7^Qb4TnNEW|h-@CJd|wq!YTvmC+kbdvXm(1|*)ruos)1C3$6OZIvDOio'
        'uskJ|5zc*-C`Y0%2iNkTrv1dDfCrs-Mb~vCn<CpDTzx#j-#7KOiIm0Zp}osCiecuCkdR<%v=N^`z#%KO0*BgNUZYcw'
        'JJt^}OdN9*NZB&{bwNmjyv%`sep^>)@p^VU0K#guO_OI+cd^cG(MY{|Z6y_fgr^l>B$z%c?(DgCD?P?Gx+tTdi|lHq'
        'sVrOpC(&SZz<!m&S_^h6oz0>Nu_M_<&aUwjyHf`k&Qn%7|ELj_K!(kRuj$de^r?-hJTwFq*5>eO_X*f8k(S$+hg={c'
        'kHxAtd<j-fQ+O9o(`|IIf{==tb~d5Ic0{E_t_+)k{4*k-ZAI#|7B3B|3(F68qamm(DDc^0&?Pt_X7iGHhqQ&U3hQn!'
        'A8_;~x)~V0jLPdSCF{1|y9zjhZq+jY%$-#Og#EG9<v_VuKsZ){%_){~JOy~yK*@va7KvJpho2B%<8R9K!bB#)cT9nU'
        '2@C<M=B_8d*jWSZ;0u#lTBy0vhg-b-h#(vfRk*?HQ=OJa|4&+ll^7Db9dP1cu9tMKP|bS6XOvyfil0uNF76<oX+F;{'
        ')EEqg$RVkRhiX&U7YK-Z?4vW_1O%Rr+FgFraasmR85}^>1G)ljY84sc!alx<lRVE}YTkp|UoxEJEB;+@>8%v)d{+pY'
        '7>Sfutle0l3$$)>u;$P@673K=WoD40*V#O7CCNrYM=H&9<S>T@zs63I4a=VEv0H7yv&sW=B;`b0IdS8^I_>Wr){BE|'
        ')E1?i*uUidLNE)f2b*>PL>emBew4ub1_G?HBPe_Rn8zIb+KQFKr`Q~JW7w^S^(h_g6rgRQJ0*%RIP*J;?!R;Rbt=ww'
        '5-!tyP3c~e4i`nsL!>>Djh(kYdMH{lh*@8>8IJ7`k&&rShVD+cBV@06JHXCu*5Bdmkt<@QMW!|u&(j9Idc04K=c|k?'
        'PzMd*N$K3`7DhE@lW+3bgRlkyANOzuBeKOLW0kXtJ1eYTq5XXm$L(=+lvc|&nSBl>QcIrJ%%Hb<r}7y|?iUt^7CP9K'
        'V+}LfBA0jZ66$;{40HIHdTw74i}df(AQ%Bf;VrJ4rP`?-3~^onpvu5PkK1cqf<y{4Yd*&2*7bLIE$qpkb_hYGbyRE3'
        'l?_4(llD8^J~;mITro^279_n$LRn^rSp1TtZ*fq6=^{t?d6_;+8YXZzE;BFyf+YxZvWuFrjJ2@k6CJ52vU8fHS_HLZ'
        'MnLO7;AUg>TN_CqrP8#C0nO6#VXWe;Q|qlb1g})r?+kiMExGq!e3t@`CeswKNzH)Ma(auzYb7RvG4XKoo%ypu+82@0'
        'Rgk^=yi~b#&$i%c(7HZ*f^C^8`lS^9_1t!Kgbt^6qSm5-PpE<~frT=svE9I8!2DNdZ^M9kljejQfH*V(&`R+l>#RRw'
        'In0NRLb?i!#kKQ0y5ZhwkR!W+S<}-%QU*A%>n{ZltkqYMzO_`L5X!i8&qIDr#8r%H4fV8M35yshCZc*D%A(gt&<VL}'
        '){DUXVR6WbK>lTzV114nw>|j>akPXTN~52qh7r!*-u)zW8??9s;BBRjR&tgB`h&?uamD-KE1rg4SHPF-#EwMfOG>)E'
        'nzInvTb=*H>@8GCe~;aUhsQ@+Gr5?Ea-%cY@F8-Lv!jl@Z`$sRyIk<IV8nQRx-Qqf4rWr?`o5y%p&Pl<6Smmxt<$ZF'
        'd~c#foqrmyf)IA&5D*JVK`_R38TG4cHQ){$ek+co82lb+3iA=8fY-^68crB9B!3Nebg23}2)E&IMrIf*Zh>|?`)!NH'
        'TeKse8Y1r`Ez0}wL<5vwrF^q6;vWRmyn53i;G*rhWkE^mOg|0d*gF(+l!Z+3%3#N4QSpG?KPo_vbfke24;177VgJ=w'
        ';R0DIr?P(hCCGrnUfVnNO8RY9|Kx|Pe_4gWOkM{gO|ylXe;U_O)#hC+F4&KwJU?-)vwucXpN>%@EXaFnp}V_=BS<6T'
        'KC5!F0($-DlVG(85YJ|Ia$YZ|<+SO#3V3c&_uGijGtwc{ff(6+2C&C%rWM0hMr;b&%QXiZ@gqxd5MnV?rB@ktkWsNB'
        '6E86eOB((+MfEUm=GBrMG+l}V|4dh&Q=+hXd^`X*==Pgpal0V>;{A59MXDl$4;TBY;M(Ds_J6J=kdqY9Vyv&|uum-t'
        '550h3Jo0{VgN6lhu%!g@{{LUu6Q4JsoHObiw=@x{;ckK8$FVNPFqpb5mA#<J>c`jTWar(WJZ$#HzLh{iV^wT{vr=sz'
        'FY^i#MXJ#F?oZs-kLHYMqlIviqlj!;k5%PiNh1VeRHZ*Nk6vl2xyEBc4hyu}>5Le|ZthWfP)l}(s#%m6P^&d``O4*('
        'bifD*G>c)Cu2aT-J+=G0K)4(=$fylli-`%ocon*JDC_w=k!I+8r&Ml3rx#okU$zwxUK$KwF)FB-8PAsF!tzFkLo8Cu'
        '0d>z1iAPpJ*3RTciNpm7lB4d_9z6<ZEd5kJFVG*!?Uib;t0Mvf9>L?Yqe~I}5LRmAmVlI9dJW^c7|c%+R8w-k`kD&9'
        'ji+?ro^=Q&4RWcm8BqODRxbxS;x;7SB?egC^1UrY{!W#cQ<zFqhOP~>=H$vjWQm?L#|$zdYu*Aj8A_u|V)L`QV2)^l'
        'RjTyWvqxST8hH@ZOv14VieH(bN@d)tPRk@>@Ir^8OA>9n&IFl#B_ii>NOE)lP{wi1-VE9~W!1Ae0?-pdIC0cA)N@Pz'
        'G%jB;hL=c7G+ketS?GI^T-$FoLl6W9tkEKgI%A20tu;{A325~sYOVD4J~9|$xMGLz_$13UYrt@cIh|W}ux^fJ674g('
        'W^?V+2C>T+QJ~g5-)x*0rdko#@tqH5O^den0CgNTGzK_?8AhTF-?S`5_parK*0NvTkz`0`e`Dv7&*~mE8Q&^}2XMxY'
        'vj9;N1B*QY2h*1U*<vQ<y~=YZ;DpEfGg7iQ&Qht*eos&OrYrSSg7Y+>w8Fw?r8ZcF_QwP+g%-k+oOZQeW~T-5atxRA'
        'PriFbl^E_cRzJ0lr?4?!=OYbGD!|*`l?@0u<-Biq-gO7Th=w{12Ftj6Z<*YKe!7#6_I{jCmcXv4b%{KKKf4niT{?h@'
        'tW~L>gVIiX<xSiXsRrD;^AhzsZQ!-MBH2a<k>F!C|HFglMc%PUfSem(IpKol6L6YN!=$QwIO$x-So8&gmJ`a6zvX`$'
        'sKVfc_gZXyS-A`CvzW8jcd(XQdY30so{wf5aS@#b7R6}|k8GehezVbm6o<U8o*+8}<dOgPkSn_3@776LC_oU0_)f!O'
        'QIp@3S^*Ey|Jh>78;u`MAW8dvOWsV2*n)y<zw?hy8jl$e6SIUBBAVKlu9l_^%(o!EP`%~yJHiM)Lzd#na`lU~=$ysd'
        'Io@dD8HEoI^){$|x=4UcV}`o0>NBRP7D0vn(kE(yax6;~nc$Yh#TJ*);1b3y)5->GQC2pM%QJN^KCh9DAyZYx0g0)T'
        '-IU|}r;Qi50F<%YI7$9~^Dy5y38xST1Ih^dBIrI0g#e4xUniVo4^MKantB#;Q@Qu@+~y8{Z7kAoVCsy%r%A$#FF!Lz'
        '2hYERua&XB!e0N}j$%(Cpf@mhpmutL#tPfvBeDLI8=_`<WRSXm+Y+J)U-3HRjFgoL;)`aJNnSKEm;cco9=joc`MU?6'
        ')H_yF9c}<i;cY`@`m$c=Siu`bG5poEODahDlPPixwunnt+II-utU<dJ4ZL3O&4`mTZ)yGMGEm*4KZTKjznF2Wl#~ad'
        'w673cqs(a6TFHM-BN2XS@aqy2Ug<DC4jJceTEcdY4<O2#t&fN{HTT&=4WbVCLve}656cm_=it^*C!1$T{8zL5h2==4'
        'm(w(a)Sw^l7QqL$5+nWm_s>^3du0z2^YRj@`7~WYh)2$EDuRH7wzb_;Hg=DxK)QMxR?_W}PjIrh90eXZ1pXnIgK8#X'
        '(3_SvWP(?}b^}1pNM=pUnf1pw$lCcS++Xoq0$Xt`1y(>~)x8m;G$ow+5pp5Pv@v?=Im(FF=i>fiAaQ*9OusWeqJ(2|'
        'pkxf)jw(EM%~Xw1%eon$T0b0Q$~@$N?0D416`bv8KC0G_DMbC7gK*^EzrGP^jJgD0L(vKDmNH{E{VIa^G;v8#aF0~3'
        'u$RvKgy&16MmMuQiw@Njg*TO`augk0d(9?b+@HOetVcX2v`iF|N8Jt%E&3kwb23PvT5YX7ZBMd8MdW_W{p!>fdUuiy'
        'yOwGG5gWv_tX0qni?Kq=JiYq&b#?>asoFEQ-(O!jKKUZqQE;%8ea$Y$LF`RQr?4OJb1lfy7+#o#Cg;r+C_8mX(9Cz5'
        '7~}HYVfx0|KE;iu9HJbwez<Y1CofG96o@LI|IA$71*@EXPLz5Qmm4JXoGhLKbqanIxERpooy8X7Ws05(Z{5mvmJB0c'
        '<dqzs(z&&lS6VQaM3*Y|F6~_2VR8LvzBNAET+6ih4Z<b%eU@6g!L70eJ186WL4Ct@3kL7#V@0xhx{#LeU{H!(`Z8jK'
        'XM<*ny`yGZD-&|q%GN~U34h!2;4LrG*e+Gv(xs^yiR$__=3W$y5#@-NG`kyTYN`N(|4k!+sw1w&jpRvKpZem?3EO`)'
        'XWR%fZVCqx*w@uekG7<zl5xCC^6Zf3^0QCFw?e)Y3_xinaDIM|gE7|E;lVB!piYTi4$68Uu?wDGBP5UOS-Xxm6}$w6'
        'HpU?|RP$Q27f9GvAJ%pZgD^tU<?;0=$G9*!<(o^w)DcOzR{Ewr!kP&Q;*BJR!3e&VrVlK({}SK6PRsR>P$umSCZi|*'
        '`4(oJM?gRhFCOpQue%o1{aQnyALhS5ZDXJSIfVf6uI&lBACe{^m<A}@nV1anX10d?*I1p9-3KlS-)-!C-M!By=`xN#'
        '&5(Mjkfrmg4GS;3jm3G|gF*2BPS$B_fW7?!duttcFCy@_(k=gKfKRh7geP2N`%mrvz64YWm~Bl>>R2BrRgGKkS8~iF'
        '$m9h?C8U7@PVg#Gusb<WF_JrGS-1W8m5x_{=s$!*x$axVm?4*<=*S{SoWbKC${)rT5vK^0kM>Cbyl_uyF#u@C6href'
        'TnR*Gx4Y3xyufGr*bwm(PP7CK$>a!o^x4qG3r~MUEbPO!KF_<t<B-KVBUqSXnSZ~iFL5#N9S;7yI9%?Y*!brnlkZyY'
        'vUlm+JFgk_?9Y_COWj~x-G`6P^&MDpEbV*I<;?Gg+*2wQ4Zqk4C1P-BphBLeE4U6a5Bk4S&FHn5u7WK#B9HW`Nm^6s'
        'JXp6)#K0g8L8ytMz{q#Pp=^^j;>*YHo3%raO*<OK6qI*$k#u!6gyht9Njo#b9n4Eq_1L*kS*pq8T(E`J7hzLCfobnN'
        'v2`w~)bT=vz8&9pP^Z7uW;yxqO*CiUxBN(}t~0ZyW)&VM!W3toQ5Eo#RU=?$W*?xm<BdUPJF#!){jGePLi7eRT<cmJ'
        '`1o*Yh}G}j`FpRE$eftlHYk5>iS`__Fhy=LNjaBvU+jXYu!BKkXk}g$T%7XI*usCE9i7fXZ=kW5W39_gjR)Tcj14rX'
        '$wq%A>&irsPAFmF)~u4eb4so5(Oilki|($enMBsWI{`fg04LI|P%EXdA?PJ`W65!6hizgy*R(+=a~c-#S8hODL_Ec~'
        'j#s_%b-^m_7yI|uhwYF`Juow%tVazXUlh90f9=7^ZB&8MBk~q$l_^}X>agfp6Y)k?&ni!tOM)a5VxkjK*)~KlB{d&I'
        '`f`Twx563*@NLO56F5<}#{Z7!57ZwDky;sdr`dUQ$Z{BF>1J_|!j6S&RXV{o*4N20^y21!c72`Nze%vB+>7)&v6=p7'
        '2cAOh0J{$wS@=%!Pza0hQ?B1WdpqQ_%M{j}_9{i^NSHyos~oign8nwIX3)|_6DzD1ccMXLQq7GP=?)V6E_eQqqv&qj'
        'eeUYohxv=*J2g}9&rfHJ&b7=Z$*K53cp1WsqY-Yt|BoEg_9-!Z3(j`42>FI&xm9t_2}}N~^pwAw7m(=Q2t%Jzk5qN1'
        'WrEyZM5`6!*3$rzDWBHmBbi2y0J7e0V<qflsKW|5cv`8ED)&mIa&*Yy`df5xL=4j1Op8xtdr}4r>H*^E_NzxHBpR@U'
        'jERQ4%nV66P`7*Z+knaC;ZX2Et<&g?3)X@V)&qZ<Tn;UHCw<%gQ9oE>?B^a;(Psyt?PDYk*})_i&n#@Ys%t7A(RE`V'
        'oy&P*TWm$3o36sa5cI(&@8e6Ur3F*?{lvO2^#yYOycqcb+T<GjgaO6&(;C(%oSfX750vwW{IeTr4yuQd5!Q8&zR9WD'
        'BLZ$)DXM7=yqm~9Z2zo{w3k`jld9wvD_G5oA5~L6H0oeHu;JQditqv`%Wm=;aCr4m*Fz>l4hz1vd2+Ff`?!ZFG~1l2'
        '7iVwRF+E^s?p}PRcnMf&8+{29m10mmame-rHMa4cVcnJO5A(0M99?YxW<f<M|Ix&yI<rrKfs|PY|Ca!a`>`FMA96qc'
        '0H{|v>h3xDBM=y7V(gR!h?GuEHkoyW8koPb`#~GpkD(&iM-Eh1z5wjs+c?wp>)Xu&^T%;r%LcY<gi=9ardR2Gil|+K'
        'EN`H9b8kDqzr|U{ox}xv^pPZ2JMLm5pqJ6sUoE&vX5(x-evY_aDJTJpjoazg6uk~8PLtqDNz1DDsbd>9$u1{6gB0m)'
        'C-&Tny_fMi>~ECH?(yH<7AC>hl|INxXYED7aRMM7`N4rufBeO#KqQn^cGU$(UQv5#PGT6SYc_xogNG}{51GaG2#-#e'
        '0_q;VLC4GT?X9Z`Sx|SNeWd2L6hV<Pl+`;$w%`DupxO&xUi0(jl@+iKDr<NpJO1Scd5?tr?yU|`sE42o$eT#!6{ZNM'
        'izACPPIek(5M%1@wgUXSj+5~ICtXuZE1<V7;Xk8$`{e;1Cjyw?k@Hnv80&-qul)61HwP`I?JUkhPFOQasmjErFVbCn'
        '?Cw}kv&YAH?-LpFJBL6Zg9}Cdz5iB>V=E*%Bp}@Q5iT2rq;SgrxdUWO54>XnbG$+Xqy@WjW7^JI9FkVr^3VY`5`V_0'
        '&QY6nu_jjxoQaK?yv+u%ZCaydwFmu*b34*=@>C-OwD;lO&X*3mzW$1?l9Wcd0jS-p``8q6`NirKa7RjU)4lWQG_v9g'
        '+v*)vEtwd(DhS<;W+0p;xNE|55D=3JaC-<Ok+sH1MQ-!0Wv#&}7JdLo6{_21IP1k}rWZB8Ofbp(n;TgIzNbtro!cb)'
        '{y0f|MWy_OPsa@{um;gh1)SeS`y*+fAtxeI5qN22ag>s&6;&a*x$}pe)kT?qk6z@Pfn`O&<WHeq4n5uB8fG@jb}&II'
        'nB^Z-j}6}F9?-M4(!rKzD&#?Z;JMs$7}zaPvwgW>sAA>)dG#}1Ulj^9sCh*rbnap}+I7g07D4e$1j(&`G@;MlwHl$s'
        '+gWGmkX>Sd$$Sx6FMYvNl!Js*L;9wTX<Zvs_@U4YL?-O(x&J^4`7{mNX7Qy`IfNTloVnIV*rW2!J9*oRCTaJSgUi8P'
        'kr$dEdZ3oLZS`r-)LTi|p>|q<x+nZHZ+NheuG4KCmyiC-d+^jy2kqB)n+%~{6^lDvy3x#NYF+%BA5u83U>e0(FVYlN'
        'l1fPodhPJ_&5_#iV{8#>wB7!rc6UN>azpS)KW4HKf)XHHJNYuAl>rWzE~QeZ*c2lZuOJxEvOlPg`!?>7!vO`6&_w!>'
        '0o4e(|0_-KweEWk>MA2kjqzn%QMZ&<_l=p&{dE4U=ehBmc5`b6o-&>^viATU;`W+9VG$ouIzN)r87N<7oIU$;xKBUu'
        'vLlJvkJ)H+-Qh4&;DlpcM3rGF+YsWFU$w?K({vrq7|bl%QFufz|MFyZiuvoJC>RDi`?&D5X5z<``n_=)>gklMrGmq4'
        'Gg8Gm;>d!%+!(M85JMN#L`t<Ve6QpDhx{twzaM3sr(0j!IF1L}=x}$A%u<&)rGwYe;@Hw_SL}wA8`n_{grfV3A>w1n'
        '={M9UEi;IV+0&D#szt;<?lC>!Jq>{fdN>HdBE06q)yH1)i7s?1eClnO4%Qc%S_XV3b;|svi=jy#1m(=w_k5`nkaed8'
        'N|#Rmwrfh4iodHW5l}c&qPz3hE}}`>kjkstuP*6`^-^1-fV@fj@-TpYBDiau9@}?kpFH&&>tZ-1pU)+16dqjsAS&;N'
        'ee*WmCLwd<`QwO-DZ7B&;o<}n#l6Fnn)FusV6kl1;lND%MfmR0D@MSjX6)AYt3MSG@s_iC5s8|WBTrO8a7i%P1Xeh}'
        '?Y1hQnlZ6yI1)tyT4ylF>Lf3N1Kbo67#Mn%ZTt6jCRz?0!nQVs^V%G>ZD;4|bq!zFQ5m%D=*o&0o~0_EKnJhM<};!Z'
        'Uh$Ll7Teajz}Z(PH}xRPU_RDhtUD0g>GYAq`s^fRU1ZDdrGusQhb8LzT9A`1{-$4)uqqn7fVV1g`t5{>Q^ilyQ_;(V'
        'Phw0mZ61kYvTsLwu|9CFaLHQyo&B6X3pBHE3ICt$VzvYdK*De>>X=3i8&_b29ZA1!1Xo{$p}I+pN_14Y#RUQ7h-Jkp'
        'Y*EGI-j<+I3?_;dU1R6#-Fi`(b`yQn?I8`M4CCrn<xBze7AEo}2N$=`=JfM10`WkIrBBS~`WHOe=2IZ)rq_OINPhIX'
        'dCXO%G~3g6pg*19HN8HHQV}~C2NUKhRqW}dr0)lZ?<*4JD=V10-F0Hkltx&k^*<cEgy5K|m9`nY9)Og&lMDsOkUeGz'
        'acVoekVbnX6yQ1eg^1%{-SOFNawEENT)o5qJHB(7k}7y>IazF%t|EQ5_5=zIBG+dxKMQJ_fY*06M*HfHhlAVnFzRVM'
        '-~$Tl@f$Ta4C|o6=j|?z>>Mpj`AIiMfpN6m$wDfgXLsc`&t~b0nYaQgRzbkALE><7IHk&;^`Yt?Y<U#fYc{oKEEX<G'
        '(KDEy3-g7#9u{V9uqhFA32y<Hhwz6J*Q~ArfoF?})CAM&s`qbil}xCTKrqMFOA$Aj_f|*InHUFJQ@|~Qz^X{=_^1a='
        'P!Z5RL;#@~i845<lur~RUYI2W-1Rj9LE*sG%P$$Xv|&0$Rh)+NGLx?BY36$`fg2c(^O=ni!dXc1Y&xqLyKt#}0QMhr'
        'bp1hy1-+%11HNDcSF|bo35`6j;YX%ily6!~Sz0LOQV1!MS(zLR5*|Vcp=?#9RVtM^m?S&RO+%Xc@2VaV+%Z7J>J99l'
        ';?yqetULYEcnVgar=~AM{|1cZ9dL6)aPu6=Htx>AxytY$w`79}poxi0TrhfQoRTn3_HY3Ni)mbdBtt5(H|O$0fKi@*'
        'o1WZ6ijsxpwV&BMUt70L2%{3--u4TqvXS2gt~nuWPY?#>_gpx~eo@DdXe&@jrh-ASEEefZ@+|D<I2BJ(vt`{{3d}Pm'
        'I_vEY;c!sXZur<d|0r`pKaYSejM-p%(yYumj}e2PIl;C8w(A6CV|b$k1rVyai)XQ_bamA&VW|47&fHMIWbaaKt#!~Z'
        '0bq8r)J>xuRj@>}+JSP+yQ_gLJ<`m6RGxq^N~5&ijL{6qg<>RjjBqA;+GaWnaljx5E_l;7eAEq*wHO5CP%S4loq|#_'
        'UEKBLi~H(G_5lP!(ML>ij~7)psArVSa>U14Oax;vj)yQX^A9vS=vqejmW-y)HxWILgf1STu}z~-rbkGW{{P>SI|)UV'
        'qRl8dsyg-(mPhOy0$~`z=BFN}3_`kpraNLUbJDZE50xfgnF~=!UOY75R*Y_-&bl7Ed`EN>z&BXBG3>9;UE0W_p2CBt'
        '?gIz3mZNVM%jKTcR3}D)9XXTb(bhrs!W8laqTWS{{!VVoPojl<%B?G76<CG!7wS1I;FExL)V3Iy5^WA=j!|`GXrQv&'
        's!?+>q1~gJ)5D3pWxw6L9lp%L(d9K15w%2kEYQfMqHcjSXqhh}Lxy|yU>P;6X65ja*V{@bDe~IHE##4DGAS6!Td_u`'
        '4U%{vDKE`GYnnm(`QLEI^`;ISLHqf76RjdUax|+#qfz2w5#P6@4pZTxsxc=*;LXl)taTT-d@k31;XO3Ff4hbM{lr1V'
        'u(H18epLuy05Zq@sqTy}v)wadh6|Id?)esMc$F~?9=QYGm#pI#%hME_pW4iP-%g=&q339FituoKHzM{urTZENW0Ct`'
        '?&7DcbD+n}BMvg{9Jn(=N)*H1M#Vng=9z}mj?+)#rtuFrq}p)wR%n)8TKgb^K>zCr<JYh;*OO~Znr!TYn<7Kl)|D~4'
        'F6ZQ!;D048J}C8R-ST@QQ0lRN?*jH-tIRF=T^FoPRJ9t%SP*q<!}4C+VttWC>RFL67a?E|G?zN^!drR}E9zO#B|UP+'
        '%rZ#~HEGlH6e0si>y9`=scahM|1PYPwr~mo{(nhf|33Z*3s7WG0#nV}W_urYFFO=dzkCF63*V9rJZ@w-gwaQRZIbkl'
        '`sTYGSKXv({)cW7N5zuYx6kksBUXw2c$N_2CmGPBJu0zA8+lw=<b_m%m(QORkDwL{>cNj_u}1MyOqn1!o__vN3&;{b'
        'cJo&)yzMePjk}pCz+U0UyLx$IxM?BcF4r4KpnsH50L7D2{9)j-Zf)!J2m~#8c(Y$Z2nJNOo`T4&VRf0jZ50#pc*x*i'
        'Dq$#U3joNhC>E_uQK}pg&&X2-6SniPT;fyA7U2`k_}L?9mIfn-Gi+-4$bv*D3`lk{bf$WPtI9SeejRZJu@fL=NjMB)'
        'kx>_c24S(wH4EY^!Y0IGKIaxR!e6r8`o>|`3Wj}Awtx3K5rF7~E}<ezTBfM??_L_ZNoS8cZR=H{;@67-f2v`9VYpoc'
        'mp~{ouK4RX>32rdL%4v_>jWY~9Th0V5zH>Fjb`IV#Fk}uUI1--M^FQ2?Z0NnmEKnB;X&)aG9RMy)El-DX26-sG!p|z'
        'eG7^=?iK>v1zO7)zy5_a?iZ$hBB@0r|5|%??zX`%j_NAhl`6kU)2h_J5UjYhp9^9A8lU=HaDFD28{5BMb>tv|H!+|$'
        'ORBSDigCZLia!u4rFG0~O*Ec}^Yg{>ON-6-b6go|w2l#eFjb$FJ)ex;p+@=%3%IEE^W7Fv60||Mk~Ic?r%N;}yP;lA'
        '_Eg*|DyuJtk1iNuvj2%bwN7{@s9uht@}B26&S)0K#h&$>GyETE&(IAG4*^xlb2oUlji%xQ>jG>@i^FIPnOPJhDZ_%d'
        '*c>_G^=$(LHS+{={07AS?E%mKie0=Lt^*Z=L=vgWpK8!KhUX0+A3-Uv--5o)z#kIvK=!Z`S6dZ;W9|%V_;YS&YnBIm'
        'sMl5$-V%rX)H#K7_Pil6q;ywOigjGM$v@>~UBcdi#u|}zlKI2<ly5z49Zd9u1_bt}BSMiKf`<}urPsOpg-CQ}Io@M8'
        'F%Z9uX1S83m<1JXg!mfYXIW08fcbk=lo$y-yGUaS|Ct218v>dRV<eT=>(n+iiD54{)A<<e_V;If>GMtt0wKN%_+NXs'
        '-9Cs7%_}_Y4?0>TzSTkFnfsq7+VJ?<60#+sGm0k3h(B<5GUf<(prf{#bijUBQRI2dN!1%M&NN&SpGgR)hy#49k`SH3'
        'Ft}>b=o=U&w=LsTDN*pSA0QDi;px==<o5gs`{QrU2d2Ez8&5fmykgJ|^TZKNe6!A$&a>d`+Ww;)zVImQGo!LZD|O$D'
        'X4Fk}G>l5HrUd43GWUBPVA>$nNR&ov%YIlJ0C1r-fWB@W`U_0ae!zbtw&Z)H@IqJ0=eb&rJb{9XYe-jS;7-#XB8v@h'
        '=ad3z+?Gz2g)(v(>Y2VcCeh%W8LJx|>Pi(dd2y~(B9)hP^v2_HF7rJ62!XIqnMas%P;tD#=B=)D?ql@~Y2eeZ3t!cB'
        'zUhM8q0!Uq|4!@|OJN}n#>o@G5@4mX<1VM1=tgG6_YW=&rqdYz;%p{Z0;e=1OqOJ}0h>?Y1>$rNkVNa%C8&Kp3s5H7'
        'kdD$EX-Yem!@9Z(93ojrSdS`Ecl+cKr+~<e+S}vR=2a{uk~aCC#cNx*&nCriHT+*T*dx`RBHWfwO+g13el@;&jV9R%'
        'VV_=an`=g^j}JLd1+gQNZ7L$h1gzRA7HN{8>nE{4=Ox({4R|%gSVUnkImkT$0;4h20m1jp&ANMDfB_QdZ09TQ{l4{='
        'sj;qe|77gDuQbc5iu5V!)A6Q5^cbS}-gu~RNiagW^eAhmYSaXBoeXo-W;bJ~l11py)Ubn~TguD+h^XyTQztfD;-DD|'
        'Xd0CDDXW3||GN4Sxe8aVVtiBq$dO2^STez#p&98O2tWN8Icr!g#WH@tc}FouPO}__vVBH4kI6ZIp-P*9CqZe@KAgT9'
        '8ZTXv+QTC|dE>s@=?uS-c*!>z3)RPj7Eh1luB(#ae?x9B!AT%af~Vmf{^-<-xNiebo$e#k;}x>4uE3IH#(1K9EpRLl'
        'piNxrm)CALlQ1i=G<mWy09h6dB-Iiwu$KM%17f=m4sT4qkh@>f6$t%(mMNJogTp&=iu~Z0;Psr~Uu@@p9&Ck(I#g+r'
        'B^|m>70!b~yemQj{NRw5_QeD!7Q<Sjiq=UUKLs@29Hi~8Ae1k94@RkQBFJys)I}otCtnQXTG~S4iUbAfk&zb$a5{Ny'
        '3-WC+9142I6>0qMNGKQ4;vot!9k$71sXU%2O)a*Sm1aWe!lUvy%p?Bch|hpp-m<f^P&WDiL_43}&LD-FNfg@_8_KEf'
        '?9$HC?l;6ylzu4#f6|tnbyLZZP<}FSy%;@f-UzM7%Y92eh(bo8+cGPfo|V}x`@)$|(Hr+F{*DpPk)RM2Tmep5(k$VB'
        '#NXvoGiqDDuDhX3a*w`?jLHvkQ*9}~lEr=ri5Lk;aBkbhW_G6cz1kWrwAVkIar)&Br-NEPJRNXv=_B77EzaKgSo@Ma'
        'Lw*W4Uwr$_R_+!8t&EB}f0u+}YtVTSK+10by6~^<jaPlY(4rA!eB<xaLAy<^dWoz41_P}i6cB^~|33+#;4|E#``Rvg'
        '{CB%j<;D*|e}N~%&~0*;SgP#t8=xl9A>nQARjV=F9+FRyz#x|ILGAZI`de>j9oYv*_1zLCe?>7)CEP6vowH!c)Vg>O'
        'x@LoML4WVD{}~3N0?m#%-aFqhOue<7O@*=^0q>dV86T9RSOblTXeR+;yVn|YG;_4Z=iHJ_)%e9(o=Z9dA3G9eM*A6W'
        'ypEs4La!Ku=fzh?jQ`27%aD&}8$QPJ%o&z$pEYfZuu-W6$diz*phk=mr>p4(<6Mocket&rEV#4$<=*nhkUkx|*W_Mv'
        '54*U+K7Q{qk3v@HjOZBol|C+6@}2~~qm+61*ie*jM`kbt?C-dd?TXa%OxcJ+7?#b84Oi>R1abypwLbF>dr>){t;1<F'
        'gwU$&%uKVApE#6m&NRf<h5HN?^d=E^V3Uc*!Is!{lE<C+Os2DY6d?vk3ip;0BJEpp&?;Na+^{cgmml!z&H7C$XYCEY'
        '7SCPTZ5u3Hp<o*?-`6ky)%AEyN`(5ODI4_O{|y>~v@?t47(!+#odOtt?Wkd@@1>O^xh{<*QTj^C7fi{T`f>Boo_NIF'
        'KIjBKJy>4dPzN^(C4_XQ=%n?`eV^EmDd#9WxyWfd_II}#aHTL~1&w^7c-YzI7SVEs|1AD0evjzmT@9!um<k^q^!v0E'
        'BcsOG(L-vlfkMS`oy_@F#eH=n({+*U=7`@QTvSi$of-evoFrwyRxUxun9bVYhIE~oVBKAT?~ldF0%SrkLi>n8Wpo8~'
        'B$B>T1))K@H3u(H$sIkr6hw#Qyu0X_|L<`Retx>aSW9vGvui1S=h*Y$!XRaMp+F!zvKkFywT<cC1*4Me4~+I$p#mqI'
        '^VDN^Og3;khUkB_LssgN(vxy{$ca{$d~v+ms^Ru7B6XBOuK!y5urjF?uXR|wLVRr4(WmfD<jEUo8|QbtQ8Vz+<lHIM'
        '%C)Gtm$MLim}o=P?I61}V_)024$XhABth~lq7#%84eT%yf`+GjkaWp0cxJ9*!AFqtv)v^-&J{oYwD34pmfNCawj%gJ'
        'cmu{=FfS}1cd#;-&Z-o!lGrB>iY_@LC^;7ElbHVv?yI4sKqUc{HEK+InZ8~YP||<gb({2f=%#<e^PCZAM>WMJe-vv<'
        'cqI)2_3hUx$4e08@(z3ln$$1S9l`H1#Ek`>0kkkfQ#&4z#TKhC$oZmZES~lT%n0+{$xxc}fNWy6a`~ieyKv;+TYw7b'
        'z!Gz3jr*F!Fk~<Sz_t){(nQ}xFH4bW)K=>~X&tZ2+J?s<-~kIyi%zAut4;fzp-b1Y3T0o75F`Ex3`-D0mn>v-j^@ew'
        'Av+hBjA`DKWxVaQQx|zg4X!a`2wdV<5@*Xpm+D}uei!mTz}L@Y+k#qqrmNE<&43qB3MdQ|rE1iPy7Pa?eku3?%t^FE'
        'K!5V02Fqdw{!2#gckL-{N8;fPG)JGKOUc=b_vu)tQT*%Lcix^Z?NU%uuM;>oNC-bB*r#E_V}t{N#iapQB*!}k$7Ey3'
        'MLmG!e8)W+HMJ-~7>q>$isB-BU1-YXmM$XqLHJ`fGwmPtTSj;I?7#3nds&$;l|yQq<>cEWVa&9+_*7$*k2LUVRQi8$'
        'w43TMku&c;c$iP-<Ix&*bn>Wf9IiQ!beRY~m`E;QJSTqdPhTo9P2});p*=RvQChFV8usxaGylh22r49;4M)&BvYb6@'
        'c-d{qJFFfI-K5$xAm${<fLs$Bpo=!bnnqxJV@3+s#F72+US{O|Y4*$_bh>mZx{%rMik5y$*cHi_5wWO<{D=#5O$h-|'
        'j(8a$4?gy(I^%qbQmaMwSBU?f?a*a*D*@ngeZ)w&qZtNbA->r)4UBOuMl-$Fy22(>TzMMBu2t#=IT;qF5Hvr?scRO~'
        '@9-p{Pm;BPW3&@tEiV}8+htZj!Fz1`cC%AT@o*!x{jW<iY)V+N{M*#Hs`gfpIs)8L`q41VjwPWBfwpb3EULn!`T6oF'
        '%tB{uwa5iJYGc8Js>z3GPcT(ZGV<Q1ta@#&-U<>xmHIdBHl1(=>nCE{9=#@z)wrP~Xb%cMWx1`bl+x($K-chc2rE4='
        'ulQO1A>GFOkbL{RdVQ!(XDL-7=~ky|`4W8<TVcJd5p>Zy4_PmE)Aur`2K{0A-BxV_T2R=Y_!*w1<cs`~;jb*OQ$b-}'
        '>?$DSkcm59gw(V=kdClYGov!D;^_LeP2a5L7bgn|*}hIoYQODA+c1!RfTM)Fj>L2I9u|}QRi^v}HZsn?9=}8>@+kHM'
        '=B|&ePU{seP6Z*v;Q^O5(rdXvJrX(}4nZcVdj-$>a;|2+op}6w6lmLt!b?8+&q0Xgq0EOFUyN!-+~!7V!^Uv9RoYQO'
        'C_UyPVIp>^9|{17Z=k56T%oKUyon`6HBicY9jR{G*gHQ#e6pN9sZ$3UlPbi#cMJEy#lPqfwDxq06(M=xdm;f_Dl;Z~'
        '?TEm63;oo$m9{NpeIzomBZxG28Vluj+FD%kbj~o!jK;rpTk#LJNNi(gfCWNe$o6sXFR9jpR4F29uFcb~&LZLKeM1N%'
        'xhr-P*N9w9ynC}Deb8$QEMR<j-HFhNLp>ePcpi1$fua<|X>4-?bB<CMinUd$SskrPoQG7y;GJ!5{oh3|vN`vr06Ktg'
        '=#0<oYLLJD0iAZHiTmk{rJ8Vo5bodIxn-Z1;|6}GbOaL<C#LIbBUN+Cf}jioadXFOV!(!O8&x7~^(@==6QBKr*iBz&'
        'Hmf`}hWhe?>KlQGY9CA3^`!5&@)Dp|K!#5Fv=6(f&NWi?rKniW3_%BZ-HW5A!L-I)3mY%T!%%yE37<%WQQ9%H#E&B{'
        '8W`Ln7dG~rhAkQ;n@6Iw5{GLnFHACn9aK*e&~5@ceKTwX<Ix*5$qYvQOQ!d|n+Kg-z}}K!wYp;16(h=iAQDp27_0FV'
        'iv<1}$K(|QWn@e2cKk@Xm6e<4<j*mZA9}8mp)~f`0ES_=g@7=PfX~3nIh<c-pFbL%Q!2T>UgtmO<w;%&^v=EH9c1E%'
        '11k|((!1w&lw7~1be?X&mtm;~Jqh8_Cut=(5jU>gZ+QV>;b`zQkZx88dxl(vGuGapRlVX)DK->t7~DrzAjRr0Ue79d'
        '9_K+t7#DwMQBPTmecZHzeNy|{YL=o=YezMY2o(hoX`tfRsih<SZM!b6IjRZTqW}CIQ0-!aMLps9_nyy>3BMPE#3Nj3'
        'vhJ6RnP$K#$<t4$+rJOVzl(ufv(0LqHBEr=zt&j8wPgK}$I@LmC&jGyB4u5-n93Z?DBtDar3>)1lvdCAWrl#fKkJB!'
        'vp*_TJ+BuHy!+ic(Ulsu{~bHBVO)|FQVTGfs`D#PoG<Iz^BF$RV@WQ<u-RiAmL~_`j7eqZ$Kf*_;BxOG(7wV;90hc5'
        'hF0#XLneDssrw3J>~f!~az0P@`${eHJ5700z}ex`(dB^zeSWRKGV4||3ps9+$oG&mGhU%WL}OM}fj7p@3Z45cMSw$`'
        'Z1ctRfDnWIl|<7OiPwOEcNv!QIX!zWFA-nreNNH9Vf&a51neD6HQmx1&O*zT-?@GJQ-TFO(%#N!sC1@?U#I_<yiGGN'
        'Vb$Y|@A-{kxSCu2UpulUdjZ#6MS}64p!61od`4q*nVz2oU8!Dgy0Fk&hiKMK(*mBeJF0KnC--nw8|Qy>-(BDZ9M2Tb'
        'Ra+FB_rR<FR$6!|nGOO&T5+(3PL6_LR;cl88PBzvi(OFOB&Me~9!RwcFAeHBUpnti8O8l8fI|&)6E~yN=Ph)FtNQ3_'
        'l~548KQ%gb`%j;&S8RZ@Z(nF=D$^*dJoZ|YVv8gKAov``h}#$kIPgeE+1cfOwh^5oHxNj)pm>efOx(~NYT7)w`e{t6'
        'Nw5<t_kh86>=%+rbyftSmJ{$Qajeys!;nIq#N4>^!l<^$^(>(rgjqmq^1-=0EsJxAsFX0`%)B-%s=tdZ`>3lzceUF!'
        'wOcnuP@xF3jIc-Y)~pew>KE7thd`E-%c16G(LOY%p;Yz@C^VL<0jZv~2wrsMv#zJR?n@x<fr2rmuSv4=JVts3NK9sj'
        ')WGItdB0`Aqqo?$D3dqc-rP&zSGU2F*c~;Wq#Az4oUkpLtox+qpqeJ1PJs!V+SJ~!eR*eb2^MaD)5ox}(Pi6IqDd<S'
        '<}{y|xb=2kcR`+gWZ<}IE_Bi}gy<RK{B{Exu-y)N#;B}`V^;A*Y5-wnu}8s+1g?&QkVNPbkLmdkO1cqEYF?qAh%fI*'
        '%2;m{fxN@}qO6%agqDP?Fc3T8%mF51Su4el=e4AcwQNYW%K^Vq`!OE8LZx50019KiR2bj*+9o-s-+4A?N6I}1tOB_g'
        'T)iNJOEF4AopW$@ytmV?hxkjBVgeJr1mxwksyuR0P9C|?RlL8uoQZk7vsP!7baHV=+Y<n*6mUV#R4t(o6W6w#9j0W6'
        '4OpS8yL=2){nR$=pWSZi0*?j^RJ3ERmc#_+`^YV!3F5110a)Q2)Fz3HMJJgmslrVN_Vvr53DX;{_n*Q%+LMR&)+5O@'
        'w$kFu8V9><(t6%7)0M7{Zr4#!T~TVa4zT=WPLOF6A@#xcCe_19iyZT9te3?UW|P|S*oVH>rVU$!+AxcpB`(`HHYo4E'
        'Phd?dxCHikZ_J`>Uq6q`z@yM2^@<So%DY_q7j>0wKV#C=b-0<EQr9+z^Uo7)i?2J78w5ppgN(wIfT?LTuKKKca1rJY'
        'mFhyneYUtI37!~mU9xC!pMj3VK*?LH4Kqe1xG*;|#Uq;Nw|p-NJyK4ghz=K99x~f|2mFGsr<@Nl!2sfsV&Trsdj3Hu'
        'tKh2c$_;1|hS!J;A#V~NRf7iT@y$u8j0vbQ^OrBDiJHLGQwha7MKqVCjj5{37FEt^Bk(kFq+7t}U;BPw1TWH%MXib6'
        'U$QU!55QX)xO&=H@bMEOpL~e2Zz7n)$Bxkf7GiCLPbb+(5JIzSD<KW5jUx+SM_cw&N(Q0NEu7_boU^w>%34L<mn*Qt'
        'e1~7G@<{9CvV7&dVL~u=lNjWK@H<?SXQKl5pydK4VHjDk1pBiSMLus*$@=~n^QZT&=N@tg`S>2i|FQ$Bd?3jTAM?Vw'
        '9odUWVE7_33F22sE7P_zJ>^t>d8<P4gF^|da@ez)*1bsq73psxP4A2yVNmLsHlYP0?B_uFgg>9#=Twj_rAgCM|9ih2'
        'nj&+Lt?fp@V4)*mwElr*Df2TnwM0*%uMDMaA6@?Mn^x0qA<W&<S`FVOWV&rs=Myc&g>WeGq)OaEXD52WR<_!|`hw5;'
        'rk~|kl`QJ5)U@g9vdn+D(2Nm#%=7h)B1IDfwbWGP25&MV88~5)eIP-;8$_Y?LW42OOJHJ3kb(H{B#4@r;pp-tlWQ+4'
        '1U;$qo#>x35G=5WLW~;Unvnj<eh#hmH?PUREBt(|fY=mZO=Dfh(NW)eyJ8+KKhb9U^YH=?Ixn?P0AowNTS%FAu|558'
        '_0ae__)rm$un2AmQ&9`=k6v$Xu02aDQ6m|@<n*;+)qXS33m!cULDwg)aD+$cBy@uU0Gczh=6U8Y-p1b*`P<iPrQ(^('
        '8LV0x_WuR?;oUzG%wXd+Z!Kc^)H0y=;@>&Jq#Hn!a^ecsoepE1j*lp|?hwS<Eh4|yh0>ULu7CYb_Q}X#%Px2c3jSo4'
        'lwbZD@$dZsJ9NBZJs}W9{4=guCi|&CQVNOT$j=jpo|rwS*$$3&a2*#CdIpHq#G&e0-SDaM%WNA@Iybm+oB|qHuEy9h'
        'ap?sTJYc1U@YU9UH7DOquk_65DxkaW2|t`44ONXm(oGL$y_TPIKa_dNI*@KD-C)<BGu~bl_JP<gB%|~RjtVRa!60%d'
        '5lw33QB-9n)3{G4Tt`RmxUvif)AGR`+|V6#8M2TuJiST*Cq}$F5c`MHeZ12>Wxev%RlsAfbuc2$>v8k`xm85uB3wOO'
        'P8ey$RCSg11fn5o4CI~2_%dr@SjZH&vo#mQ)r_M55AG%wak_d*EoN%+W-4qq!XzZn(-!;L2DmUk5db3Xyw!(C$iDsb'
        'PzHAab~Lha0h9^mlo{k<4HHcAIJ}S9M~T60MDq{6q(j$%aUF{XUL>pK`4unym^M`+cp(C7<eu#<O~{KPgo5sXf&>Js'
        '2pJR@tCE53;p;A*ID-ZJDgz;g?=KW!k=5W!d0F?u5f!jTQ_Xc!D-EynLm{zL0Jp~lAsPxBi2W)t>Z953`pqcCGL*ac'
        '=)st6n|@ko^u<_>j#B;AlD0ebEV(z2_MQpO%%DqXbvk3DF`Kz(!DKyYmI4(>x5Y00Zlo<w8uqXG_$~fW{B@TXH9s2X'
        '{_}t-iemnc`L2b6f|BXZ#ri!L(Rdw7QmUQY(%G=hgh0h*EswkKQ5gn#ptOYO?w%27APWE3UmYU>m%Yl%k$0*Drip@='
        '_O#N(A7F=ujDaTWm914$F`_!Y@E0`P#L%Atffy{8!lGpZv-q-zLXe-{2s!YFk6-pwX&G=px3f!$X4(C2OYm;FPKgE@'
        '>l~ypmZ0KwR?QQGahC{}CTmR+YQ9wI5scm;Vtp80v>uA`1;G-4S)C;xr8YGD)^HFp<Z7|<|HRgeBbzq@#B5<ZUY@UE'
        'NK+(;6SMki+Eynhk-&V4RClNrzeq<M-I?85Jps4Uz1L?^b<JGEoi|;kZ{Zk-0x*|-Dlq$3U*u97e-r*?7u89iIw0+!'
        'K5(*yv2SrtQ~WYwN=UTiE$nuVY&x<t)Dl78S;)xTw^8AB`KYukn{)Q&9*~mm2(jbewZ_ii0yYqDeV0a`2-RwRDcn`B'
        'z7}b!-j+5A#jiR>*Z(*EGGf}^-#(FDc+t$`;m3^ALQUy3;_l~-U;GYWhX}>$yYd}UZEr|5+<t_<vw_S)&wW8l_!|0e'
        'n|SBY2(FE{26M^nTDwAhSb<0GJG$g?Q*JGka;To*aM74EL+|JO4?Z??dTt5eMbv*K-<1*)7*4P-<XZ@~O8_ONuehVs'
        'WkXkrofhS|Xh9=s{W$GoB}+4Cm+R5R8Y~Q)%X!@Fk-OO1(Zt@UY$#7#igOOA0RdLWe_X3lxuP3o<$B$`&dGB#ony2M'
        'A8Y!}_H9hF`5l@wpdF8iC9<%U%vcf6>JLrg%k5QV<Z!UbbwpT!DyO#AQuJ>QUpD4byJYqEFi_5PEsOV5gy!Ve-TMPJ'
        '5>Q}#ovEEJmO^e<3cEy~8)+owW#C^;!=sckRb)diN6(rHren3oVba)u>=6x_NW+#K`CXcql*4UYUz80xHUsSgrRrNg'
        '|1ru+N^ahvVoXP~SHiL1_@R(seMU^y4ByNw$8mQ|+4;>gi_Z6wx2XM~)J?(^K@p*uGTw^aZ|qy3uF6Yc&6(^+9{f&y'
        '23j<BFRR{AlrR2F+*F8+ZJQ7R(SD}HsCcW>m~bjAO@<|V54ED)nVdrv;ir7Xq!;@bKb|C%oC}qLM~HqI?Y98Dh2;bW'
        'e__y?qw9S!c*j@MPXoWdiF~vGeecNa3=x_G=jx2Tq{Xi|a>|zxgJhcML7!Et_HET*^oZYL^3envs=f}Ax$4Tr22k!z'
        'j8hJ3(-;d2tFobxOA|B;$M0~!W&1dLEOf9jJF7w+UCcYg)pgdFRSDb8Tg4REc$U|PnJhX6wq9;hEnAq#VVD=iH&X^~'
        'YErHt<z~e0`g;wL=s#ZJ(vB#H2umLN+<;%jF0Duyn+tLgpQP%-kr%M(QK?PwlEd&$vTL0==EED@D%MY^>x*0aIa&7W'
        '%f3MRsW*sTpo{V`_+rgOOWPuHKiU9&w-iQ$tskEO2$0Y~N%dfGc^8G&Y47N{`E|SL0Ye@Dn2bSRCGmp5kAlkTPA!8g'
        'Eo6`|N;wSpu%({CEc(~M{dEYPGY03jf0@OpRm4+xoH9o4R4nxK?an}aiV<#UY|X%2wXS3p^!#BS4_X-yp(^!k-&~WS'
        'ILn6sT&T5ZIDShIC`q1$TfZu8!;^L08w!$8p4=;J3JEC_^x2ulP%bm8n)3?*hIl6G=KxV*ZX-hz?trmK=4AL_zuw(I'
        'Z3V3;A+<g+SM=>`Qllc_%=(lIqhol`egVZO2RLN^^9|#KVOIk7ow0i!@VG=%!?gRcqeo672+T!}bG<u``H&`5O0<op'
        '88}nkR4=EucX#DrJ-roX#b)hj2qxXXwn5}x8Jvkk23$^O{mYw%BuLb8?MriurWTEE;}|svXR*pl|4YCj^YUF!B7hAF'
        'JN%e(>jBa>#V5=uBqy;%S$G4`o7NLaE3eBn{bA#S033A;;j#WZXfnNg>(jb08cj7!7Ou4Il%oG47tmlo=2bkV1R(Nv'
        '74^k#pF{zs*SRuM-fzy9D?O+dTC5iXdPmZ$gPx+r^&gcsrbK4GVUgKS2))znZ!wJKIwJ<pObyn6l$<JlWT0R}wbWEC'
        'l_C#7a-<NaF-q#I&d}(Zip6LlNR^p4L-0)!Fc@R*URyQ8I6p00OP2gTdOFRwFx3bhKx*TG*kLX@dnzxBU;-BRZzMgI'
        'gksCYPvo-!#3b5BsK}7RX7=#P(oZ<miYCV>BCel72j`Go9gt4r&($m<H{+aHgyv8FyK%N@e56HSxfGQ9ba)fUxhYlt'
        'a+{de%2>;F-&61(pP(XV_|kV_W6$^ClZmU{s6W#Zt$|GV1Nr|w3v4_<?DN-PZ!^q!a7<s%(bMHKB1}APi<QGzSla#j'
        '%V%Wf!b*xlaB#xE=J(55OwNEkiTi{m$=Xj^$?8LXUOi?r!D7vyGATq30!hRW90WrxL^A&g!?mqD<GOKdM{e3MLl41t'
        '$p_G=*}GeMC|YKD%?_v)Z!}rbLZyaPU7(2f5vIINu;5#6`sA{RUNuF!D9yY0<|Ix<qKuRW6Vh0RMB{EKf*a^8s-%jh'
        'QK?tccaqBfUN8GJ!|q)BVL}To{swxA_JIzS)1JSfDmyPNTy&-Btda=Cx}a>yN5mb$CQCPrFRN({rNlnJPzL`qJKiYA'
        '2~5+gFN?WW>h9cG;32I6U57=0k5*{&aVW2bLAI74UvY8^@9aKS{eHwfE@KJf;7VghT6k6Zwah07xTt3piAZ~MY+L9{'
        '@5K%|6@JKf0d46w^pmyz!gI?}EcW8-fARKvyW!6Fc(?1nJhv<9jKKx)J&1vp9|pGYMFaJ>j%&0wrjU=%g>wd7XW+RZ'
        '#-AT)?8A&goB~{$!TMwwc}=k!No)8{!MyqmN8t)*7^Ac2_!(_-C9}ePy1%H>cC`<Ukf?gC3%?t_w{KCWm_HEyqT4?T'
        'AV)@DbWQ*2<)9Yaae)R(v&@=I?v9TRX%>V6)LQxdptng2H8YcnH@uGm($&Vh@G;ucuYEOiF?c}wLWg&b&J~!k;J{vY'
        'Fl`VHgo1O~s5|s1NxYXI=3wRr*r&)9E*~{`EYt|P>UB=Xd~FGQ&E$w~|4}JT<Sgun039j8Z5Y*%$+GusD9n;mx2b&x'
        '($SYQcpk|kUZ7A>p!}V%YOzm})7x>+J^bTp+|r-yECd?$$&EixH^D_O-#7;+xVV8d9EKwWrR3ZYkOf^Q!(~yJj(UOq'
        '`+3j&O*sc|ETOBjxoVsk6Q7OOIK&FH$v!@?^jEQCaWye>=yW7*+LC8sTNS;1%Ii$uNFtVfNNVe1Fyhx5lWz(;a#Rxk'
        'IzBE&PC_=Ou?3FJ=pMb7vp6y6k~B&UVvJ_0M?mK;_n7tR*?ihN+b67MA~3RBjl41z6lIBF(%_R2B8AN{L1!}72Y0`{'
        '!5{mRty>EdBJU8h#T`Ds9@@P{qNOslVpsFc)^4@oz;csh#K>d9{hW=O^P)CasBNL6Pnl7u54?mbeftT=k43ux00000'
        'kAl-_>_^X_00D{g0m%9$2TK54vBYQl0ssI200dcD'
    ),
}

if __name__ == '__main__':
    cli()
