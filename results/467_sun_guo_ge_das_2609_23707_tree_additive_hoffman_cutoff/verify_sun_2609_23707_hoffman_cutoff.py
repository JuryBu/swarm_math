"""Exact finite checks for the additive Hoffman cutoff. Python 3.9+, no external modules."""
import ast
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q


def need(ok, why):
    if not ok:
        raise ValueError(why)


def reciprocal(x):
    return Q(x.denominator, x.numerator)


def dp(z, ell):
    v = Q(0)
    for _ in range(ell):
        v = reciprocal(z - v)
    return v


def nord(t, ell):
    return t * (1 + t ** (2 * ell - 2)) * reciprocal(1 + t ** (2 * ell))


def dord(t, ell):
    return t * (1 - t ** (2 * ell)) * reciprocal(1 - t ** (2 * ell + 2))


def quart(p, q):
    return p ** 4 - 4 * p * p * q * q - q ** 4


def caps(z, j):
    y = z - dp(z, 1) - dp(z, j)
    return 0 < y < 1 and y * y - z * y + 1 < 0


def response_checks():
    for t in (Q(2, 3), Q(5, 8), Q(7, 9)):
        z = t + reciprocal(t)
        for ell in range(3, 13):
            v = reciprocal(z - 2 * reciprocal(z))
            for _ in range(ell - 2):
                v = reciprocal(z - v)
            need(nord(t, ell) == v, 'fork transfer')
            need(dord(t, ell) == dp(z, ell), 'plain transfer')
            a = reciprocal(t) - t
            need((v - t) * (1 + t ** (2 * ell)) == a * t ** (2 * ell), 'reflection')
            need((t - dp(z, ell)) * (1 - t ** (2 * ell + 2)) == a * t ** (2 * ell + 2), 'absorption')
    need(caps(Q(101, 50), 2) and not caps(Q(2019, 1000), 2), 'short cap')
    need(caps(Q(2037, 1000), 3) and not caps(Q(2036, 1000), 3), 'long cap')
    need(quart(2057, 1000) < 0 < quart(2059, 1000), 'upper radical')
    need(sum(dp(Q(2), j) for j in (1, 2, 7)) == Q(49, 24), 'tripod bound')
    need(quart(2, 1) == -1 and quart(3, 1) == 44, 'quartic endpoints')


def variations(signs):
    a = [v > 0 for v in signs if v]
    return sum(x != y for x, y in zip(a, a[1:]))


def jacobi(m, sites, p, q):
    # z=p/q>1. Multiply each spine row by the positive q times a local scale.
    need(p > q > 0, 'Jacobi domain')
    older, old, last_scale = 0, 1, 1
    signs = [1]
    for i in range(m):
        ell = sites.get(i, 0)
        if ell == 0:
            scale, diag = 1, p
        elif ell == 1:
            scale, diag = p, p * p - q * q
        else:
            need(ell == 2, 'arm length')
            scale = p * p - q * q
            diag = p * (scale - q * q)
        v = diag * old - q * q * scale * last_scale * older
        signs.append((v > 0) - (v < 0))
        older, old, last_scale = old, v, scale
    return variations(signs)


def edge_list(m, sites):
    es = [(i, i + 1) for i in range(m - 1)]
    n = m
    for i, ell in sorted(sites.items()):
        v = i
        for _ in range(ell):
            es.append((v, n))
            v, n = n, n + 1
    return n, es


def charpoly(n, es):
    # Newton identities from independently counted closed walks.
    a = [[int(i == j) for j in range(n)] for i in range(n)]
    tr = [n]
    co = [1]
    for j in range(1, n + 1):
        b = [[0] * n for _ in range(n)]
        for u, v in es:
            for k in range(n):
                b[u][k] += a[v][k]
                b[v][k] += a[u][k]
        a = b
        tr.append(sum(a[i][i] for i in range(n)))
        h = -sum(co[j-i] * tr[i] for i in range(1, j + 1))
        need(h % j == 0, 'Newton integral')
        co.append(h // j)
    return co


def shifted(co, p, q):
    # Signs of the coefficients of q^n f(Y+p/q), highest first.
    n = len(co) - 1
    out = []
    for j in range(n, -1, -1):
        out.append(sum(c * math.comb(n-i, j) * p ** (n-i-j) * q ** (i+j)
                       for i, c in enumerate(co[:n-j+1])))
    return out


def matching(n, es):
    out = [0] * (n + 1)
    for s in range(n // 2 + 1):
        count = sum(len(set(itertools.chain.from_iterable(t))) == 2 * s for t in itertools.combinations(es, s))
        out[2*s] = (-1) ** s * count
    return out


def mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x * y
    return out


def companion_input(m, sites):
    # Ascending coefficients internally.
    paths = [[1], [0, 1]]
    for _ in range(2, m + 1):
        tmp = [0] + paths[-1]
        for j, v in enumerate(paths[-2]):
            tmp[j] -= v
        paths.append(tmp)
    sites = sorted(sites)
    n = m + len(sites)
    out = [0] * (n + 1)
    for s in range(len(sites) + 1):
        for cut in itertools.combinations(sites, s):
            p = [0] * (len(sites) - s) + [(-1) ** s]
            marks = (-1,) + cut + (m,)
            for u, v in zip(marks, marks[1:]):
                p = mul(p, paths[v-u-1])
            for i, x in enumerate(p):
                out[i] += x
    return out[::-1]


def wedge_graph(n, es, k):
    # Independent check on an actual adjacency matrix, not its companion form.
    bases = list(itertools.combinations(range(n), k))
    cols = []
    for b in bases:
        col = [0] * len(bases)
        for i, u in enumerate(b):
            for e in es:
                if u not in e:
                    continue
                v = sum(e) - u
                if v in b:
                    continue
                c = b[:i] + (v,) + b[i+1:]
                parity = sum(c[i] > c[j] for j in range(len(c)) for i in range(j))
                col[bases.index(tuple(sorted(c)))] += (-1) ** parity
        cols.append(col)
    return cols


def traces_matrix(cols, steps):
    n = len(cols)
    a = [[int(i == j) for j in range(n)] for i in range(n)]
    tr = []
    for _ in range(steps):
        a = [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]
        tr.append(sum(a[i][i] for i in range(n)))
    return tr


def finite_checks():
    for m, site in [(7, {}), (8, {1: 1, 4: 1}), (9, {1: 1, 4: 1, 7: 1}), (8, {1: 1, 5: 2})]:
        n, es = edge_list(m, site)
        co = charpoly(n, es)
        need(co == matching(n, es), 'matching determinant')
        if all(v == 1 for v in site.values()):
            need(companion_input(m, site) == co, 'cut polynomial')
        for p, q in [(3, 2), (5, 3), (2, 1), (203, 100), (21, 10), (9, 4), (3, 1)]:
            need(jacobi(m, site, p, q) == variations(shifted(co, p, q)), 'inertia vs Descartes')
    # For K3 the degree-two wedge spectrum is {1,1,-2} (not the unsigned triangle).
    need(traces_matrix(wedge_graph(3, [(0, 1), (1, 2), (0, 2)], 2), 4) == [0, 6, -6, 18], 'wedge signs')
    need(variations([1, 0, -1, 0, -1, 1, 0]) == 2, 'internal/trailing zero')


def match_value(m, sites, p, q):
    # Homogeneous matching expansion, also valid for length-two pendant arms.
    a = [1, p]
    for _ in range(2, max(m, 2) + 1):
        a.append(p * a[-1] - q * q * a[-2])
    ans = 0
    for size in range(len(sites) + 1):
        for cut in itertools.combinations(sorted(sites), size):
            term = (-q * q) ** size
            for i, length in sites.items():
                term *= a[length - int(i in cut)]
            marks = (-1,) + cut + (m,)
            for i, j in zip(marks, marks[1:]):
                term *= a[j-i-1]
            ans += term
    return ans


def pair_sums(f):
    n = len(f)-1
    dim = math.comb(n, 2)
    p = [n]
    b = [0]
    g = [1]
    for j in range(1, dim + 1):
        val = -sum(f[i] * p[j-i] for i in range(1, min(n, j-1)+1))
        if j <= n:
            val -= j * f[j]
        p.append(val)
        t = sum(math.comb(j, i) * p[i] * p[j-i] for i in range(j+1))
        b.append((t - (1 << j) * p[j]) // 2)
        val = -sum(g[j-i] * b[i] for i in range(1, j+1))
        need(val % j == 0, 'pair-sum integrality')
        g.append(val // j)
    return g


def threshold_checks():
    for base, target in [([1, 0, -3, -2], [1, 0, -3, 2]),
                         ([1, -1, -5, -3], [1, -2, -4, 8])]:
        need(pair_sums(base) == target, 'pair-sum polynomial')
    for f, passed in [(companion_input(8, (1, 4)), True), (mul([1, -4], [1, -3]), False)]:
        g = pair_sums(f)
        for p in (4058, 4059):
            need(all(v > 0 for v in shifted(g, p, 1000)) == passed, 'boundary coefficient test')
    m, s = 8, {1: 1, 5: 2}
    n, es = edge_list(m, s)
    co = charpoly(n, es)
    for p, q in [(3, 2), (2, 1), (17, 8)]:
        need(match_value(m, s, p, q) == shifted(co, p, q)[-1], 'homogeneous matching sum')


def classify(m, sites, k, bits):
    # Return a rigorous top sum interval scaled by 2^bits and the upper-bound decision.
    q = 1 << bits
    floors = []
    for j in range(1, k + 1):
        lo, hi = q + 1, 3 * q
        need(jacobi(m, sites, lo, q) >= j, 'lower isolating endpoint')
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if jacobi(m, sites, mid, q) >= j:
                lo = mid
            else:
                hi = mid
        # Distinct end modes can share one mesh cell. Check the parity, not an assumed simple crossing.
        for p in (lo, hi):
            v = match_value(m, sites, p, q)
            need(v == 0 or (v < 0) == bool(jacobi(m, sites, p, q) % 2), 'bracket signs')
        floors.append(lo)
    low = sum(floors)
    off = (2 * k - 2) * q
    # Every lambda_j is in (lo/q,(lo+1)/q]; arguments below 2 are automatic.
    v, w = low - off, low + k - off
    if w <= 2*q or quart(w, q) < 0:
        return low, low+k, True
    if v >= 2*q and quart(v, q) > 0:
        return low, low+k, False
    raise ValueError('more bits needed')


def rounded_cell(n, k, mode):
    # pi^2 replaced by 10. Bound r^2 and C^2 using a directed interval for sqrt(5).
    den = 1 << 28
    root = math.isqrt(5 * den * den)
    s = [Q(root, den), Q(root+1, den)]
    b4 = 10 * sum((2*j - int(mode == 'N')) ** 2 for j in range(1, k))
    sides = []
    for z in s:
        u = (z - 1) * Q(1, 2)
        c2 = (z - 2) * Q(1, 20)
        v = c2 * n ** 4 * u * 16
        h = 0
        while v > b4*b4:
            v *= u * u
            h += 1
        sides.append(h)
    need(sides[0] == sides[1], 'rounding bracket')
    return sides[0]


def boundary_cells():
    actual = []
    grid = [(256, 2, 'D'), (256, 2, 'N'), (400, 3, 'D'), (400, 3, 'N'), (485, 2, 'D'), (243, 2, 'N')]
    for n, k, mode in grid:
        h = rounded_cell(n, k, mode)
        hits = []
        for d in (h-1, h, h+1):
            if mode == 'D':
                m, s = n-2, {1: 1, d: 1}
            else:
                m, s = n-3, {1: 1, d: 1, n-5: 1}
            hits.append(int(classify(m, s, k, 25)[2]))
        actual.append((h, tuple(hits)))
    need(actual == CELL_DATA, 'boundary cells')


CELL_DATA = [
    (14, (0, 1, 1)),
    (17, (0, 1, 1)),
    (12, (0, 1, 1)),
    (14, (0, 1, 1)),
    (16, (0, 0, 1)),
    (16, (0, 1, 1)),
]


def upper_checks():
    rows = []
    for n, k, mode, d in EXAMPLES:
        if mode == 'D':
            m, s = n-2, {1: 1, d: 1}
        elif mode == 'N':
            m, s = n-3, {1: 1, d: 1, n-5: 1}
        elif mode == 'A':
            m, s = n-2, {2: 1, n-6: 1}
        elif mode == 'B':
            m, s = n-2, {2: 1, n-5: 1}
        else:
            m, s = n-3, {1: 1, n-6: 2}
        a, b, hit = classify(m, s, k, 19)
        need(a > (2*k << 19), 'lower band endpoint')
        rows.append((a, b, int(hit)))
    need(rows == EXPECT, 'isolated eigenvalue sums')


def connected(n, es):
    seen = {0}
    for _ in range(n):
        for u, v in es:
            if u in seen or v in seen:
                seen.update((u, v))
    return len(seen) == n


def small_graphs():
    trees, total = 0, 0
    for n in range(1, 6):
        links = list(itertools.combinations(range(n), 2))
        for mask in range(1 << len(links)):
            es = [e for i, e in enumerate(links) if mask & (1 << i)]
            total += 1
            if len(es) == n-1 and connected(n, es):
                need(charpoly(n, es) == matching(n, es), 'small labeled trees')
                trees += 1
    need((total, trees) == (1099, 146), 'labeled graph counts')


def graph_poly(vs, adj, blocks):
    es = [(i, j) for i, x in enumerate(vs) for j, y in enumerate(vs[:i]) if adj(x, y)]
    co = [1]
    for root, mult in blocks:
        for _ in range(mult):
            co = mul(co, [1, -root])
    need(charpoly(len(vs), es) == co, 'named graph spectrum')


def examples_off_domain():
    pairs = list(itertools.combinations(range(5), 2))
    graph_poly(pairs, lambda x, y: not set(x) & set(y), [(3, 1), (1, 5), (-2, 4)])
    graph_poly(range(16), lambda x, y: bin(x^y).count('1') in (1, 4), [(5, 1), (1, 10), (-3, 5)])
    vs = list(itertools.product(range(3), repeat=2))
    graph_poly(vs, lambda x, y: x[0] == y[0] or x[1] == y[1], [(4, 1), (1, 4), (-2, 4)])
    graph_poly(range(6), lambda x, y: (x-y) % 6 in (1, 5), [(2, 1), (1, 2), (-1, 2), (-2, 1)])
    graph_poly(range(8), lambda x, y: (x < 4) != (y < 4), [(4, 1), (0, 6), (-4, 1)])
    graph_poly(range(6), lambda x, y: x//2 != y//2, [(4, 1), (0, 3), (-2, 2)])
    graph_poly(range(6), lambda x, y: x//3 == y//3, [(2, 2), (-1, 4)])
    graph_poly(range(10), lambda x, y: min(x, y) == 0, [(3, 1), (0, 8), (-3, 1)])
    vs = [(h, (i,)) for h in 'ab' for i in range(6)]
    vs += [('c', p) for p in itertools.combinations(range(6), 2)]

    def skew(x, y):
        h, p = x
        g, s = y
        overlap = len(set(p) & set(s))
        if h == g:
            return overlap == (1 if h == 'c' else 0)
        return overlap == (0 if 'c' in (h, g) else 1)
    graph_poly(vs, skew, [(16, 1), (4, 6), (-2, 20)])


EXAMPLES = [(n, k, mode, d) for n, k in [(96, 2), (144, 3)] for mode in 'DN' for d in (5, 10, 15, 22)]
EXAMPLES += [(96, 2, mode, 0) for mode in 'ABC']
EXPECT = [
    (2131424, 2131426, 0),
    (2127329, 2127331, 1),
    (2126820, 2126822, 1),
    (2126602, 2126604, 1),
    (2131928, 2131930, 0),
    (2127895, 2127897, 0),
    (2127461, 2127463, 1),
    (2127371, 2127373, 1),
    (3179265, 3179268, 0),
    (3175144, 3175147, 1),
    (3174615, 3174618, 1),
    (3174378, 3174381, 1),
    (3179952, 3179955, 0),
    (3175885, 3175888, 1),
    (3175412, 3175415, 1),
    (3175267, 3175270, 1),
    (2126742, 2126744, 1),
    (2117914, 2117916, 1),
    (2127479, 2127481, 1),
]


def check():
    response_checks()
    finite_checks()
    threshold_checks()
    small_graphs()
    examples_off_domain()
    upper_checks()
    boundary_cells()
    print('PASS: 30 end transfers; 1099 labeled graphs; 146 trees; 9 named spectra; 37 band certificates')


# Each edit changes one actual computational rule, never an expected answer.
EDITS = [
    ('Q(x.denominator, x.numerator)', 'Q(x.numerator, x.denominator)'),
    ('v = reciprocal(z - v)\n    return v', 'v = reciprocal(z + v)\n    return v'),
    ('t ** (2 * ell - 2)', 't ** (2 * ell - 1)'),
    ('reciprocal(1 + t ** (2 * ell))', 'reciprocal(1 - t ** (2 * ell))'),
    ('return t * (1 - t ** (2 * ell))', 'return t * (1 + t ** (2 * ell))'),
    ('reciprocal(1 - t ** (2 * ell + 2))', 'reciprocal(1 - t ** (2 * ell + 1))'),
    ('4 * p * p * q * q', '3 * p * p * q * q'),
    ('y = z - dp(z, 1) - dp(z, j)', 'y = z - dp(z, 1) + dp(z, j)'),
    ('y * y - z * y + 1 < 0', 'y * y - z * y + 1 > 0'),
    ('x != y for x, y in zip(a, a[1:])', 'x == y for x, y in zip(a, a[1:])'),
    ('p * p - q * q\n        else:', 'p * p + q * q\n        else:'),
    ('diag = p * (scale - q * q)', 'diag = p * (scale + q * q)'),
    ('diag * old - q * q * scale', 'diag * old + q * q * scale'),
    ('* last_scale * older', '* last_scale * old'),
    ('old, v, scale\n    return', 'old, v, 1\n    return'),
    ('b[u][k] += a[v][k]', 'b[u][k] -= a[v][k]'),
    ('co[j-i] * tr[i]', 'co[j-i] * tr[i-1]'),
    ('math.comb(n-i, j)', 'math.comb(n, j)'),
    ('out[2*s] = (-1) ** s * count', 'out[2*s] = count'),
    ('tmp[j] -= v', 'tmp[j] += v'),
    ('[(-1) ** s]', '[(1) ** s]'),
    ('p = mul(p, paths[v-u-1])', 'p = mul(p, paths[max(0, v-u-2)])'),
    ('c2 = (z - 2) * Q(1, 20)', 'c2 = (z - 2) * Q(1, 10)'),
    ("2*j - int(mode == 'N')", "2*j + int(mode == 'N')"),
    ('v *= u * u', 'v *= u'),
    ('(-1) ** parity', '(1) ** parity'),
    ('v = sum(e) - u', 'v = u'),
    ('a.append(p * a[-1] - q * q * a[-2])', 'a.append(p * a[-1] + q * q * a[-2])'),
    ('term = (-q * q) ** size', 'term = (q * q) ** size'),
    ('a[length - int(i in cut)]', 'a[length]'),
    ('val -= j * f[j]', 'val += j * f[j]'),
    ('(t - (1 << j) * p[j]) // 2', '(t + (1 << j) * p[j]) // 2'),
    ('math.comb(j, i) * p[i]', 'p[i]'),
    ('if jacobi(m, sites, mid, q) >= j:', 'if jacobi(m, sites, mid, q) > j:'),
    ('off = (2 * k - 2) * q', 'off = (2 * k - 1) * q'),
    ('return low, low+k, False', 'return low, low+k, True'),
    ('in (1, 4), [(5, 1)', 'in (1, 3), [(5, 1)'),
    ("(1 if h == 'c' else 0)", "(0 if h == 'c' else 0)"),
]


def mutants():
    src = pathlib.Path(__file__).read_bytes().decode('ascii')
    body, sep, tail = src.partition('# Each edit changes')
    flags = ['-B', '-S'] + (['-O'] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as tmp:
        for j, (a, b) in enumerate(EDITS):
            need(body.count(a) == 1, 'nonunique mutant site ' + str(j+1))
            new = body.replace(a, b) + sep + tail
            ast.parse(new)
            file = pathlib.Path(tmp).joinpath('variant_%02d.py' % (j+1))
            file.write_bytes(new.encode('ascii'))
            out = subprocess.run([sys.executable] + flags + [str(file)], capture_output=True, timeout=60)
            # A mathematical failure must be observed. Syntax or import failures are not kills.
            need(out.returncode != 0 and b'ValueError:' in out.stderr, 'survivor/wrong exception ' + str(j+1))
    print('PASS: %d/%d physical mathematical source mutants killed' % (len(EDITS), len(EDITS)))


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    if sys.argv[1:] == ['--mutations']:
        mutants()
    elif not sys.argv[1:]:
        check()
    else:
        raise SystemExit('usage: no arguments or --mutations')
