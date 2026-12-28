"""Exact facet, polarity, extremal-section and parametrized open-ball certificates."""
import ast
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import subprocess
import sys
import tempfile


class Refusal(Exception):
    pass


def need(p, reason):
    if not p:
        raise Refusal(reason)


def dot(v, w):
    return sum(x * y for x, y in zip(v, w))


def unit(n, i):
    return tuple(int(i == j) for j in range(n))


def scale(a, v):
    return tuple(a * x for x in v)


def sub(v, w):
    return tuple(x - y for x, y in zip(v, w))


def rank(rows):
    a = [list(map(F, v)) for v in rows]
    p = 0
    for j in range(len(a[0])):
        i = next((i for i in range(p, len(a)) if a[i][j]), None)
        if i is None:
            continue
        a[i], a[p] = a[p], a[i]
        for i in range(p + 1, len(a)):
            c = F(a[i][j], a[p][j])
            a[i] = [u - c * v for u, v in zip(a[i], a[p])]
        p += 1
    return p


# Separately transcribed four-dimensional certificate. Rational numbers are exact.
BASE_A = F(2, 7)
BASE_CENTERS = ((16, 0, 0, 0), (0, 16, 0, 0), (0, 0, 16, 0), (0, 0, 0, 16), (-14, -14, -14, -14))
BASE_RADIUS = F(239, 15)
BASE_WEIGHTS = (2, 2, 2, 2, 7)
BASE_OBLIQUE = (-2, -2, -2, -2)
BASE_VERTICES = 22
BASE_INCIDENCES = (10, 10, 10, 10, 4)
BASE_CUBE_CORNERS = 8
BASE_CUBE_TESTS = 6
BASE_AFFINE_RANK = 3
BASE_FACETS = 10
BASE_DIMENSIONS = (4, 3)
BASE_GAP = 1


# Exact polynomial certificates in s=k-1,t=n-k-1, assumed independent and nonnegative.
# Represent a polynomial by its monomial coefficients, never by sample evaluation.
class P(dict):
    def __add__(self, other):
        if isinstance(other, int):
            other = const(other)
        r = P(self)
        for key, v in other.items():
            r[key] = r.get(key, 0) + v
        return P((key, v) for key, v in r.items() if v)

    __radd__ = __add__

    def __mul__(self, other):
        if isinstance(other, int):
            other = const(other)
        r = P()
        for (a, b), v in self.items():
            for (c, d), w in other.items():
                key = a + c, b + d
                r[key] = r.get(key, 0) + v * w
        return P((key, v) for key, v in r.items() if v)

    __rmul__ = __mul__

    def __sub__(self, other):
        return self + (-1) * other


def const(v):
    return P({(0, 0): v}) if v else P()


def positive(p, label):
    need(p.get((0, 0), 0) > 0 and all(v >= 0 for v in p.values()), label)


def symbolic():
    s, t = P({(1, 0): 1}), P({(0, 1): 1})
    k, n = 1 + s, 2 + s + t
    d = n + k
    w = 3 * n + k
    h = 4 * n
    positive(d - 2 * k, 'exact cube slice slack')
    positive(d - 2, 'axis exposure slack')
    positive(2 * n - d, 'oblique exposure slack')
    need(w == 2 * n + d, 'balanced total')
    # margin 2/w comes from one saturated absolute value and least weight 2.
    positive(w - 2, 'small positive margin')
    positive(h * w - 1, 'positive radius')
    # If a signed row is not the active one at its center,
    # distance <= 1 + h*b, b <= max(2/d,d/(2*n),0).
    positive((h - 1) * w * d - 2 * h * w - d, 'coordinate competing face bound')
    positive((h - 1) * w * 2 * n - h * w * d - 2 * n, 'oblique competing face bound')
    need(2 * k - (n + 1) == s - t - 1, 'sharp gap polynomial')
    need(n - 3 == s + t - 1, 'codimension-one gap specialization helper')
    return 9


def clipped_vertices(n, a):
    # An extreme point has n independent active normals. Either all n
    # are coordinate normals, or n-1 coordinates and one sum cut are active.
    result = set()
    for x in product((-1, 1), repeat=n):
        if abs(a * sum(x)) <= 1:
            result.add(x)
    for i in range(n):
        for v in product((-1, 1), repeat=n - 1):
            for sign in (-1, 1):
                u = F(sign, a) - sum(v)
                if abs(u) <= 1:
                    result.add(v[:i] + (u,) + v[i:])
    return result


def family(n, k, full=False, base=False):
    a = F(2, n + k)
    h = 4 * n
    rho = h - F(1, 3 * n + k)
    d = n + k
    units = [unit(n, j) for j in range(n)]
    rows = units + [(-a,) * n]
    w = [2] * n + [d]
    zs = units + [(F(-d, 2 * n),) * n]
    vs = [scale(h, z) for z in zs]
    if base:
        need((n, k) == BASE_DIMENSIONS, 'minimal dimensions')
        a = BASE_A
        rows = units + [scale(F(1, d), BASE_OBLIQUE)]
        need(all(x == -a for x in rows[-1]), 'uniform oblique slope')
        w = BASE_WEIGHTS
        vs = BASE_CENTERS
        zs = [scale(F(1, h), v) for v in vs]
        rho = BASE_RADIUS
        need(2 * len(rows) == BASE_FACETS, 'facet count')
        need(2 * k - (n + 1) == BASE_GAP, 'minimal gap')
    dual = rows + [scale(-1, v) for v in rows]
    need(rank(rows) == n and len(set(dual)) == 2 * (n + 1), 'polar full dimension and antipodes')
    need(all(sum(b * v[j] for b, v in zip(w, rows)) == 0 for j in range(n)), 'balance identity')
    need(min(w) > 0 and 0 < rho < h, 'positive circuit or strict origin exclusion')
    m = F(2, sum(w))
    for i, (f, z, c) in enumerate(zip(rows, zs, vs)):
        need(dot(f, z) == 1, 'exposing equality')
        need(all(dot(g, z) < 1 for g in dual if g != f), 'unique exposed dual vertex')
        need(max(dot(g, c) for g in dual) == h, 'center norm')
        # Entire facet certificate: if f(u) >= m, all signed rows on c-u are < rho.
        need(h - m < rho, 'selected-row open-ball bound')
        need(all(dot(g, c) + 1 < rho for g in dual if g != f), 'competitor-row open-ball bound')
        # On f(u)=+1 choose i; on f(u)=-1 use balancing weights to choose another row.
        need(1 >= m and F(w[i], sum(w) - w[i]) >= m, 'universal signed facet routing')
    need(k * a < 1 and rank([v[:k] for v in units[:k]]) == k, 'exact cube restriction')
    axes = [scale(s, unit(k, j)) for j in range(k) for s in (-1, 1)]
    need(all(sum(dot(b, x) > 0 for x in axes) == 1 for b in axes), 'no double axis coverage')
    need(len(set(axes)) == 2 * k, 'axis lower bound')
    if not full:
        return 0
    vert = clipped_vertices(n, a)
    counts = []
    for f in dual:
        facet = [p for p in vert if dot(f, p) == 1]
        need(bool(facet), 'missing facet')
        need(rank([sub(p, facet[0]) for p in facet]) == n - 1, 'facet affine dimension')
        counts.append(len(facet))
    for p in vert:
        need(max(dot(f, p) for f in dual) == 1, 'primal feasibility')
        need(rank([f for f in dual if dot(f, p) == 1]) == n, 'vertex extremality')
        need(min(max(dot(f, sub(c, p)) for f in dual) for c in vs) < rho, 'exact vertex covering')
    for v in product((-1, 1), repeat=k):
        need(max(dot(f, v + (0,) * (n-k)) for f in dual) == 1, 'section corners')
        need(min(max(abs(x) for x in sub(scale(2, b), v)) for b in axes) < F(3, 2), 'cube vertices')
    if base:
        need(len(vert) == BASE_VERTICES, 'explicit vertex enumeration')
        need(tuple(counts) == BASE_INCIDENCES * 2, 'signed vertex-facet incidence')
        need(2 ** k == BASE_CUBE_CORNERS and len(axes) == BASE_CUBE_TESTS, 'cube combinatorics')
        need(n - 1 == BASE_AFFINE_RANK, 'facet rank')
    return len(vert)


def checks():
    symbolic()
    nvert = family(4, 3, full=True, base=True)
    ncase = nfull = 0
    for n in range(2, 9):
        for k in range(1, n):
            ncase += 1
            family(n, k, n <= 5)
            nfull += n <= 5
    print('PASS: symbolic family for all 1 <= k < n; sharp signed gap 2k-n-1.')
    print('PASS: (4,3), 10 facets, %s vertices; five strict balls versus six.' % nvert)
    print('PASS: %s concrete dimension pairs, %s full vertex enumerations, plus the base.' % (ncase, nfull))


def physical(raw):
    # Every mutant alters a separate mathematical witness or formula in the physical source.
    cases = []

    def change(old, new):
        need(raw.count(old) == 1, 'mutation anchor')
        cases.append(raw.replace(old, new))

    def row(name, v, index, amount=1):
        b = list(v)
        b[index] += amount
        change(name + ' = ' + repr(v), name + ' = ' + repr(tuple(b)))

    for i in range(5):
        row('BASE_WEIGHTS', BASE_WEIGHTS, i)
        row('BASE_INCIDENCES', BASE_INCIDENCES, i)
    for i in range(4):
        row('BASE_OBLIQUE', BASE_OBLIQUE, i, 2)
    for i in range(5):
        for j in range(4):
            b = list(BASE_CENTERS)
            x = list(b[i])
            x[j] = 0 if x[j] else 17
            b[i] = tuple(x)
            change('BASE_CENTERS = ' + repr(BASE_CENTERS), 'BASE_CENTERS = ' + repr(tuple(b)))
    pairs = [('BASE_A', 'F(2, 7)', 'F(1, 4)'), ('BASE_RADIUS', 'F(239, 15)', 'F(16)'),
             ('BASE_VERTICES', '22', '16'), ('BASE_CUBE_CORNERS', '8', '6'),
             ('BASE_CUBE_TESTS', '6', '5'), ('BASE_AFFINE_RANK', '3', '4'),
             ('BASE_FACETS', '10', '8'), ('BASE_DIMENSIONS', '(4, 3)', '(3, 2)'), ('BASE_GAP', '1', '0')]
    for key, old, new in pairs:
        change(key + ' = ' + old, key + ' = ' + new)
    for old, new in [('d - 2 * k,', 'd - 3 * k,'), ('2 * n - d,', 'n - d,'),
                     ('w == 2 * n + d,', 'w == n + d,'),
                     ('s - t - 1,', 's + t - 1,'), ('h = 4 * n' + '\n    rho', 'h = n' + '\n    rho')]:
        # Restrict the substitution to the code preceding the mutation generator.
        head, tail = raw.split('def physical' + '(raw):')
        need(head.count(old) == 1, 'algebra mutation anchor')
        cases.append(head.replace(old, new) + 'def physical' + '(raw):' + tail)
    need(len(set(cases)) == len(cases) >= 35, 'distinct physical mutants')
    return cases


def mutations(p, data):
    mutants = physical(data)
    with tempfile.TemporaryDirectory() as tmp:
        for i, source in enumerate(mutants):
            target = Path(tmp).joinpath('mut_%02d.py' % i)
            target.write_bytes(source.encode('ascii'))
            cmd = [sys.executable, '-B', '-S']
            if sys.flags.optimize:
                cmd.append('-O')
            proc = subprocess.run(cmd + [str(target)], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            need(proc.returncode == 1 and proc.stdout.startswith(b'REJECT: ') and not proc.stderr,
                 'physical mutation %s survived or did not fail mathematically' % i)
            need(b'source width' not in proc.stdout and b'forbidden syntax' not in proc.stdout,
                 'mutant rejected for format instead of mathematics')
    print('PASS: %s distinct physical mutants, %s explicit refusals, all child stderr empty.' %
          (len(mutants), len(mutants)))


def main():
    p = Path(__file__)
    b = p.read_bytes()
    data = b.decode('ascii')
    need(b.endswith(b'\n') and b'\r' not in b and not b.startswith(b'#!'), 'source format')
    need(max(map(len, data.splitlines())) <= 115, 'source width')
    tree = ast.parse(data)
    need(not any(isinstance(x, (ast.Assert, ast.Div)) for x in ast.walk(tree)), 'forbidden syntax')
    need(not any(isinstance(x, ast.Constant) and isinstance(x.value, float) for x in ast.walk(tree)),
         'floating literal')
    checks()
    if sys.argv[1:] == ['--mutations']:
        mutations(p, data)
    else:
        need(len(sys.argv) == 1, 'unexpected argument')


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    try:
        main()
    except Refusal as exc:
        print('REJECT: ' + str(exc))
        sys.exit(1)
