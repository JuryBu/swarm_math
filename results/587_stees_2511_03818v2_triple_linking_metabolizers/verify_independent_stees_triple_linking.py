"""Independent certificates for the odd-characteristic triple-linking construction."""
import ast
import sys
import tempfile
import subprocess
from collections import Counter
from itertools import combinations, product
from math import comb
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Disagreement(Exception):
    pass


def check(ok, label):
    if not ok:
        raise Disagreement(label)


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def gram(rows, m, p):
    actions = [[dot(r, c) % p for c in zip(*m)] for r in rows]
    return [[dot(a, b) % p for b in rows] for a in actions]


def reduce_rows(rows, p, limit=None):
    a = [[v % p for v in r] for r in rows]
    piv = []
    for j in range(limit if limit is not None else len(a[0])):
        i = len(piv)
        k = next((t for t in range(i, len(a)) if a[t][j]), None)
        if k is None:
            continue
        a[i], a[k] = a[k], a[i]
        s = pow(a[i][j], -1, p)
        a[i] = [v * s % p for v in a[i]]
        for t in range(len(a)):
            if t != i and a[t][j]:
                m = a[t][j]
                a[t] = [(v - m * w) % p for v, w in zip(a[t], a[i])]
        piv.append(j)
        if len(piv) == len(a):
            break
    return a, piv


def inverse(m, p):
    k = len(m)
    a, piv = reduce_rows([v + w for v, w in zip(m, identity(k))], p, k)
    check(len(piv) == k, 'invertibility')
    return [r[k:] for r in a]


def det(m, p):
    a = [list(r) for r in m]
    z = 1
    for i in range(len(a)):
        k = next((t for t in range(i, len(a)) if a[t][i] % p), None)
        if k is None:
            return 0
        if i != k:
            a[i], a[k] = a[k], a[i]
            z = -z
        pivot = a[i][i] % p
        z = z * pivot % p
        for t in range(i + 1, len(m)):
            h = a[t][i] * pow(pivot, -1, p) % p
            a[t] = [(v - h * w) % p for v, w in zip(a[t], a[i])]
    return z


def symbol(v, p):
    v %= p
    return 0 if v == 0 else (1 if pow(v, (p - 1) // 2, p) == 1 else -1)


def mul(v, w, p, d):
    a, b = v
    x, y = w
    return ((a * x + d * b * y) % p, (a * y + b * x) % p)  # M01


def norm(v, p, d):
    a, b = v
    return (a * a - d * b * b) % p  # M02


def qeval(v, p, d, delta, c):
    x, y, z = v[:2], v[2:4], v[4:]
    xx = mul(x, x, p, d)
    yy = mul(y, y, p, d)
    ddy = mul(delta, yy, p, d)
    return (xx[0] - ddy[0] + c * norm(y, p, d) + norm(z, p, d)) % p  # M03


def projective(q, n):
    for j in range(n):
        for tail in product(range(q), repeat=n - j - 1):
            yield (0,) * j + (1,) + tail


def fields(p):
    d = next(t for t in range(2, p) if symbol(t, p) == -1)
    sq = {mul(v, v, p, d) for v in product(range(p), repeat=2)}
    check(len(sq) == 1 + (p * p - 1) // 2, 'extension squares')
    delta = (1, 1) if p == 3 else next(v for v in product(range(p), repeat=2) if v not in sq)
    check(delta not in sq, 'delta nonsquare')
    n = norm(delta, p, d)
    vals = [symbol(t * t - n, p) for t in range(p)]
    check(symbol(n, p) == -1 and vals.count(1) == (p - 1) // 2 and sum(vals) == -1, 'norm and count')
    c = next(t for t in range(p) if vals[t] == symbol(-1, p))
    e = identity(6)
    q = lambda x: qeval(x, p, d, delta, c)
    half = pow(2, -1, p)
    a = [[(q([v + w for v, w in zip(x, y)]) - q(x) - q(y)) * half % p for y in e] for x in e]
    h, j = delta
    f = [[0] * 6 for _ in e]
    f[0][0] = 1  # M04
    f[1][1] = d  # M05
    f[2][2] = c - h  # M06
    f[2][3] = f[3][2] = -d * j  # M07
    f[3][3] = -d * (c + h)  # M08
    f[4][4] = 1  # M09
    f[5][5] = -d  # M10
    check(a == [[t % p for t in r] for r in f], 'three symmetric blocks')
    blocks = [det([r[i:i + 2] for r in a[i:i + 2]], p) for i in (0, 2, 4)]
    check(blocks == [d % p, -d * (c * c - n) % p, -d % p], 'three block determinants')
    target = d ** 3 * (c * c - n) % p  # M11
    check(det(a, p) == target and symbol(-target, p) == -1, 'signed discriminant')
    ai = inverse(a, p)
    check([[dot(r, s) % p for s in zip(*ai)] for r in a] == e, 'inverse in evaluation-dual bases')
    diag = [1, -d] * 3  # M12
    bu = [[diag[i] * ai[i][j] * diag[j] % p for j in range(6)] for i in range(6)]
    # Images of standard U vectors in U* in extension coordinates, solving D ell = B u.
    flat = [[pow(diag[j], -1, p) * v % p for j, v in enumerate(r)] for r in bu]
    check(gram(flat, a, p) == bu, 'isometry including conjugation')
    v = list(range(1, 7))
    for k in range(6):
        cov = sum(flat[k][j] * (1 if not j % 2 else -d) * v[j] for j in range(6))
        check(cov % p == dot(bu[k], v) % p, 'conjugate evaluation')
    count = 0
    if p <= 7:
        for line in projective(p * p, 3):
            v = tuple(t for u in line for t in (u % p, u // p))
            iv = tuple(t for i in range(0, 6, 2) for t in (d * v[i + 1] % p, v[i]))  # M13
            plus = [(x + y) % p for x, y in zip(v, iv)]
            check(q(v) or q(iv) or q(plus), 'nonzero restriction on each extension line')
            count += 1
        check(count == p ** 4 + p * p + 1, 'extension projective count')
    return d, delta, c, target, count, bu


def three(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def omega(a, b, c):
    # Multilinearly expand determinant in the real and imaginary columns; i squared is -1 in F9.
    ans = 0
    for x, y, z in ((0, 0, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1)):
        sign = 1 if x + y + z == 0 else -1  # M14
        u, v, w = [r[x] for r in (a, b, c)], [r[2 + y] for r in (a, b, c)], [r[4 + z] for r in (a, b, c)]
        ans += sign * three(u, v, w)
    return ans % 3


def add(a, b, sign):
    return [(v + sign * w) % 3 for v, w in zip(a, b)]


def explicit(bu):
    e = identity(8)
    m = [e[0], e[2], e[4], e[5], e[1], add(e[3], e[2], -1), add(e[6], e[7], 1), add(e[6], e[7], -1)]  # M15
    refs = ['100000', '001000', '000010', '000001', '010000', '002100', '000000', '000000']
    check([r[:6] for r in m] == [list(map(int, s)) for s in refs], 'eight projections')
    b = [r + [0, 0] for r in bu] + [[0] * 6 + r for r in identity(2)]
    fixed = ['10000000', '02000000', '00110000', '00100000', '00001000', '00000100', '00000010', '00000001']
    check(b == [list(map(int, s)) for s in fixed], 'all ambient Gram entries')
    signs = [1] * 4 + [-1] * 4
    check(gram(m, b, 3) == [[s * t % 3 for t in r] for s, r in zip(signs, e)], 'diagonal meridians')
    triples = list(combinations(range(8), 3))
    targ = dict(zip(('123', '136', '146', '245', '356', '456'), zip((1, 1, 1, 2, 2, 1), (1, 2, 2, 1, 2, 1))))
    seen = []
    for i, j, k in triples:
        w = omega(m[i], m[j], m[k])  # M16
        t = w * signs[i] * signs[j] * signs[k] % 3  # M17
        key = '%d%d%d' % (i + 1, j + 1, k + 1)
        check((w, t) == targ.get(key, (0, 0)), 'signed coefficient ' + key)
        if w:
            seen.append(key)
    check(len(triples) == 56 and len(seen) == 6, 'all triples')
    return m, b


def subspaces(n, r, p):
    for piv in combinations(range(n), r):
        free = [j for j in range(n) if j not in piv]
        var = [(i, j) for i, k in enumerate(piv) for j in free if j > k]
        for vals in product(range(p), repeat=len(var)):
            rows = [[int(j == k) for j in range(n)] for k in piv]
            for (i, j), v in zip(var, vals):
                rows[i][j] = v
            yield piv, free, rows


def lagrangians():
    # In E+E*, project to S <= E; kernel = Ann(S); choices above S are alternating forms on S.
    n, p = 4, 3
    for r in range(n + 1):
        for piv, free, s in subspaces(n, r, p):
            ker = [[0] * n + [int(k == j) for k in range(n)] for j in free]
            for v, j in zip(ker, free):
                for i, k in enumerate(piv):
                    v[n + k] = -s[i][j] % p  # M18
            pairs = list(combinations(range(r), 2))
            for vals in product(range(p), repeat=len(pairs)):
                lifts = [v + [0] * n for v in s]
                for (i, j), a in zip(pairs, vals):
                    lifts[i][n + piv[j]] = a  # M19
                    lifts[j][n + piv[i]] = -a % p  # M20
                yield lifts + ker


def standard(r, m):
    return [sum(v * w for v, w in zip(r, c)) % 3 for c in zip(*m)]


def weight(rows):
    return sum(omega(a, b, c) != 0 for a, b, c in combinations(rows, 3))


def census(m, b):
    hist = [Counter() for _ in range(3)]
    seen = set()
    for h in lagrangians():
        # e_i+e_(i+4) and e_i-e_(i+4) are hyperbolic partners in the diagonal meridian metric.
        mer = [add(x[:4], x[4:], 1) + add(x[:4], x[4:], -1) for x in h]  # M21
        mr, piv = reduce_rows(mer, 3)
        key = tuple(map(tuple, mr))
        check(len(piv) == 4 and key not in seen, 'unique four-space')
        seen.add(key)
        u = [standard(v, m) for v in mer]
        check(not any(any(r) for r in gram(u, b, 3)), 'isotropy in source metric')
        ur, _ = reduce_rows(u, 3)
        hr, _ = reduce_rows(h, 3)
        hy = [standard(add(x[:4], x[4:], 1) + add(x[:4], x[4:], -1), m) for x in hr]
        weights = (weight([standard(v, m) for v in mr]), weight(ur), weight(hy))
        for hh, k in zip(hist, weights):
            hh[k] += 1
    check(len(seen) == 2240 and all(hh[0] == 0 for hh in hist), 'no null Lagrangians')
    return [tuple(hh[i] for i in range(5)) for hh in hist]


def appendix(x, dual):
    # Coefficients of evaluation, indexed by triples in the lexicographic exterior-square basis.
    terms = (('123', '125 -134', '126 -234', '136 -235', '145', '146 245', '156 345', '246', '256 346', '356'),
             ('456', '-256 346', '156 -345', '-146 245', '236', '-136 -235', '126 234', '135', '-125 -134', '124'))
    keys = [''.join(str(i + 1) for i in t) for t in combinations(range(6), 3)]
    answer = [0] * 20
    for (a, b), labels in zip(((a, b) for a in range(4) for b in range(a, 4)), terms[dual]):
        for name in labels.split():
            answer[keys.index(name.lstrip('-'))] += (-1 if name.startswith('-') else 1) * x[a] * x[b]
    return tuple(t % 3 for t in answer)


def klein():
    e = identity(4)
    minors = []
    for x in projective(3, 4):
        j = next(i for i, v in enumerate(x) if v)
        rows = [[(x[a] * y[b] - x[b] * y[a]) % 3 for a, b in combinations(range(4), 2)]
                for i, y in enumerate(e) if i != j]  # M22
        rr, pv = reduce_rows(rows, 3)
        check(len(pv) == 3, 'rank of first ruling')
        v = tuple(three([r[a] for r in rows], [r[b] for r in rows], [r[c] for r in rows]) % 3
                  for a, b, c in combinations(range(6), 3))
        minors.append(v)
        bstar = [[r[5], -r[4], r[3], r[2], -r[1], r[0]] for r in rows]
        dualv = tuple(three([r[a] for r in bstar], [r[b] for r in bstar], [r[c] for r in bstar]) % 3
                      for a, b, c in combinations(range(6), 3))
        for side, value in enumerate((v, dualv)):
            check(tuple((-1) ** j * t % 3 for t in value) == appendix(x, side), 'Klein Appendix A coordinates')
    check(len(set(minors)) == 40, '40 ruling points')
    tensors = [tuple(v) for v in identity(20)]
    for i, j in combinations(range(20), 2):
        for t in (1, 2):
            tensors.append(tuple(int(k == i) + t * int(k == j) for k in range(20)))
    for s in range(1, 65):
        state = s
        v = []
        for _ in range(20):
            state = (48271 * state) % 2147483647
            v.append(state % 3)
        tensors.append(tuple(v))
    counts = [sum(dot(w, l) % 3 == 0 for l in minors) for w in tensors]
    check(len(tensors) == 464 and min(counts) >= 1, 'structured and dense tritensors')
    return min(counts), max(counts)


def ng(g, p):
    z = 2  # M23
    for j in range(1, g):
        z *= p ** j + 1  # M24
    return z


def counts():
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        for g in range(1, 13):
            q = ng(g, p)
            power = p ** comb(g, 3)  # M25
            check((q < power) == (g >= 6), 'first-moment threshold')
            lines = (p ** g - 1) * (p ** (g - 1) + 1) // (p - 1)  # M26
            inside = (p ** g - 1) // (p - 1)  # M27
            check(lines * (ng(g - 1, p) if g > 1 else 1) == q * inside, 'incident pairs')
            check(q < 4 * p ** comb(g, 2), 'product bound')
            if g >= 6:
                gap = g * (g - 1) * (g - 5) // 6  # M28
                check(gap == comb(g, 3) - comb(g, 2) and gap >= 5, 'exponent gap')
    check(ng(4, 3) == 2240 and ng(6, 3) == 44817920 and 3 ** comb(6, 3) == 3486784401, 'calibration')


def main():
    counts()
    for p in (3, 5, 7, 11, 13):
        d, delta, c, target, count, bu = fields(p)
        print('p=%d d=%d delta=%s c=%d det=%d lines_enumerated=%d' % (p, d, delta, c, target, count))
        if p == 3:
            m, b = explicit(bu)
    print('Klein 464 tensors x 40 first-ruling spaces; min,max null:', klein())
    h = census(m, b)
    check(h == [(0, 160, 720, 976, 384), (0, 176, 848, 800, 416), (0, 234, 690, 920, 396)],
          'canonical coordinate histograms')
    print('Lagrangians 2240; weight 0,1,2,3,4; meridian, ambient, hyperbolic RREF:', h)
    print('56 signed entries; six blocks; 120 first moments checked; PASS')


# Each item changes one executable mathematical expression, not its expected output.
EDITS = (
    ('+ d * b * y', '- d * b * y'), ('- d * b * b', '+ d * b * b'),
    ('- ddy[0]', '+ ddy[0]'), ('= 1', '= 2'), ('= d', '= -d'), ('c - h', 'c + h'),
    ('-d * j', 'd * j'), ('(c + h)', '(c - h)'), ('= 1', '= 2'), ('= -d', '= d'),
    ('d ** 3', '-d ** 3'), ('[1, -d]', '[1, d]'), ('d * v[i + 1] % p, v[i]', '0, 0'),
    ('else -1', 'else 1'), ('e[0], e[2]', 'e[2], e[0]'), ('m[i], m[j]', 'm[j], m[i]'),
    ('* signs[k]', '* 1'), ('-s[i][j]', 's[i][j]'), ('= a', '= 0'), ('-a % p', 'a % p'),
    ('add(x[:4], x[4:], -1)', 'add(x[:4], x[4:], 1)'), ('if i != j', 'if i == j'),
    ('= 2', '= 1'), ('** j + 1', '** j - 1'), ('comb(g, 3)', 'comb(g, 2)'),
    ('(p ** g - 1)', '(p ** g + 1)'), ('(p ** g - 1)', '(p ** g + 1)'), ('(g - 5)', '(g - 4)'),
)


def lint(data):
    check(all(0 < b < 128 for b in data) and 13 not in data and data.endswith(b'\n'), 'ASCII/LF')
    check(not data.startswith(b'#!') and max(map(len, data.splitlines())) <= 115, 'source form')
    check(b'bit' + b'_count' not in data, 'unsupported integer method')
    tree = ast.parse(data)
    check(not any(isinstance(n, (ast.Assert, ast.Div)) for n in ast.walk(tree)), 'syntax gate')
    check(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree)),
          'integer arithmetic')


def mutations(data):
    paths = Path(__file__).resolve()
    flags = []
    if sys.flags.dont_write_bytecode:
        flags.append('-B')
    if sys.flags.no_site:
        flags.append('-S')
    if sys.flags.optimize:
        flags.append('-' + 'O' * sys.flags.optimize)
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(EDITS, 1):
            lines = data.decode('ascii').splitlines(True)
            match = '  # M%02d' % idx
            indexes = [i for i, s in enumerate(lines) if s.rstrip().endswith(match)]
            check(len(indexes) == 1, 'unique mutant target')
            i = indexes[0]
            check(lines[i].count(old) == 1, 'unique expression ' + str(idx))
            lines[i] = lines[i].replace(old, new)
            body = ''.join(lines).encode('ascii')
            check(sum(x != y for x, y in zip(data.splitlines(), body.splitlines())) == 1, 'one line')
            f = Path(tmp, 'm%02d_%s' % (idx, paths.name))
            f.write_bytes(body)
            child = subprocess.run([sys.executable] + flags + [str(f), '--child'], capture_output=True)
            check(child.returncode == 13 and child.stderr.startswith(b'DISAGREEMENT: '),
                  'survived or abnormal child %d: %r %r' % (idx, child.returncode, child.stderr))
            print('M%02d killed(13): %s' % (idx, child.stderr.decode('ascii').strip()[14:]))
    print('PHYSICAL MUTATIONS: %d/%d' % (len(EDITS), len(EDITS)))


if __name__ == '__main__':
    try:
        data = Path(__file__).read_bytes()
        lint(data)
        main()
        if sys.argv[1:] == ['--mutate']:
            mutations(data)
        elif sys.argv[1:] not in ([], ['--child']):
            raise ValueError('use --mutate or no arguments')
    except Disagreement as err:
        print('DISAGREEMENT: ' + str(err), file=sys.stderr)
        sys.exit(13)
