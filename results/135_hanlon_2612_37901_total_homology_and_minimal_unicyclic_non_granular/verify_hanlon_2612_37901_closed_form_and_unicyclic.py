from collections import defaultdict
from itertools import product
from math import gcd
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
import sys


def need(flag, msg):
    if not flag:
        print('MATH_FAIL ' + msg, file=sys.stderr)
        raise SystemExit(42)


def cut(a, b):
    q, r = divmod(a, b)
    need(r == 0, 'integer quotient')
    return q


def pop(x):
    return bin(x).count('1')


def rank(cols, p):
    basis = {}
    for col in cols:
        v = dict(col)
        while v:
            r = min(v)
            if r not in basis:
                basis[r] = v
                break
            w = basis[r]
            a, b = w[r], v[r]
            u = {i: a * v.get(i, 0) - b * w.get(i, 0) for i in v.keys() | w.keys()}
            if p:
                u = {i: c % p for i, c in u.items()}
            else:
                g = 0
                for c in u.values():
                    g = gcd(g, c)
                if g > 1:
                    u = {i: cut(c, g) for i, c in u.items()}
            v = {i: c for i, c in u.items() if c}
    return len(basis)


def hom(n, edges, chosen=None):
    edges = [tuple(sorted(e)) for e in edges]
    zs = [1 << (3 * i) for i in range(n)]
    m = n + len(edges)
    weights = zs + [zs[i] + zs[j] for i, j in edges]
    blocks = defaultdict(dict)
    for x in range(1 << m):
        w = sum(a for i, a in enumerate(weights) if x >> i & 1)
        if chosen is not None and w != chosen:
            continue
        d = pop(x)
        b = {}
        for k, (i, j) in enumerate(edges, n):
            if not (x >> i & 1 and x >> j & 1) or x >> k & 1:
                continue
            y = x ^ (1 << i) ^ (1 << j)
            e = pop(x % (1 << i)) + pop(x % (1 << j)) + 1 + pop(y % (1 << k))
            b[y | (1 << k)] = 1 - 2 * (e % 2)
        blocks[w, d][x] = b
    ranks = {}
    for (w, d), blk in blocks.items():
        for v in blk.values():
            sq = defaultdict(int)
            for y, a in v.items():
                for z, b in blocks[w, d - 1][y].items():
                    sq[z] += a * b
            need(not any(sq.values()), 'boundary squared')
        ranks[w, d] = tuple(rank(blk.values(), p) for p in (0, 2))
    hs = defaultdict(dict)
    for (w, d), blk in blocks.items():
        a = ranks[w, d]
        b = ranks.get((w, d + 1), (0, 0))
        dim = tuple(len(blk) - u - v for u, v in zip(a, b))
        if any(dim):
            hs[w][d] = dim
    return hs


def ep(n):
    return [(i, i + 1) for i in range(n - 1)]


def cyc(n):
    return ep(n) + [(0, n - 1)]


def betti(n):
    h = hom(n, cyc(n))
    beta = [0] * (2 * n + 1)
    for row in h.values():
        need(len(row) == 1, 'cycle degree')
        d, (a, b) = next(iter(row.items()))
        need(a == b, 'characteristic two')
        beta[d] += a
    return beta


TE = (((1, 0), (0, 0)), ((-1, -1), (1, 0)), ((0, 1), (-1, -1)), ((0, 0), (0, 1)))


def mm(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(row, col)) for col in zip(*b)) for row in a)


def eye(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def transfer():
    for a, b in product(range(2), repeat=2):
        for k in range(4):
            s = k - a - b
            want = 1 - 2 * ((s + b) % 2) if s in (0, 1) else 0
            need(TE[k][a][b] == want, 'transfer coefficient')
    smat = tuple(
        tuple(
            sum(m[divmod(i, 2)[0]][divmod(j, 2)[0]] * m[i % 2][j % 2] for m in TE)
            for j in range(4)
        )
        for i in range(4)
    )
    want = ((2, 1, 1, 2), (-1, 0, -2, -1), (-1, -2, 0, -1), (2, 1, 1, 2))
    need(smat == want, 'tensor matrix')
    power = eye(4)
    l0, l1 = 2, 1
    for n in range(1, 8):
        power = mm(power, smat)
        luc = l1
        l0, l1 = l1, l0 + l1
        need(sum(power[i][i] for i in range(4)) == (1 << n) * (luc + 1), 'tensor trace')
        if n < 3:
            continue
        nz, tot = 0, 0
        for word in product(range(4), repeat=n):
            v = eye(2)
            for k in word:
                v = mm(v, TE[k])
            c = v[0][0] + v[1][1]
            nz += abs(c) == 2
            tot += abs(c)
        need(3 * nz == (1 << n) + 2 * (1 - 2 * (n % 2)), 'resonant count')
        need(3 * tot == 3 * (1 << n) * luc + (1 << n) - 4 * (1 - 2 * (n % 2)), 'closed form')


def strip(w):
    if not w:
        return 0
    a = w[0]
    if a < 0 or a > 2:
        return None
    if len(w) == 1:
        return a if a < 2 else None
    b = w[1]
    if a == 0:
        v, sh = w[1:], 0
    elif a == 2:
        v, sh = (b - 1,) + w[2:], 2
    else:
        if b not in range(4):
            return None
        force = b in (1, 3)
        if len(w) == 2 and force:
            return None
        v = w[2:]
        if v:
            v = (v[0] - int(force),) + v[1:]
        sh = (1, 2, 2, 3)[b]
    x = strip(v)
    return None if x is None else x + sh


def pathcheck():
    for n in range(1, 6):
        h = hom(n, ep(n))
        for w in product(range(4), repeat=n):
            row = h.get(sum(c << (3 * i) for i, c in enumerate(w)), {})
            q = strip(w)
            need(row == ({} if q is None else {q: (1, 1)}), 'leaf recurrence')
        if n < 2:
            continue
        for w in product((1, 2), repeat=n):
            q = strip(w)
            v = strip((w[0] - 1,) + w[1:-1] + (w[-1] - 1,))
            wt = sum(w)
            need(q == (None if wt % 3 == 2 else divmod(2 * wt + 1, 3)[0]), 'path formula')
            need(q is None or v is None or q - v == 1, 'endpoint difference')


EXPECTED_BETTI = (
    (1, 3, 8, 12, 8, 3, 1),
    (1, 4, 14, 25, 28, 25, 14, 4, 1),
    (1, 5, 20, 41, 70, 90, 70, 41, 20, 5, 1),
    (1, 6, 27, 68, 146, 219, 238, 219, 146, 68, 27, 6, 1),
)


def cecheck():
    for n in range(3, 7):
        need(tuple(betti(n)) == EXPECTED_BETTI[n - 3], 'Betti vector')


def unicyclic():
    for n in range(3, 6):
        def grow(e, k):
            if k < n:
                for i in range(k):
                    grow(e + [(i, k)], k + 1)
                return
            for row in hom(n, e).values():
                need(sum(x[0] > 0 for x in row.values()) <= 1, 'minimal rational')
                if n < 5:
                    need(sum(x[1] > 0 for x in row.values()) <= 1, 'minimal binary')

        for j in range(3, n + 1):
            grow(cyc(j), j)
    e = cyc(3) + [(0, 3), (0, 4), (1, 5)]
    w = sum(1 << (3 * i) for i in range(6))
    need(hom(6, e, w)[w] == {4: (1, 1), 5: (1, 1)}, 'six vertex example')
    v = (2, 1, 0, 1, 1)
    w = sum(a << (3 * i) for i, a in enumerate(v))
    need(hom(5, e[:-1], w)[w] == {3: (0, 1), 4: (0, 1)}, 'five vertex example')


SUITES = dict(ce=cecheck, path=pathcheck, trans=transfer, uni=unicyclic)

CONTROLS = [
    ('ce', 'if not (x >> i & 1 and x >> j & 1)', 'if not (False and x >> i & 1 and x >> j & 1)'),
    ('ce', 'b[y | (1 << k)] = 1 - 2 * (e % 2)', 'b[y | (1 << k)] = 1'),
    ('ce', 'return len(basis)', 'return max(0, len(basis) - 1)'),
    ('ce', 'len(blk) - u - v', 'len(blk) - u'),
    ('ce', 'ranks.get((w, d + 1)', 'ranks.get((w, d + 2)'),
    ('path', 'v, sh = w[1:], 0', 'v, sh = w[1:], 1'),
    ('path', '(b - 1,) + w[2:], 2', '(b,) + w[2:], 2'),
    ('path', 'force = b in (1, 3)', 'force = b in (2, 3)'),
    ('path', '(1, 2, 2, 3)[b]', '(2, 2, 2, 3)[b]'),
    ('path', '(1, 2, 2, 3)[b]', '(1, 1, 2, 3)[b]'),
    ('path', '(1, 2, 2, 3)[b]', '(1, 2, 2, 2)[b]'),
    ('trans', '(((1, 0), (0, 0)),', '(((0, 0), (0, 0)),'),
    ('trans', '((-1, -1), (1, 0))', '((-1, 1), (1, 0))'),
    ('trans', '((0, 1), (-1, -1))', '((0, 1), (1, -1))'),
    ('trans', 'm[i % 2][j % 2] for m in TE', 'm[j % 2][i % 2] for m in TE'),
    ('trans', 'c = v[0][0] + v[1][1]', 'c = v[0][0] - v[1][1]'),
    ('uni', 'cyc(3) + [(0, 3), (0, 4), (1, 5)]', 'cyc(3) + [(0, 3), (0, 4), (0, 5)]'),
    ('uni', 'v = (2, 1, 0, 1, 1)', 'v = (1, 1, 0, 1, 1)'),
]


def physical():
    pre, sep, tail = Path(__file__).read_text(encoding='ascii').partition('CONTROLS = [')
    with TemporaryDirectory(prefix='dir135_') as temp:
        for k, (group, old, new) in enumerate(CONTROLS):
            need(pre.count(old) == 1, 'unique mutation ' + str(k))
            dest = Path(temp).joinpath('case' + str(k) + '.py')
            dest.write_bytes((pre.replace(old, new, 1) + sep + tail).encode('ascii'))
            cmd = [sys.executable, '-B', '-S']
            if sys.flags.optimize:
                cmd.append('-O')
            cmd.extend([str(dest), 'worker', group])
            run = subprocess.run(cmd, capture_output=True, check=False)
            if run.returncode != 42 or not run.stderr.startswith(b'MATH_FAIL '):
                print('CONTROL', k, run.returncode, run.stderr[:160], file=sys.stderr)
                raise SystemExit(43)
    print('Physical arithmetic mutants rejected:', len(CONTROLS))


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
    sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))
    if len(sys.argv) == 3 and sys.argv[1] == 'worker':
        SUITES[sys.argv[2]]()
        return
    for name, test in SUITES.items():
        test()
    print('HANLON_2612_37901_OK: totals 36,116,364,1172; minimal unicyclic non-granular Q=6, F2=5')
    physical()


if __name__ == '__main__':
    main()
