import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
K = ((5, 0), (-3, 4), (-3, -4))
W = (6, 5, 5)
Z = (0, 0)


class Failure(Exception):
    pass


def need(ok, tag):
    if not ok:
        raise Failure(tag)


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def scale(k, a):
    return k * a[0], k * a[1]


def sq(a):
    return a[0] * a[0] + a[1] * a[1]


def cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def gram():
    need(sum(W) == 16 and min(W) == 5, 'positive-weights')
    g = tuple(tuple(dot(p, q) for q in K) for p in K)
    need(g == ((25, -15, -15), (-15, 25, -7), (-15, -7, 25)), 'gram')
    b = tuple(sum(w * p[j] for w, p in zip(W, K)) for j in range(2))
    need(b == (0, 0), 'barycenter')
    m = [[sum(w * p[i] * p[j] for w, p in zip(W, K)) for j in range(2)] for i in range(2)]
    need(m == [[240, 0], [0, 160]], 'covariance')
    need(max(abs(g[i][j]) for i in range(3) for j in range(i)) == 15, 'off-diagonal')
    need(39 < 7 * 7 and 12 + 7 == 19, 'strict-scalar-gap')


def image(row, p):
    return add(scale(p[0], row[0]), scale(p[1], row[1]))


def scalar():
    n = sat = endpoints = nonreal = 0
    coords = (-20, -19, -16, -12, -10, -3, 0, 3, 10, 12, 16, 19, 20)
    for t in itertools.product(coords, repeat=4):
        row = (t[:2], t[2:])
        r2 = sum(sq(z) for z in row)
        if r2 > 400:
            continue
        n += 1
        nonreal += int(bool(t[1] or t[3]))
        vals = tuple(image(row, p) for p in K)
        for p, v in zip(K, vals):
            ortho = image(row, (-p[1], p[0]))
            need(sq(v) + sq(ortho) == 25 * r2, 'orthogonal-split')
        hits = [v for v in vals if sq(v) > 95 * 95]
        need(len(hits) <= 1, 'single-near-contact')
        center = scale(-1, hits[0]) if hits else Z
        sat += int(bool(hits))
        for v in vals:
            middle = add(scale(40, v), center)
            need(sq(middle) <= 3900 * 3900, 'scalar-disk')
            for sign in (-1, 1):
                pt = add(middle, (sign * 100, 0))
                need(sq(pt) <= 4000 * 4000, 'endpoint-feasible')
                endpoints += 1
        left, right = (center[0] - 100, center[1]), (center[0] + 100, center[1])
        need(sq(add(right, scale(-1, left))) == 40000, 'separated-tails')
    need(0 < sat < n and nonreal > 0, 'scalar-coverage')
    return n, sat, endpoints, nonreal


def norm2(v):
    return sum(sq(z) for z in v)


def head_bound(a, num, den):
    c0 = (a[0][0], a[1][0])
    c1 = (a[0][1], a[1][1])
    x = num - den * norm2(c0)
    y = num - den * norm2(c1)
    rr = sum(dot(s, t) for s, t in zip(c0, c1))
    ii = sum(cross(s, t) for s, t in zip(c0, c1))
    return x >= 0 and y >= 0 and x * y >= den * den * (rr * rr + ii * ii)


def operators():
    total = units = strict = nonreal = zero_gap = 0
    vals = ((0, 0), (1, 0), (-2, 0), (3, 0), (4, 0), (0, 2), (-1, 1))
    tails = ((Z, Z), ((1, 0), Z), ((0, -1), (1, 1)), ((2, 0), (0, 2)), ((4, 0), Z))
    for a, b, c, e in itertools.product(vals, repeat=4):
        A = ((a, b), (c, e))
        D = ((add(a, (-4, 0)), b), (c, add(e, (-4, 0))))
        ak = [(image(A[0], p), image(A[1], p)) for p in K]
        q = sum(w * (p[0] * v[0][0] + p[1] * v[1][0]) for w, p, v in zip(W, K, ak))
        idk = [[(4 * x, 0) for x in p] for p in K]
        cov = 240 * (sq(D[0][0]) + sq(D[1][0])) + 160 * (sq(b) + sq(D[1][1]))
        for tail in tails:
            total += 1
            y = [[add(z[j], scale(5, tail[j])) for j in range(2)] for z in ak]
            dis = [[add(s, scale(-1, t)) for s, t in zip(row, pk)] for row, pk in zip(y, idk)]
            h = sum(w * norm2(row) for w, row in zip(W, dis))
            h1 = sum(w * norm2(row) for w, row in zip(W, y)) + 6400 - 8 * q
            need(h == h1, 'exposure-expansion')
            need(h == cov + 400 * norm2(tail), 'variance-split')
            if not head_bound(A, 16, 1) or max(map(norm2, y)) > 400:
                continue
            units += 1
            nonreal += int(any(z[1] for row in A for z in row) or any(z[1] for z in tail))
            gap = 1600 - q
            need(gap >= 0 and h <= 8 * gap, 'slice-deficit')
            need(head_bound(D, 512 * gap, 8000), 'head-error-bound')
            need(8000 * max(map(norm2, dis)) <= 12800 * gap, 'generators-error-bound')
            if gap == 0:
                zero_gap += 1
                need(A == (((4, 0), Z), (Z, (4, 0))) and not norm2(tail), 'singleton-slice')
            else:
                strict += 1
    need(zero_gap == 1 and 0 < strict < total and nonreal > 0, 'operator-coverage')
    return total, units, strict, nonreal, zero_gap


def run():
    gram()
    s = scalar()
    o = operators()
    print('field=real+complex; Gram, positive barycenter and frame verified')
    print('scalar rows, contacts, endpoint tests, nonreal rows:', *s)
    print('operator-tail pairs, contractions, positive gap, nonreal contractions, zero gap:', *o)
    print('integer checks only; infinite-dimensional assertions proved in manuscript')


# Replace exactly one executable source line per case; never change the expected-output tests.
MUT = (
    ('K = ((5, 0), (-3, 4), (-3, -4))', 'K = ((5, 0), (-3, 4), (-3, 4))'),
    ('W = (6, 5, 5)', 'W = (5, 6, 5)'),
    ('return a[0] + b[0], a[1] + b[1]', 'return a[0] + b[0], a[1] - b[1]'),
    ('return k * a[0], k * a[1]', 'return k * a[0], a[1]'),
    ('return a[0] * a[0] + a[1] * a[1]', 'return a[0] * a[0] - a[1] * a[1]'),
    ('return a[0] * b[0] + a[1] * b[1]', 'return a[0] * b[0] - a[1] * b[1]'),
    ('return add(scale(p[0], row[0]), scale(p[1], row[1]))',
     'return add(scale(p[1], row[0]), scale(p[1], row[1]))'),
    ('ortho = image(row, (-p[1], p[0]))', 'ortho = image(row, (p[1], p[0]))'),
    ('hits = [v for v in vals if sq(v) > 95 * 95]', 'hits = [v for v in vals if sq(v) > 40 * 40]'),
    ('center = scale(-1, hits[0]) if hits else Z', 'center = hits[0] if hits else Z'),
    ('middle = add(scale(40, v), center)', 'middle = add(scale(41, v), center)'),
    ('pt = add(middle, (sign * 100, 0))', 'pt = add(middle, (sign * 500, 0))'),
    ('left, right = (center[0] - 100, center[1]), (center[0] + 100, center[1])',
     'left, right = (center[0] - 100, center[1]), (center[0] + 99, center[1])'),
    ('D = ((add(a, (-4, 0)), b), (c, add(e, (-4, 0))))',
     'D = ((add(a, (-3, 0)), b), (c, add(e, (-4, 0))))'),
    ('idk = [[(4 * x, 0) for x in p] for p in K]', 'idk = [[(3 * x, 0) for x in p] for p in K]'),
    ('cov = 240 * (sq(D[0][0]) + sq(D[1][0])) + 160 * (sq(b) + sq(D[1][1]))',
     'cov = 160 * (sq(D[0][0]) + sq(D[1][0])) + 240 * (sq(b) + sq(D[1][1]))'),
    ('y = [[add(z[j], scale(5, tail[j])) for j in range(2)] for z in ak]',
     'y = [[add(z[j], scale(4, tail[j])) for j in range(2)] for z in ak]'),
    ('h1 = sum(w * norm2(row) for w, row in zip(W, y)) + 6400 - 8 * q',
     'h1 = sum(w * norm2(row) for w, row in zip(W, y)) + 6400 - 4 * q'),
    ('gap = 1600 - q', 'gap = 1500 - q'),
    ('if not head_bound(A, 16, 1) or max(map(norm2, y)) > 400:',
     'if not head_bound(A, 16, 1) or max(map(norm2, y)) > 1600:'),
)


def mode():
    return (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)


def mutations():
    src = Path(__file__).read_bytes().decode('ascii').splitlines(keepends=True)
    flags = (['-B'] if mode()[0] else []) + (['-S'] if mode()[1] else [])
    flags += ['-O'] * mode()[2]
    child_env = dict(os.environ, RANK_TWO_CHECK_MODE=','.join(map(str, mode())))
    with tempfile.TemporaryDirectory() as td:
        for index, (old, new) in enumerate(MUT):
            ids = [i for i, line in enumerate(src) if line.strip() == old]
            need(len(ids) == 1, 'nonunique-mutant')
            changed = src.copy()
            pos = ids[0]
            changed[pos] = changed[pos].replace(old, new)
            need(sum(x != y for x, y in zip(src, changed)) == 1, 'not-one-line')
            path = Path(td, 'mutation_%02d.py' % index)
            path.write_bytes(''.join(changed).encode('ascii'))
            r = subprocess.run([sys.executable, *flags, str(path)], capture_output=True, env=child_env)
            need(r.returncode == 7 and r.stdout.startswith(b'REJECT:') and not r.stderr, 'survivor-%d' % index)
    print('physical one-line mathematical mutants rejected:', len(MUT))


if __name__ == '__main__':
    expected = os.environ.get('RANK_TWO_CHECK_MODE')
    if expected and expected != ','.join(map(str, mode())):
        sys.exit(3)
    try:
        run()
        if sys.argv[1:] == ['--mutate']:
            mutations()
        elif sys.argv[1:]:
            sys.exit(2)
    except Failure as exc:
        print('REJECT:', exc)
        sys.exit(7)
