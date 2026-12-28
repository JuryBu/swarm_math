"""Exact path-power colour certificates.  Default: full.  --mutate: physical focused tests."""
import ast
import itertools
from fractions import Fraction as F
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(condition, label):
    if not condition:
        raise ValueError(label)


def tri(x):
    return x * (x - 1) // 2


def target(k, m, x):
    return F(tri(x) + tri(m - k * x + 1), x)


def opt_int(k, m):
    return min(range(1, m + 1), key=lambda x: (target(k, m, x), x))


def score(k, m, t):
    a, b = divmod(t, k)
    return F(k * tri(a) + b * a + k * tri(m - t + 1), t)


def opt_grid(k, m):
    return min(range(k, m + 1), key=lambda t: (score(k, m, t), t))


def blocks(k, lengths):
    return tuple(i % (k + 1) for i in range(k * (k + 1)) for _ in range(lengths[i % k]))


def witness(k, t):
    a, b = divmod(t, k)
    return blocks(k, (a,) * (k - b) + (a + 1,) * b)


def tally(word, m, k, periodic):
    n = len(word)
    e = [0] * (k + 1)
    for i, j in enumerate(word):
        for d in range(1, m + 1):
            if (periodic or i >= d) and word[(i - d) % n] == j:
                e[j] += 1
    return tuple(e)


def brute(word, m, k):
    return tuple(sum(b - a <= m for a, b in itertools.combinations([i for i in range(len(word))
                     if word[i] == j], 2)) for j in range(k + 1))


def canonical(word):
    ids = {}
    return tuple(ids.setdefault(x, len(ids)) for x in word)


def graph(k, m):
    states = [(0,)]
    for _ in range(1, m):
        states = [s + (x,) for s in states for x in range(min(k, max(s) + 1) + 1)]
    ids = {s: i for i, s in enumerate(states)}
    return [tuple((ids[canonical(s[1:] + (x,))], s.count(x)) for x in range(k + 1)) for s in states]


def karp(arcs):
    n = len(arcs)
    rows = [[0] * n]
    for _ in range(n):
        row = [None] * n
        for u, es in enumerate(arcs):
            for v, w in es:
                z = rows[-1][u] + w
                if row[v] is None or z < row[v]:
                    row[v] = z
        rows.append(row)
    return min(max(F(rows[n][v] - rows[i][v], n - i) for i in range(n)) for v in range(n))


def potential(arcs, value):
    q, p = value.denominator, value.numerator
    h = [0] * len(arcs)
    for _ in range(len(arcs)):
        altered = False
        for u, es in enumerate(arcs):
            for v, w in es:
                z = h[u] + q * w - p
                if h[v] > z:
                    h[v] = z
                    altered = True
        if not altered:
            break
    check(all(q * w - p + h[u] - h[v] >= 0 for u, es in enumerate(arcs) for v, w in es), 'dual')
    return len(h), sum(map(len, arcs))


ROWS = [(2,1,2,3,1,3), (2,1,2,4,1,2), (2,1,1,5,4,5), (3,1,1,6,1,1),
        (3,4,3,7,9,7), (4,3,2,8,3,2), (4,7,4,8,7,4), (5,2,1,9,2,1),
        (5,11,5,10,11,5), (6,5,2,11,27,11)]


def basic():
    check(tri(-2) == 3 and target(4, 5, 2) == 2, 'polynomial binomials')
    check(witness(2, 3) == tuple(map(int, '011200122')), 'period')
    for m, (x, p, q, t, a, b) in enumerate(ROWS, 3):
        check(opt_int(2, m) == x and target(2, m, x) == F(p, q), 'integer table')
        check(opt_grid(2, m) == t and score(2, m, t) == F(a, b), 'grid table')
        word = witness(2, t)
        e = tally(word, m, 2, True)
        check(all(word.count(j) == t and F(e[j], t) == F(a, b) for j in range(3)), 'density')
        for _ in range(3):
            sample = word * (_ + 1)
            path = tally(sample, m, 2, False)
            check(path == brute(sample, m, 2), 'direct path')
            loss = [(_ + 1) * e[j] - path[j] for j in range(3)]
            check(min(loss) >= 0 and sum(loss) <= tri(m + 1), 'boundary')
        arb = tuple((v + 1) % 3 for v in word[1:]) + (2,)
        check(tally(arb, m, 2, True) == tuple(y - z for y, z in zip(brute(arb * 2, m, 2),
                                                                  brute(arb, m, 2))), 'cyclic oracle')
    m, x = 5, 2
    for _ in range(20):
        check(m * (m + 1) == 5 * x * (x + 1), 'Pell equation')
        check(target(2, m, x) == target(2, m, x + 1), 'tie')
        check(target(2, m, x) - score(2, m, 2 * x + 1) == F(1, 2 * x + 1), 'strict gap')
        m, x = 9 * m + 20 * x + 14, 4 * m + 9 * x + 6
    m, x = 2, 1
    for _ in range(15):
        check(m * (m + 1) == 5 * x * x + 1, 'offset family')
        check(5 * x * x - 3 * x < m * (m + 1) <= 5 * x * x + 3 * x, 'grid root')
        check(score(2, m, 2 * x) == target(2, m, x), 'sharp offset')
        m, x = 9 * m + 20 * x + 4, 4 * m + 9 * x + 2
    for k in range(2, 8):
        for m in range(k + 1, 53):
            x, t = opt_int(k, m), opt_grid(k, m)
            check((x - 1) * x * (k * k + 1) < m * (m + 1) <= x * (x + 1) * (k * k + 1), 'difference')
            check(m - t <= t // k, 'full bridge')
            gate = lambda z: z * (z + 1) + (z // k) * (z // k + 1)
            check(gate(t - 1) < m * (m + 1) <= gate(t), 'grid root bracket')
            for z in range(k, m):
                d = score(k, m, z + 1) - score(k, m, z)
                h = tri(z // k + 1) - z * (m - z) - tri(m - z + 1)
                check(d * z * (z + 1) == k * h, 'grid difference')
            word = witness(k, t)
            check(all(F(g, t) == score(k, m, t) for g in tally(word, m, k, True)), 'general block')
    check(canonical((2, 1, 2, 0)) == (0, 1, 0, 2), 'orbit')


def small_duals():
    for m in range(3, 7):
        arcs = graph(2, m)
        check(len(arcs) == (3 ** m + 3) // 6, 'orbit count')
        val = score(2, m, opt_grid(2, m))
        check(karp(arcs) == val, 'Karp')
        check(potential(arcs, val) == (len(arcs), 3 * len(arcs)), 'dual dimensions')
    try:
        potential(graph(2, 3), F(1, 2))
    except ValueError as err:
        check(str(err) == 'dual', 'negative cycle diagnostic')
    else:
        check(False, 'false dual survives')


def mixed():
    alternators = [F(4,5), F(4,5), F(4,5), F(9,7), F(9,7), F(16,9), F(16,9), F(25,11), F(25,11), F(36,13)]
    for m, row in enumerate(ROWS, 3):
        x = row[0]
        costs = []
        for lengths in itertools.product((x, x + 1), repeat=6):
            word = tuple(i % 3 for i in range(6) for _ in range(lengths[i]))
            counts = tally(word, m, 2, True)
            if lengths == (x, x + 1) * 3:
                check(all(F(e, word.count(j)) == alternators[m - 3] for j, e in enumerate(counts)), 'alternator')
            costs.append(max(F(e, word.count(j)) for j, e in enumerate(counts)))
        improved = m in (5, 7)
        best = F(row[4], row[5]) if improved else F(row[1], row[2])
        check(min(costs) == best and costs.count(best) == 1 + int(improved), 'asymmetric family')


def focused():
    mixed()
    basic()
    small_duals()


def full():
    focused()
    for m, row in enumerate(ROWS, 3):
        val = F(row[4], row[5])
        n, edges = potential(graph(2, m), val)
        print('m=%d ell=%d f=%s t=%d gamma=%s states=%d arcs=%d' %
              (m, row[0], F(row[1], row[2]), row[3], val, n, edges))
    print('PASS exact block, boundary, integer minima, Karp m=3..6, dual m=3..12, Pell and finite probes')


MUTATIONS = (
    ('return x * (x - 1) // 2', 'return x * (x + 1) // 2'),
    ('tri(m - k * x + 1)', 'tri(max(0, m - k * x + 1))'),
    ('(target(k, m, x), x)', '(target(k, m, x), -x)'),
    ('b * a + k * tri', 'b * (a + 1) + k * tri'),
    ('tri(m - t + 1), t', 'tri(m - t), t'),
    ('(score(k, m, t), t)', '(score(k, m, t), -t)'),
    ('i % (k + 1) for i', 'i % k for i'),
    ('(a + 1,) * b', '(a + 2,) * b'),
    ('if (periodic or i >= d)', 'if (periodic or i > d)'),
    ('word[(i - d) % n]', 'word[(i - d + 1) % n]'),
    ('sum(b - a <= m', 'sum(b - a < m'),
    ('ids.setdefault(x, len(ids))', 'ids.setdefault(x, 1 + len(ids))'),
    ('min(k, max(s) + 1)', 'min(k, max(s))'),
    ('s[1:] + (x,)', 's[:-1] + (x,)'),
    ('s.count(x))', 's.count(x) + 1)'),
    ('z = rows[-1][u] + w', 'z = rows[-1][u] - w'),
    ('z < row[v]', 'z > row[v]'),
    ('n - i) for i', 'n - i + 1) for i'),
    ('z = h[u] + q * w - p', 'z = h[u] + q * w + p'),
    ('h[u] - h[v] >= 0', 'h[u] - h[v] >= -10000'),
    ('9 * m + 20 * x + 14', '9 * m + 20 * x + 13'),
    ('4 * m + 9 * x + 6', '4 * m + 9 * x + 5'),
    ('9 * m + 20 * x + 4,', '9 * m + 20 * x + 5,'),
    ('(z // k) * (z // k + 1)', '(z // k) * (z // k + 2)'),
    ('costs.append(max(F(e,', 'costs.append(min(F(e,'),
    ('k * h,', '(k + 1) * h,'),
)


def mutate():
    source = Path(__file__).read_bytes().decode('ascii')
    body, meta = source.split('\nMUTATIONS = ', 1)
    flags = ['-B', '-S'] + (['-O'] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(MUTATIONS):
            check(body.count(old) == 1, 'nonunique mutation %d' % i)
            mutant = body.replace(old, new) + '\nMUTATIONS = ' + meta
            ast.parse(mutant)
            path = Path(tmp).joinpath('m%d.py' % i)
            path.write_bytes(mutant.encode('ascii'))
            cmd = [sys.executable] + flags + [str(path), '--focused', str(sys.flags.optimize)]
            run = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=45)
            check(run.returncode and b'mode mismatch' not in run.stderr and
                  (b'ValueError:' in run.stderr or b'KeyError:' in run.stderr), 'mutant survived %d' % (i + 1))
    print('PASS %d of %d declared single-line physical mutants' % (len(MUTATIONS), len(MUTATIONS)))


if __name__ == '__main__':
    if sys.argv[1:] == ['--mutate']:
        mutate()
    elif sys.argv[1:2] == ['--focused']:
        check(sys.flags.dont_write_bytecode and sys.flags.no_site and
              int(sys.argv[2]) == sys.flags.optimize, 'mode mismatch')
        focused()
    elif not sys.argv[1:]:
        full()
    else:
        raise ValueError('usage: no arguments, or --mutate')
