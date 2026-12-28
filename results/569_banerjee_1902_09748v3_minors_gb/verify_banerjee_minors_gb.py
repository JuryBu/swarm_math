import sys
sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
import itertools
import subprocess
import tempfile
from pathlib import Path


class Mismatch(Exception):
    pass


def ck(ok, label):
    if not ok:
        raise Mismatch(label)


def sign(seq):
    inv = sum(a > b for i, a in enumerate(seq) for b in seq[i + 1:])  # M01
    return 1 - 2 * (inv % 2)  # M02


def digit(k, i):
    return (k >> (5 * i)) & 31  # M03


def lcmkey(a, b, cells):
    return sum(max(digit(a, i), digit(b, i)) << (5 * i) for i in range(cells))  # M04


def guard(cells):
    return sum(16 << (5 * i) for i in range(cells))  # M05


def divides(a, b, g):
    return ((b + g - a) & g) == g  # M06


def var(i, j, m, n):
    return 1 << (5 * (m * n - 1 - i * n - j))  # M07


def delta(cols, n):
    m = len(cols)
    return {sum(var(i, j, m, n) for i, j in enumerate(p)): sign(p) for p in itertools.permutations(cols)}  # M08


def addto(d, k, a):
    v = d.get(k, 0) + a  # M09
    if v:
        d[k] = v
    elif k in d:
        del d[k]


def mult(a, b):
    c = {}
    for k, v in a.items():
        for l, w in b.items():
            addto(c, k + l, v * w)  # M10
    return c


def axpy(d, c, s, b):
    for k, v in b.items():
        addto(d, k + s, c * v)  # M11


def generators(m, n, flags):
    out = {}
    menus = [itertools.combinations(range(a - 1, b), m) for a, b in flags]  # M12
    raw = 0
    for choice in itertools.product(*menus):
        raw += 1
        key = tuple(sorted(choice))
        if key in out:
            continue
        p = {0: 1}
        for cols in key:
            p = mult(p, delta(cols, n))
        diag = sum(var(i, j, m, n) for cols in key for i, j in enumerate(cols))  # M13
        ck(max(p) == diag and p[diag] == 1, 'monic diagonal')
        out[key] = p
    return raw, list(out.values())


def reduce_zero(p, basis, g):
    steps = 0
    while p:
        k = max(p)
        for u, b in basis:
            if divides(u, k, g):
                c = -p[k]  # M14
                axpy(p, c, k - u, b)  # M15
                ck(not p or max(p) < k, 'descending normal form')
                steps += 1
                break
        else:
            return False, steps
    return True, steps


def test_pairs(m, n, polys):
    basis = sorted(((max(b), b) for b in polys), key=lambda v: -v[0])
    cells = m * n
    g = guard(cells)
    pairs = steps = nonzero = 0
    for i, (u, f) in enumerate(basis):
        for v, h in basis[:i]:
            pairs += 1
            w = lcmkey(u, v, cells)
            p = {}
            axpy(p, 1, w - u, f)  # M16
            axpy(p, -1, w - v, h)  # M17
            ck(not p or max(p) < w, 'S cancellation')
            ok, t = reduce_zero(p, basis, g)
            steps += t
            nonzero += int(not ok)
            if not ok:
                return pairs, steps, nonzero
    return pairs, steps, nonzero


def meet(u, v):
    return tuple(min(a, b) for a, b in zip(u, v))  # M18


def join(u, v):
    return tuple(max(a, b) for a, b in zip(u, v))  # M19


def sorted_pair(u, v):
    return meet(u, v), join(u, v)


def rowsort(table):
    return tuple(tuple(sorted(row)) for row in zip(*table))  # M20


def valid(c, a, b):
    return a <= c[0] and c[-1] <= b and all(x < y for x, y in zip(c, c[1:]))  # M21


def wedge(a, b, r, n):
    pre, post = a[:r], b[r+1:]
    stream = a[r:] + b[:r+1]  # M22
    p = {}
    ck(len(stream) == len(a) + 1, 'shuffle arity')
    for ix in itertools.combinations(range(len(stream)), len(a) - r):
        rest = tuple(i for i in range(len(stream)) if i not in ix)
        p1 = pre + tuple(stream[i] for i in ix)
        p2 = tuple(stream[i] for i in rest) + post
        if min(len(set(p1)), len(set(p2))) != len(a):
            continue
        c = sign(ix + rest) * sign(p1) * sign(p2)  # M23
        t = mult(delta(tuple(sorted(p1)), n), delta(tuple(sorted(p2)), n))
        axpy(p, c, 0, t)
    return p


def laplace(z, r, n):
    p = {}
    heads = []
    for h, c in enumerate(z):
        b = delta(z[:h] + z[h+1:], n)  # M24
        x = var(r, c, len(z) - 1, n)
        heads.append(x + max(b))  # M25
        axpy(p, (-1) ** h, x, b)  # M26
    return p, tuple(heads)


def capacity_ok(t, key):
    return all(row.count(x) <= key[i].count(x) for i, row in enumerate(t) for x in set(row))  # M27


def legal(t, flags):
    cols = tuple(zip(*t))
    return all(tuple(sorted(row)) == tuple(row) for row in t) and all(
        valid(c, a, b) for c, (a, b) in zip(cols, flags))


def path(start, low, key, flags):
    p = [list(v) for v in start]
    steps = 0
    for i, row in enumerate(low):
        for j, a in enumerate(row):
            b = p[i][j]
            if a == b:
                continue
            ck(a < b and p[i].count(a) < key[i].count(a), 'spare occurrence')
            p[i][j] = a  # M28
            ck(legal(p, flags) and capacity_ok(p, key), 'legal lowering')
            steps += 1
    ck(tuple(map(tuple, p)) == low, 'meeting placement')
    return steps


def fibers(m, n, flags):
    groups = {}
    for cols in itertools.product(*(itertools.combinations(range(a, b + 1), m) for a, b in flags)):
        rows = rowsort(cols)
        ck(legal(rows, flags), 'sorted flags')
        for r in range(m):
            for v in range(1, n + 1):
                key = tuple(tuple(sorted(row + (v,))) if i == r else row for i, row in enumerate(rows))  # M29
                ck(capacity_ok(rows, key), 'fiber capacity')
                groups.setdefault(key, set()).add(rows)
    pairs = steps = 0
    for key, ts in groups.items():
        for a, b in itertools.combinations(sorted(ts), 2):
            low = tuple(meet(x, y) for x, y in zip(a, b))  # M30
            ck(legal(low, flags) and capacity_ok(low, key), 'feasible meet')
            pairs += 1
            steps += path(a, low, key, flags) + path(b, low, key, flags)
    return len(groups), pairs, steps


def small():
    ck(sign((2, 1, 3)) == -1 and sign((3, 1, 2)) == 1, 'parity')
    ck(digit(5 * 32 + 19, 0) == 19 and digit(5 * 32 + 19, 1) == 5, 'digits')
    ck(lcmkey(36, 97, 2) == 100 and guard(2) == 528, 'lcm and guard')
    ck(divides(33, 67, 528) and not divides(67, 33, 528), 'divisibility')
    ck(var(0, 0, 2, 3) == 32 ** 5 and var(1, 1, 2, 3) == 32, 'row lex')
    u, v = var(0, 0, 2, 2) + 1, 32 ** 2 + 32
    ck(delta((0, 1), 2) == {u: 1, v: -1}, 'determinant')
    d = {3: 5}
    axpy(d, -2, 1, {2: 2, 5: 3})
    ck(d == {3: 1, 6: -6}, 'shift and add')
    ck(mult({1: 2, 3: -1}, {2: 3, 0: 1}) == {1: 2, 3: 5, 5: -3}, 'convolution')
    raw, ps = generators(2, 4, [(1, 3), (2, 4)])
    ck((raw, len(ps)) == (9, 9), 'inclusive endpoints')
    stats = test_pairs(2, 4, ps)
    ck(stats[0] == 36 and stats[1] > 0 and stats[2] == 0, 'Buchberger seed')
    ck(reduce_zero({4: 1, 1: 1}, [(4, {4: 1})], guard(2)) == (False, 1), 'nonzero normal form')
    ck(sorted_pair((0, 4, 5), (1, 2, 6)) == ((0, 2, 5), (1, 4, 6)), 'compare exchange')
    ck(rowsort(((2, 3), (0, 4))) == ((0, 2), (3, 4)), 'row sorting')
    ck(valid((1, 3, 5), 1, 5) and not valid((1, 1, 4), 1, 5), 'strict chain')
    ck(not capacity_ok(((1, 1, 2),), ((1, 2, 3),)), 'repeated entry bound')
    h, p, t = fibers(2, 4, ((1, 3), (2, 4)))
    ck(h > 0 and p > 0 and t >= p, 'seed fiber moves')
    for m, n in ((2, 4), (3, 5)):
        for z in itertools.combinations(range(n), m + 1):
            for r in range(m):
                p, heads = laplace(z, r, n)
                ck(not p and [h for h, x in enumerate(heads) if x == max(heads)] == [r, r+1], 'Laplace pair')
        cols = list(itertools.combinations(range(n), m))
        for a in cols:
            for b in cols:
                for r, (i, j) in enumerate(zip(a, b)):
                    if i > j:
                        ck(not wedge(a, b, r, n), 'shuffle identity')


CASES = (
    (2, 4, ((1, 3), (2, 4))),
    (2, 4, ((1, 4), (2, 4))),
    (2, 5, ((1, 3), (2, 4), (3, 5))),
    (2, 5, ((1, 5), (2, 4), (3, 5))),
    (2, 6, ((1, 3), (2, 5), (4, 6))),
    (3, 5, ((1, 4), (2, 5), (2, 5))),
    (3, 6, ((1, 4), (2, 5), (3, 6))),
    (3, 6, ((1, 6), (2, 5), (3, 5))),
)


def main_checks():
    small()
    for m, n, flags in (CASES[2], CASES[4], CASES[6]):
        print('one-spare fibers', m, n, flags, 'groups/pairs/steps', fibers(m, n, flags))
    for m, n, flags in CASES:
        raw, ps = generators(m, n, flags)
        p, t, bad = test_pairs(m, n, ps)
        print(m, n, flags, 'raw', raw, 'distinct_products', len(ps), 'pairs', p, 'steps', t, 'nonzero', bad)
        ordered = all(a <= c and b <= d for (a, b), (c, d) in zip(flags, flags[1:]))
        if ordered:
            ck(not bad and 2*p == len(ps)*(len(ps)-1), 'all ordered pairs')


MUTS = (
    ('a > b', 'a == b'), ('1 - 2', '1 + 2'), ('& 31', '& 15'), ('max(', 'min('),
    ('16 <<', '8 <<'), ('b + g - a', 'a + g - b'), ('i * n - j', 'j * m - i'),
    (': sign(p)', ': 1'), ('+ a', '- a'), ('v * w', 'v + w'), ('c * v', 'c + v'),
    ('a - 1, b', 'a, b'), ('var(i, j', 'var(m-1-i, j'), ('-p[k]', 'p[k]'),
    ('k - u, b', 'k - u + 1, b'), ('w - u, f', 'w - u + 1, f'), ('-1, w', '1, w'),
    ('min(a, b)', 'max(a, b)'), ('max(a, b)', 'min(a, b)'), ('sorted(row)', 'sorted(row, reverse=True)'),
    ('x < y', 'x <= y'), ('b[:r+1]', 'b[:r]'), (' * sign(p1)', ' + sign(p1)'),
    ('z[:h] + z[h+1:]', 'z[1:]'), ('x + max(b)', 'x + min(b)'), ('(-1) ** h', '1'),
    ('row.count(x) <=', 'row.count(x) >='), ('= a  #', '= b  #'), ('row + (v,)', 'row + (0,)'),
    ('meet(x, y)', 'join(x, y)'),
)


def mutate():
    src = Path(__file__).read_bytes()
    lines = src.decode('ascii').splitlines(keepends=True)
    opts = ['-B'] * int(sys.dont_write_bytecode) + ['-S'] * int(sys.flags.no_site)
    opts += ['-O'] * sys.flags.optimize
    mode = (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)
    token = ':'.join(map(str, mode))
    with tempfile.TemporaryDirectory() as temp:
        for i, (old, new) in enumerate(MUTS, 1):
            label = '# M%02d' % i
            where = [k for k, s in enumerate(lines) if s.rstrip().endswith(label)]
            ck(len(where) == 1, 'one line')
            k = where[0]
            ck(lines[k].count(old) == 1, 'one replacement ' + str(i))
            changed = lines.copy()
            changed[k] = lines[k].replace(old, new)
            path = Path(temp, 'm%02d.py' % i)
            path.write_bytes(''.join(changed).encode('ascii'))
            run = subprocess.run([sys.executable] + opts + [str(path), '--child', token], capture_output=True)
            if run.returncode != 31 or run.stderr or not run.stdout.startswith(b'REJECT math: '):
                print('survivor or nonnumeric failure', i, run.returncode, run.stdout[:150], run.stderr[:150])
                raise Mismatch('physical mutant')
    print('physical one-line mathematical mutants rejected:', len(MUTS))


if __name__ == '__main__':
    try:
        if len(sys.argv) > 1 and sys.argv[1] == '--child':
            mode = (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)
            if ':'.join(map(str, mode)) != sys.argv[2]:
                sys.exit(29)
            small()
        elif sys.argv[1:] == ['--mutate']:
            small()
            mutate()
        elif not sys.argv[1:]:
            main_checks()
        else:
            sys.exit(2)
    except Mismatch as e:
        print('REJECT math:', e)
        sys.exit(31)
