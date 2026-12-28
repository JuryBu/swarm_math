"""Independent finite falsification tests; no algebra package or author code."""
import itertools as it
import subprocess
import sys
import tempfile
from collections import Counter
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def need(ok, label):
    if not ok:
        raise Mismatch(label)


def parity(t):
    inv = sum(a > b for a, b in it.combinations(t, 2))
    return -1 if inv % 2 else 1


def delta(poly, shift, other, factor, mod):
    for a, b in other.items():
        pos = a + shift
        val = poly.get(pos, 0) + factor * b
        if mod:
            val %= mod
        if val:
            poly[pos] = val
        else:
            poly.pop(pos, None)


def multiply(f, g, mod):
    p = {}
    for e, c in f.items():
        delta(p, e, g, c, mod)
    return p


def ordered(a):
    return all(x < y for x, y in zip(a, a[1:]))


def fits(a, slot):
    return all(slot[0] <= x <= slot[1] for x in a)


class Ring:
    # Fixed-length big-endian exponent vectors packed as base 256 integers.
    # All tested monomials have degree at most 18, so guard digits never carry.
    def __init__(self, m, n):
        self.m, self.n, self.d = m, n, m * n
        self.guard = int.from_bytes(bytes([128] * self.d), 'big')
        self.weights = tuple((i + 1) * (j + 1) for i in range(m) for j in range(n))

    def x(self, row, col):
        return 1 << (8 * (self.d - row * self.n - col))

    def diag(self, cols):
        return sum(self.x(i, a) for i, a in enumerate(cols))

    @lru_cache(None)
    def det(self, cols):
        ans = {}
        for p in it.permutations(range(self.m)):
            d = self.diag(tuple(cols[t] for t in p))
            delta(ans, d, {0: 1}, parity(p), 0)
        return ans

    def digits(self, x):
        return x.to_bytes(self.d, 'big')

    def lcm(self, x, y):
        l = bytes(max(i, j) for i, j in zip(self.digits(x), self.digits(y)))
        return int.from_bytes(l, 'big')

    def divides(self, a, b):
        return ((self.guard + b - a) & self.guard) == self.guard

    def keyer(self, order):
        @lru_cache(None)
        def key(v):
            e = self.digits(v)
            if order == 'lex':
                return v
            if order == 'grevlex':
                # Priority row-major, but descending column index in each row.
                seq = tuple(-e[i * self.n + j] for i in reversed(range(self.m)) for j in range(self.n))
                return sum(e), seq
            return sum(a * b for a, b in zip(e, self.weights)), v
        return key


ORD = ('lex', 'grevlex', 'weight')


def basics():
    r = Ring(2, 4)
    a, b = r.x(0, 1), r.x(1, 3)
    c, d = r.x(0, 3), r.x(1, 1)
    need(len({a, b, c, d}) == 4 and a == 1 << 56 and b == 256, 'numbering')
    need(r.det((1, 3)) == {a + b: 1, c + d: -1}, 'minor')
    need(not r.det((3, 3)) and parity((1, 2, 0)) == 1, 'alternating')
    need(r.lcm(a + a + b, a + d) == a + a + b + d, 'lcm')
    need(r.divides(a + b, a + a + b) and not r.divides(a + b, a + a + d), 'divide')
    p = {a: 1, c: -1}
    need(multiply(p, p, 0) == {2*a: 1, a+c: -2, 2*c: 1}, 'Z square')
    need(multiply(p, p, 2) == {2*a: 1, 2*c: 1}, 'F2 square')
    need(not ordered((2, 2)) and fits((1, 2), (1, 2)) and not fits((1, 3), (1, 2)), 'admissible')
    need(r.weights == (1, 2, 3, 4, 2, 4, 6, 8), 'weights')
    for order in ORD:
        key = r.keyer(order)
        need(key(a+b) > key(c+d), 'diagonal order')
    need(r.keyer('lex')(a) > r.keyer('lex')(b), 'lex')
    need(r.keyer('grevlex')(a) < r.keyer('grevlex')(c), 'grev')
    need(r.keyer('weight')(a) < r.keyer('weight')(b), 'weight')


def s_reduce(r, f, g, basis, key, mod):
    u, v = max(f, key=key), max(g, key=key)
    ell = r.lcm(u, v)
    p = {}
    delta(p, ell - u, f, 1, mod)
    delta(p, ell - v, g, -1, mod)
    cnt = 0
    while p:
        h = max(p, key=key)
        for w, q in basis:
            if r.divides(w, h):
                delta(p, h - w, q, -p[h], mod)
                break
        else:
            return False, cnt
        need(not p or key(max(p, key=key)) < key(h), 'division descent')
        cnt += 1
    return True, cnt


def gb(m, slots, order, mod):
    r = Ring(m, max(b for a, b in slots))
    key = r.keyer(order)
    polys = {}
    for cols in it.product(*(it.combinations(range(a, b + 1), m) for a, b in slots)):
        f = {0: 1}
        for t in cols:
            f = multiply(f, r.det(t), mod)
        h = max(f, key=key)
        need(h == sum(r.diag(t) for t in cols) and f[h] == 1, 'product head')
        polys[tuple(sorted(f.items()))] = (h, f)
    basis = list(polys.values())
    pairs = steps = 0
    for (_, f), (_, g) in it.combinations(basis, 2):
        ok, count = s_reduce(r, f, g, basis, key, mod)
        need(ok, 'nonzero pair')
        pairs += 1
        steps += count
    return len(basis), pairs, steps


def shuffle(r, a, b, h, slots, mod):
    # h zero-based. An inversion guarantees the two exchanged blocks are disjoint.
    t = a[h:] + b[:h+1]
    k = r.m - h
    ans = {}
    for chosen in it.combinations(range(len(t)), k):
        rem = tuple(i for i in range(len(t)) if i not in chosen)
        p = a[:h] + tuple(t[i] for i in chosen)
        q = tuple(t[i] for i in rem) + b[h+1:]
        need(fits(p, slots[0]) and fits(q, slots[1]), 'shuffle bounds')
        if chosen != tuple(range(k)):
            need(sum(p) < sum(a), 'shuffle descent')
        prod = multiply(r.det(p), r.det(q), mod)
        delta(ans, 0, prod, parity(chosen + rem), mod)
    need(not ans, 'shuffle identity')


def local(m, n, mod):
    r = Ring(m, n)
    cols = list(it.combinations(range(1, n+1), m))
    sh = lap = side = 0
    keys = [r.keyer(o) for o in ORD]
    for a, b in it.product(cols, repeat=2):
        # Smallest simultaneous envelope containing the two labeled minors.
        slots = ((min(a[0], b[0]), a[-1]), (b[0], max(a[-1], b[-1])))
        for h in range(m):
            if a[h] > b[h]:
                shuffle(r, a, b, h, slots, mod)
                sh += 1
    for z in it.combinations(range(1, n+1), m+1):
        for i in range(m):
            terms, ans = [], {}
            for h in range(m+1):
                a = z[:h] + z[h+1:]
                poly = {}
                delta(poly, r.x(i, z[h]), r.det(a), 1, mod)
                terms.append(poly)
                delta(ans, 0, poly, (-1) ** h, mod)
            need(not ans, 'laplace')
            for key in keys:
                heads = [max(f, key=key) for f in terms]
                need(heads[i] == heads[i+1] == max(heads, key=key), 'laplace top')
                for h, top in enumerate(heads):
                    if h in (i, i+1):
                        continue
                    j = i+1 if h < i else i
                    v = r.x(i, z[j])
                    a = z[:j] + z[j+1:]
                    need(r.divides(v, top) and top-v in r.det(a), 'permutation')
                    need(top-v != r.diag(a) and key(top) < key(heads[i]), 'strict head')
                    side += 1
            lap += 1
    return sh, lap, side


def meet(u, v):
    return tuple(tuple(min(a, b) for a, b in zip(x, y)) for x, y in zip(u, v))


def legal(u, slots, cap):
    for i, row in enumerate(u):
        if list(row) != sorted(row) or (Counter(row) - cap[i]):
            return False
    return all(ordered(col) and fits(col, sl) for col, sl in zip(zip(*u), slots))


def pathway(u, w, slots, cap):
    cur = list(map(list, u))
    moves = 0
    need(legal(cur, slots, cap), 'start')
    for i, row in enumerate(cur):
        for j, b in enumerate(row):
            a = w[i][j]
            if a == b:
                continue
            free = cap[i][a] - row.count(a)
            need(b > a and free > 0, 'physical spare')
            row[j] = a
            need(legal(cur, slots, cap), 'intermediate placement')
            moves += 1
    need(tuple(map(tuple, cur)) == w, 'arrival')
    return moves


def fibers(stress):
    total = moves = saturated = 0
    slots = ((1, 4), (1, 4), (2, 5))
    cap = [Counter({1: 2, 2: 2, 3: 1}), Counter({2: 1, 3: 2, 4: 2, 5: 1})]
    # All row-sorted placements of this actual head.
    choices = [list(it.combinations(range(a, b+1), 2)) for a, b in slots]
    rows = [tuple(zip(*cc)) for cc in it.product(*choices)]
    rows = [u for u in rows if legal(u, slots, cap)]
    for u, v in it.combinations(rows, 2):
        w = meet(u, v)
        need(legal(w, slots, cap), 'meet capacity')
        for x, y, out in zip(u, v, w):
            for z in range(1, 6):
                counts = [sum(t <= z for t in row) for row in (x, y, out)]
                need(counts[2] == max(counts[:2]), 'prefix')
        moves += pathway(u, w, slots, cap) + pathway(v, w, slots, cap)
        total += 1
    if stress:
        slots = ((1, 8),) * 9
        u = ((2,)*5+(3,)*4, (4,)*6+(5,)*3, (7,)*6+(8,)*3)
        v = ((1,)*6+(3,)*3, (3,)*3+(5,)*6, (6,)*5+(8,)*4)
        cap = [Counter(a) | Counter(b) for a, b in zip(u, v)]
        w = meet(u, v)
        for x in (u, v):
            saturated += pathway(x, w, slots, cap)
        need(saturated > 0 and max(max(c.values()) for c in cap) == 6, 'multiplicity six')
    return len(rows), total, moves, saturated


def nested():
    a, b = (1, 6), (2, 5)
    low = tuple(map(min, zip(a, b)))
    high = tuple(map(max, zip(a, b)))
    need(low == (1, 5) and high == (2, 6), 'nested comparator')
    need(fits(low, (1, 6)) and not fits(high, (2, 5)), 'nested obstruction')


def smoke():
    basics()
    nested()
    need(local(2, 4, 0) == (22, 8, 24), 'local fixture')
    r = Ring(2, 4)
    f, g = r.det((1, 2)), r.det((1, 3))
    k = r.keyer('lex')
    base = [(max(t, key=k), t) for t in (f, g, r.det((2, 3)))]
    need(s_reduce(r, f, g, base, k, 0) == (True, 1), 'division fixture')
    need(s_reduce(r, f, g, base[:2], k, 0) == (False, 0), 'nonbasis')
    u, v = ((1, 2), (3, 3)), ((2, 2), (3, 4))
    cap = (Counter({1: 1, 2: 2}), Counter({3: 2, 4: 1}))
    need(meet(u, v) == u and pathway(v, u, ((1, 4),)*2, cap) == 2, 'meet path')
    need(not legal(((1, 1), (3, 3)), ((1, 4),)*2, cap), 'capacity')
    bad = ((5, 5), (6, 6))
    need(not legal(bad, ((1, 4),)*2, (Counter(bad[0]), Counter(bad[1]))), 'bad slot')
    need(not legal(((2, 1), (3, 3)), ((1, 4),)*2, cap), 'unsorted')
    need(not legal(((2, 2), (2, 4)), ((1, 4),)*2, (cap[0], Counter({2: 1, 4: 1}))), 'flat column')
    need(local(2, 4, 2) == (22, 8, 24), 'local mod two')
    need(gb(2, ((1, 3), (2, 4)), 'lex', 0)[0:2] == (9, 36), 'basis fixture')


def extra_sort():
    slots = ((1, 4), (1, 4), (2, 5))
    tested = swaps = duplicates = 0
    for choice in it.product(*(it.combinations(range(a, b+1), 2) for a, b in slots)):
        rows = [list(row) for row in zip(*choice)]
        initial = [sorted(row) for row in rows]
        while True:
            inv = sum(a > b for row in rows for a, b in it.combinations(row, 2))
            if not inv:
                break
            for j in range(len(slots)-1):
                if any(row[j] > row[j+1] for row in rows):
                    break
            for row in rows:
                row[j:j+2] = sorted(row[j:j+2])
            need(all(ordered(t) and fits(t, e) for t, e in zip(zip(*rows), slots)), 'pair after sort')
            new = sum(a > b for row in rows for a, b in it.combinations(row, 2))
            need(new < inv, 'pair sort descent')
            swaps += 1
        need(rows == initial, 'unique sorted head')
        duplicates += int(any(len(set(row)) < len(row) for row in rows))
        tested += 1
    return tested, swaps, duplicates


def repeated_shuffle():
    r = Ring(3, 5)
    total = 0
    for word in it.product((1, 2, 3, 4), repeat=4):
        if len(set(word)) == len(word):
            continue
        for p in (0, 2):
            s = {}
            for ix in it.combinations(range(4), 2):
                iy = tuple(z for z in range(4) if z not in ix)
                f = r.det((5,) + tuple(word[i] for i in ix))
                g = r.det(tuple(word[j] for j in iy) + (5,))
                delta(s, 0, multiply(f, g, p), parity(ix + iy), p)
            need(not s, 'alternation with equal inputs')
            total += 1
    return total


def full():
    smoke()
    print('pair sorting placements/swaps/with repeated cells', extra_sort())
    print('equal-input alternating shuffles in two rings', repeated_shuffle())
    for m, n in ((2, 6), (3, 6), (4, 6)):
        for mod in (0, 2):
            print('local', m, n, mod, local(m, n, mod))
    print('fibers sorted/paired/exchanges/high-multiplicity', fibers(True))
    cases = ((2, ((1, 4), (2, 5))), (2, ((1, 4), (1, 4))), (2, ((1, 3), (1, 3), (2, 4))),
             (3, ((1, 4), (2, 5))), (3, ((1, 4), (1, 4))), (3, ((1, 4), (1, 4), (2, 5))))
    for case, (m, slots) in enumerate(cases, 1):
        for order in ORD:
            for mod in (0, 2):
                print('GB', case, order, mod, gb(m, slots, order, mod))
    for order in ORD:
        for mod in (0, 2):
            print('nested GB example', order, mod, gb(2, ((1, 6), (2, 5)), order, mod))
    print('nested [1,6] [2,5]: sorted right (2,6) escapes [2,5]; no general equality claim')
    print('PASS')


# Physical mutants; replace one unique token sequence on one line before this catalog.
EDITS = (
    ('a > b for a, b in it.combinations', 'a < b for a, b in it.combinations'),
    ('return -1 if inv % 2 else 1', 'return 1 if inv % 2 else -1'),
    ('pos = a + shift', 'pos = a'),
    ('poly.get(pos, 0) + factor * b', 'poly.get(pos, 0) - factor * b'),
    ('val %= mod', 'val %= mod + 1'),
    ('delta(p, e, g, c, mod)', 'delta(p, 0, g, c, mod)'),
    ('all(x < y for x, y in zip', 'all(x <= y for x, y in zip'),
    ('slot[0] <= x <= slot[1]', 'slot[0] < x <= slot[1]'),
    ('slot[0] <= x <= slot[1]', 'slot[0] <= x < slot[1]'),
    ('(i + 1) * (j + 1) for i', '(i + 1) + (j + 1) for i'),
    ('self.d - row * self.n - col', 'self.d - row * self.n - col + 1'),
    ('cols[t] for t in p', 'cols[t] for t in reversed(p)'),
    ('parity(p), 0)', '1, 0)'),
    ('l = bytes(max(i, j)', 'l = bytes(min(i, j)'),
    ('self.guard + b - a', 'self.guard + a - b'),
    ('                return v\n', '                return -v\n'),
    ('tuple(-e[i * self.n + j]', 'tuple(e[i * self.n + j]'),
    ('return sum(a * b for a, b in zip(e, self.weights)), v',
     'return -sum(a * b for a, b in zip(e, self.weights)), v'),
    ('delta(p, ell - u, f, 1, mod)', 'delta(p, ell - u, f, -1, mod)'),
    ('delta(p, ell - v, g, -1, mod)', 'delta(p, ell - v, g, 1, mod)'),
    ('delta(p, h - w, q, -p[h], mod)', 'delta(p, h - w, q, p[h], mod)'),
    ('return False, cnt', 'return True, cnt'),
    ('cnt += 1', 'cnt += 2'),
    ('for h in range(m):\n            if a', 'for h in range(m-1):\n            if a'),
    ('if a[h] > b[h]:', 'if a[h] < b[h]:'),
    ('parity(chosen + rem), mod)', '1, mod)'),
    ('(-1) ** h, mod)', '1, mod)'),
    ('j = i+1 if h < i else i', 'j = i if h < i else i+1'),
    ('tuple(min(a, b) for a, b', 'tuple(max(a, b) for a, b'),
    ('or (Counter(row) - cap[i])', 'or False'),
    ('if list(row) != sorted(row) or', 'if False or'),
    ('row[j] = a', 'row[j] = b'),
    ('high = tuple(map(max, zip(a, b)))', 'high = tuple(map(min, zip(a, b)))'),
)


def mutate():
    source = Path(__file__).read_bytes()
    prefix, marker, tail = source.partition(b'# Physical mutants;')
    need(marker and len(EDITS) >= 25, 'catalog')
    with tempfile.TemporaryDirectory() as td:
        target = Path(td, 'candidate.py')
        for n, (a, b) in enumerate(EDITS):
            x, y = a.encode(), b.encode()
            need(prefix.count(x) == 1, 'locator %s' % n)
            buff = prefix.replace(x, y) + marker + tail
            before, after = source.splitlines(), buff.splitlines()
            need(len(before) == len(after) and sum(x != y for x, y in zip(before, after)) == 1, 'one line')
            target.write_bytes(buff)
            evidence = []
            for flags in (['-B', '-S'], ['-B', '-S', '-O']):
                norm = '1' if '-O' in flags else '0'
                proc = subprocess.run([sys.executable] + flags + [str(target), '--witness', norm],
                                      capture_output=True, timeout=60)
                need(proc.returncode == 3 and proc.stdout.startswith(b'REJECT ') and not proc.stderr,
                     'mutant %d not mathematically rejected: %s %s' % (n+1, proc.stdout[:150], proc.stderr[:150]))
                evidence.append(proc.stdout)
            need(evidence[0] == evidence[1], 'mode divergence')
            print('mutation %02d' % (n+1), evidence[0].decode().strip())
    print('Killed %s physical mutants in each of two modes.' % len(EDITS))


if __name__ == '__main__':
    try:
        if sys.argv[1:2] == ['--witness']:
            flags = sys.flags
            need(flags.dont_write_bytecode and flags.no_site and flags.optimize == int(sys.argv[2]), 'child flags')
            smoke()
        elif sys.argv[1:] == ['--mutate']:
            smoke()
            mutate()
        else:
            full()
    except Mismatch as error:
        print('REJECT', error)
        sys.exit(3)
