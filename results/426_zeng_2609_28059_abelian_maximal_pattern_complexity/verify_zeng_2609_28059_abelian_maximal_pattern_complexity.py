from __future__ import annotations

import ast
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def tri(n):
    return n * (n - 1) // 2


def f(k):
    return next(m for m in range(1, k + 2) if tri(m) >= k)


def rho(r, t):
    return next(h for h in range(t + 1) if math.comb(h + r, r) > t)


def w(r, m):
    return sum(rho(r, t) for t in range(1, m))


def group(g, c, m):
    if m <= c:
        return 1
    return c - 1 + sum(w(g + 1 - c, (m + i) // c) for i in range(c))


def available(g, c, m, k):
    return f(k) + g - 1 >= m or k >= group(g, c, m)


def comps(total, g):
    if g == 1:
        yield (total,)
        return
    for x in range(total + 1):
        for tail in comps(total - x, g - 1):
            yield (x,) + tail


def targets(g, k):
    budget = k - 1
    chosen = []
    for t in range(2, k + 1):
        for v in comps(t, g):
            if budget < t - 1:
                return chosen
            chosen.append(v)
            budget -= t - 1
    return chosen


def colorcap(g, k):
    kleft = k - 1
    total = g + 1
    for t in range(2, k + 1):
        take = min(math.comb(t + g - 1, g - 1), kleft // (t - 1))
        kleft -= (t - 1) * take
        total += take
    return total


def letter(n, g):
    j = 0
    while n > 1 and n % 3 == 0:
        n //= 3
        j += 1
    return 1 + j % g if n == 1 else 0


def bare(s, n, g):
    return tuple(sum(letter(n + a, g) == c for a in s) for c in range(1, g + 1))


def counts(s, g):
    # All translates with multiple hits use differences at most the diameter.
    limit = max(s) - min(s)
    ds = []
    d = 1
    while not ds or d - ds[-1] <= limit:
        ds.append(d)
        d *= 3
    starts = {d - a for d in ds for a in s if d >= a}
    got = {bare(s, n, g) for n in starts}
    got.add((0,) * g)
    got.update(tuple(int(i == j) for i in range(g)) for j in range(g))
    return got


def realize(g, k, chosen):
    pivots = []
    s = {0}
    rest = []
    j = g + 1
    for v in chosen:
        colors = [c for c in range(1, g + 1) for _ in range(v[c - 1])]
        while letter(3 ** j, g) != colors[0]:
            j += 1
        pivots.append(3 ** j)
        j += 1
        rest.append(colors[1:])
    for i, colors in enumerate(rest):
        for c in colors:
            while True:
                d = 3 ** j
                j += 1
                a = d - pivots[i]
                if a > 0 and a not in s and letter(d, g) == c:
                    if all(letter(p + a, g) == 0 for p in pivots if p != pivots[i]):
                        break
            s.add(a)
    a = 1
    while len(s) < k:
        if a not in s and all(letter(p + a, g) == 0 for p in pivots):
            s.add(a)
        a += 1
    check(len(s) == k, 'pattern size')
    check(all(bare(s, p, g) == v for p, v in zip(pivots, chosen)), 'pivot')
    return s


@lru_cache(None)
def packseq(x, caps):
    if not x:
        return ()
    for j, c in enumerate(caps):
        if c >= x:
            nxt = list(caps)
            nxt[j] -= x
            trail = packseq(x - 1, tuple(nxt))
            if trail is not None:
                return (j,) + trail
    return None


def packs(t, d):
    if t == 0:
        return 1, [() for _ in range(d)]
    j = 0
    caps = (t - 1,) * d
    while packseq(j + 1, caps) is not None:
        j += 1
    lists = [[] for _ in range(d)]
    for x, slot in zip(range(j, 0, -1), packseq(j, caps)):
        lists[slot].append((x + 1,))
    return 2 + j, lists


def phases(profile):
    groups = {}
    for r in range(len(profile)):
        key = profile[r:] + profile[:r]
        groups.setdefault(key, []).append(r)
    return groups


def phasecost(profile):
    return sum(packs(key[0], len(ix))[0] for key, ix in phases(profile).items())


def il_word(n, g):
    q, r = divmod(n, g)
    return r + 1 if r else letter(q, 1)


def il_counts(s, g):
    out = set()
    for h in range(g):
        rem = [(a + h) % g for a in s]
        qs = [(a + h) // g for a in s if (a + h) % g == 0]
        col = tuple(rem.count(r) for r in range(1, g))
        cs = counts(qs, 1) if qs else {(0,)}
        out.update((len(qs) - b, b) + col for (b,) in cs)
    return out


def il_profile(profile):
    q = [set() for _ in profile]
    g = len(profile)
    for key, ix in phases(profile).items():
        t = key[0]
        if t:
            for r, vs in zip(ix, packs(t, len(ix))[1]):
                q[r] = realize(1, t, vs)
    return {g * a + r for r in range(g) for a in q[r]}


def forest(sums):
    nodes = {}
    def root(x):
        nodes.setdefault(x, x)
        while nodes[x] != x:
            x = nodes[x]
        return x
    for d in sorted(sums):
        for r in range(d + 1):
            x, y = root((0, r)), root((1, d - r))
            if x == y:
                return False
            nodes[x] = y
    return True


def table(g, k):
    return max(phasecost(p) for p in comps(k, g))


def main():
    check(packs(2, 1)[0] == 3 and packs(4, 2)[0] == 5, 'pack capacities')
    check([letter(n, 2) for n in (0, 1, 3, 9, 27)] == [0, 1, 2, 1, 2], 'colors')
    check([tri(n) for n in range(6)] == [0, 0, 1, 3, 6, 10], 'tri')
    check([f(n) for n in range(1, 9)] == [2, 3, 3, 4, 4, 4, 5, 5], 'binary')
    check([w(2, m) for m in range(1, 9)] == [0, 1, 2, 4, 6, 8, 11, 14], 'cost')
    check([group(2, 2, m) for m in range(2, 8)] == [1, 2, 3, 5, 7, 10], 'balanced')
    check(forest({1, 3, 9, 27, 81, 243}) and not forest({1, 2, 4, 8}), 'forest')
    check(len(phases((1, 2, 1, 2))) == 2, 'phase orbits')
    gaps = []
    final_gaps = []
    for g in range(2, 13):
        for m in range(2, 4 * g + 7):
            k = (tri(m) + g - 1) // g
            if m > g:
                check(1 + w(g, m - g) <= k, 'constant background')
            if m >= 4 * g:
                check(w(g, m) <= k, 'tail')
            if g <= 10:
                for c in range(1, g + 1):
                    r = g + 1 - c
                    inc = max(0, m - g - 1)
                    seed = 1 + sum((j + r - 1) // r for j in range(1, inc + 1))
                    major = 2 * (m - c) - 1 if c >= 2 and c < m <= 2 * g else 10 ** 6
                    if min(major, seed, group(g, c, m)) > k:
                        final_gaps.append((g, c, m, k))
            if g <= 3:
                gaps.extend((g, c, m, j) for j in range(max(1, k), max(k, w(g, m)) + 1)
                            for c in range(1, g + 1) if not available(g, c, m, j))
    check(gaps == [(3, 1, 8, 10), (3, 1, 9, 12)], 'uncovered')
    check(final_gaps == [(10, 9, 18, 16)], 'seeded threshold')
    print('seeded + majority + grouped: ell=3..10 all; ell=11 first gap (c,m,k)=(9,18,16)')
    print('ternary-m=3..8 thresholds=2,3,5,8,11,14')
    check([(tri(m) + 1) // 2 for m in range(3, 9)] == [2, 3, 5, 8, 11, 14], 'thresholds')
    for g in range(1, 5):
        vals = []
        for k in range(1, 17):
            v = targets(g, k)
            s = realize(g, k, v)
            val = colorcap(g, k)
            check(len(counts(s, g)) == val == g + 1 + len(v), 'colored equality')
            vals.append(val)
        if g in (2, 3):
            print('forest g=%d k=1..16:' % g, *vals)
    check(counts((0, 2, 24), 2) == {(0, 0), (0, 1), (1, 0), (0, 2), (1, 1)}, 'non-AP')
    check(counts((0, 1, 2), 2) == {(0, 0), (0, 1), (1, 0), (1, 1)}, 'AP')
    check(len(counts((0, 2160, 19602, 58320), 2)) == 6, 'degree-two coverage')
    for period in range(2, 8):
        for mask in range(1, 2 ** (period - 1)):
            constants = {i for i in range(1, period) if mask % (2 ** i) >= 2 ** (i - 1)}
            h = min(constants)
            def local(n):
                z, a = divmod(n, period)
                if a in constants:
                    return a + 1
                return letter(z, 1) if not a else 0
            pats = {tuple(sorted((local(n), local(n + 2 * period), local(n + h))))
                    for n in range(150 * period)}
            check(len(pats) >= len(constants) + 4, 'singleton phase dichotomy')
    exhaustive = 0
    for g in (1, 2, 3):
        for k in range(1, 6):
            for s in itertools.combinations(range(10), k):
                exact = counts(s, g)
                direct = {bare(s, n, g) for n in range(100)}
                check(exact == direct and len(exact) <= colorcap(g, k), 'finite window')
                if g > 1:
                    il = il_counts(s, g)
                    direct = {tuple(sum(il_word(n + a, g) == i for a in s) for i in range(g + 1))
                              for n in range(250)}
                    check(direct == il, 'lift')
                exhaustive += 1
    print('finite arbitrary patterns (g,S):', exhaustive)
    check([table(2, n) for n in (2, 3, 4)] == [4, 5, 5], 'ternary values')
    for g in range(2, 26):
        check(colorcap(g, 2) == g + 2 and colorcap(g, 3) == g + 3, 'small extrema upper')
    more = []
    summary = []
    for g in range(2, 26):
        dlist = []
        for m in range(g + 2, 2 * g):
            k = (tri(m) + g - 1) // g
            for c in range(2, g + 1):
                r = g + 1 - c
                inc = m - g - 1
                seed = 1 + sum((a + r - 1) // r for a in range(1, inc + 1))
                v = m - c
                j = max(1, v - (k - 1) // 2, v - (c - 1) * r)
                if min(seed, m - 1) > k:
                    dlist.append(k - tri(j + 1) - v + j)
                if min(seed, m - 1) > k and tri(j + 1) + v - j > k:
                    more.append((g, c, m, k))
        summary.append((len(dlist), min(dlist) if dlist else None))
    nleft = [0, 0, 0, 0, 0, 1, 2, 2, 4, 6, 8, 10, 13, 16, 20, 23, 26, 31, 34, 39, 45, 51, 55, 62]
    least = [None] * 5 + [5, 5, 6, 6, 6, 6, 6, 6, 6, 5, 5, 5, 3, 3, 3, 0, 0, 0, -4]
    check(summary == list(zip(nleft, least)), 'all finite table entries')
    check(more == [(25, 19, 48, 46)], 'integer certificate')
    print('multiple core splits: ell=3..25 all; ell=26 first gap (c,m,k)=(19,48,46)')
    profiles = 0
    for g in (2, 3):
        row = []
        for k in range(1, 17):
            vals = []
            for p in comps(k, g):
                s = il_profile(p)
                actual = len(il_counts(s, g))
                check(actual == phasecost(p), 'phase packing')
                vals.append(actual)
                profiles += 1
            row.append(max(vals))
        print('interleaved g=%d k=1..16:' % g, *row)
    print('attaining profiles:', profiles)


MUTATIONS = [
    ('n * (n - 1) // 2', 'n * (n + 1) // 2'),
    ('if tri(m) >= k', 'if tri(m) > k'),
    ('math.comb(h + r, r) > t', 'math.comb(h + r, r) >= t'),
    ('sum(rho(r, t) for t in range(1, m))', 'sum(rho(r, t) for t in range(1, m + 1))'),
    ('return c - 1 + sum', 'return c + sum'),
    ('f(k) + g - 1 >= m', 'f(k) + g - 2 >= m'),
    ('2 * (m - c) - 1 if c', '2 * (m - c) + 1 if c'),
    ('inc = max(0, m - g - 1)', 'inc = max(0, m - g)'),
    ('tri(j + 1) + v - j > k', 'tri(j + 1) + v - j >= k'),
    ('v - (k - 1) // 2', 'v - k // 2'),
    ('budget = k - 1', 'budget = k - 2'),
    ('kleft = k - 1', 'kleft = k'),
    ('total = g + 1', 'total = g'),
    ('1 + j % g if n == 1', '1 if n == 1'),
    ('range(1, g + 1))\n\n\ndef counts', 'range(1, g))\n\n\ndef counts'),
    ('got.add((0,) * g)', 'got.add((2,) * g)'),
    ('return 2 + j, lists', 'return 1 + j, lists'),
    ('return 1, [() for _ in range(d)]', 'return 2, [() for _ in range(d)]'),
    ('if c >= x:', 'if c > x:'),
    ('key = profile[r:] + profile[:r]', 'key = profile'),
    ('return r + 1 if r else', 'return r if r else'),
    ('if x == y:\n                return False', 'if x == y:\n                return True'),
]


def mutate():
    path = pathlib.Path(__file__)
    source = path.read_text(encoding='ascii').split('\nMUTATIONS = [', 1)[0]
    with tempfile.TemporaryDirectory() as td:
        dest = pathlib.Path(td).joinpath('mutant.py')
        for i, (before, after) in enumerate(MUTATIONS, 1):
            check(source.count(before) == 1, 'mutation target %d' % i)
            code = source.replace(before, after, 1) + '\nmain()\n'
            dest.write_bytes(code.encode('ascii'))
            argv = [sys.executable, '-B', '-S'] + (['-O'] if sys.flags.optimize else [])
            res = subprocess.run(argv + [str(dest)], capture_output=True, timeout=45)
            rejected = b'ValueError:' in res.stderr or b'StopIteration' in res.stderr
            check(res.returncode != 0 and rejected, 'mutation not rejected %d' % i)
    print('physical mutants=%d killed=%d survivors=0' % (len(MUTATIONS), len(MUTATIONS)))


def gates():
    b = pathlib.Path(__file__).read_bytes()
    s = b.decode('ascii')
    check(b.startswith(b'from __future__ import annotations\n') and b'\r' not in b, 'encoding')
    check(max(map(len, s.splitlines())) <= 115, 'line length')
    node = ast.parse(s, feature_version=(3, 9))
    check(not any(isinstance(x, (ast.Assert, ast.Div)) for x in ast.walk(node)), 'syntax')


if __name__ == '__main__':
    gates()
    if sys.argv[1:] == ['--mutate']:
        mutate()
    else:
        check(not sys.argv[1:], 'unknown argument')
        main()
