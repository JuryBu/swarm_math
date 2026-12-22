"""Finite certificates for the Erdos 889 single-saturated-column report. Python >=3.9, stdlib only."""
import hashlib
import inspect
import json
import sys
from collections import Counter
from math import gcd, isqrt, prod

PRIMES = (2, 3, 5, 7, 11, 13)


def require(ok, why):
    if not ok:
        raise ValueError(str(why))


def smooth_values(ps, cap):
    values = {1}
    for p in ps:
        more = []
        for a in values:
            b = a * p
            while b <= cap:
                more.append(b)
                b *= p
        values.update(more)
    return values


def triangles(ps, cap):
    values = smooth_values(ps, cap)
    parts = {}
    for a in values:
        support = tuple(p for p in ps if a % p == 0)
        parts.setdefault(support, []).append(a)
    out = []
    for c in values:
        for support, aa in parts.items():
            if any(c % p == 0 for p in support):
                continue
            for a in aa:
                if 2 * a <= c and c - a in values:
                    out.append((a, c - a, c))
    return sorted(out)


def lowers(tris, gap):
    out = set()
    for a, b, c in tris:
        for h, t in ((a, b), (b, a)):
            if gap % h == 0:
                out.add(t * (gap // h))
    return sorted(out)


def monoid(ps):
    mod = prod(ps)
    seen = {1}
    stack = [1]
    while stack:
        a = stack.pop()
        for p in ps:
            b = a * p % mod
            if b not in seen:
                seen.add(b)
                stack.append(b)
    return seen


def classify(n, ps, r, reachable):
    counts = Counter((-n) % p for p in ps)
    sat = tuple(sorted(k for k, c in counts.items() if c == r - 1))
    if max(counts.values()) >= r:
        return 'D', sat
    if any((n + k) % prod(ps) not in reachable for k in sat):
        return 'M', sat
    if len(sat) >= 2:
        return 'P', sat
    return ('S' if sat else 'N'), sat


def window(rows, gaps, w):
    mod = len(rows)
    fail, good = [], []
    for n in range(mod):
        seen = set()
        for i in range(w):
            kind, sat = rows[(n + i) % mod]
            if kind in ('D', 'M'):
                break
            picked = False
            for k in sat:
                t = i + k
                other = sorted(u for u in seen if abs(t - u) in gaps)
                if other:
                    good.append((n, min(t, other[0]), max(t, other[0])))
                    picked = True
                    break
                seen.add(t)
            if picked:
                break
        else:
            fail.append(n)
    return fail, good


def candidates(cert, tris, mod):
    lut = {d: lowers(tris, d) for d in set(j - i for n, i, j in cert)}
    return {x - i for n, i, j in cert for x in lut[j - i] if x > i and (x - i) % mod == n}


def root(b, r):
    lo, hi = 0, 1
    while hi ** r <= b:
        hi *= 2
    while hi - lo > 1:
        m = (lo + hi) // 2
        if m ** r <= b:
            lo = m
        else:
            hi = m
    return lo


def primes(h):
    flag = bytearray([1]) * (h + 1)
    flag[:2] = bytes(2)
    for i in range(2, isqrt(h) + 1):
        if flag[i]:
            flag[i * i::i] = bytes((h - i * i) // i + 1)
    return [i for i in range(2, h + 1) if flag[i]]


def count_at(m, k, ps):
    x, count = m, 0
    for p in ps:
        if p * p > x:
            break
        if x % p == 0:
            count += p > k
            while x % p == 0:
                x //= p
    if x > 1 and x > k:
        count += 1
    return count


def hit(n, w, r):
    b = n + w - 1
    end = b + root(b, r)
    ps = primes(isqrt(end))
    return any(count_at(m, max(0, m - b), ps) >= r for m in range(n, end + 1))


def digest(xs):
    return hashlib.sha256(','.join(str(n) for n in sorted(xs)).encode('ascii')).hexdigest()


def direct_window(n, w, r):
    # Small independent oracle: enumerate actual primes independently and all k<n', no factorization shortcuts.
    ps = [p for p in range(2, 2 * (n + w)) if all(p % d for d in range(2, isqrt(p) + 1))]
    return any(sum(p > k and (s + k) % p == 0 for p in ps) >= r for s in range(n, n + w) for k in range(s))


def signature(ns):
    sv, tr, lw, mo, cl, win, can, rt, pl, ct, ht = (ns[x.__name__] for x in FUNCTIONS)
    ps = (2, 3, 5)
    reach = mo(ps)
    rows = [cl(n, ps, 3, reach) for n in range(30)]
    tri = tr(ps, 256)
    pp = pl(151)
    small = [1, 2, 3, 4, 6, 7, 9, 25, 30, 42, 49, 64, 90, 125, 143, 144, 210, 231, 625]
    return (sv(ps, 125), tri, [lw(tri, i) for i in (1, 2, 3, 4, 5, 7, 8)], reach, rows,
            [win(rows, {1, 2, 3, 4, 5, 6}, w) for w in (1, 3, 5, 8, 9)],
            can([(0, 0, 1), (1, 2, 4), (2, 0, 2), (0, 1, 3)], tri, 3),
            [rt(i, r) for i in range(1, 140) for r in (2, 3, 4)], pp,
            [ct(m, k, pp) for m in small for k in range(8)],
            [ht(n, w, r) for n in range(1, 105) for w in (1, 2, 4) for r in (2, 3)])


FUNCTIONS = (smooth_values, triangles, lowers, monoid, classify, window, candidates, root, primes, count_at, hit)
MUT = (
    ('while b <= cap:', 'while b < cap:'), ('values.update(more)', 'values.intersection_update(more)'),
    ('2 * a <= c', '2 * a < c'), ('if any(c % p == 0 for p in support):', 'if False:'),
    ('out.append((a, c - a, c))', 'out.append((c - a, a, c))'),
    ('((a, b), (b, a))', '((a, b),)'), ('if gap % h == 0:', 'if gap == h:'),
    ('t * (gap // h)', 't + (gap // h)'), ('b = a * p % mod', 'b = (a + p) % mod'),
    ('(-n) % p', 'n % p'), ('if c == r - 1', 'if c == r'), ('max(counts.values()) >= r', 'max(counts.values()) > r'),
    ('if len(sat) >= 2:', 'if len(sat) >= 1:'), ('range(w):', 'range(w - 1):'),
    ('t = i + k', 't = k'), ('if abs(t - u) in gaps', 'if t - u not in gaps'),
    ('x > i and (x - i) % mod == n', 'x > i and (x + i) % mod == n'),
    ('if m ** r <= b:', 'if m ** r < b:'),
    ('range(2, isqrt(h) + 1)', 'range(3, isqrt(h) + 1)'), ('range(2, h + 1) if flag[i]', 'range(3, h + 1) if flag[i]'),
    ('p * p > x', 'p * p >= x'), ('count += p > k', 'count += p >= k'), ('while x % p == 0:', 'if x % p == 0:'),
    ('if x > 1 and x > k:', 'if x > 1 and x >= k:'), ('b = n + w - 1', 'b = n + w'), ('max(0, m - b)', 'max(0, m - b + 1)'),
    ('range(n, end + 1)', 'range(n + 1, end + 1)'), ('ps) >= r for m', 'ps) > r for m')
)


def mutations():
    src = '\n'.join(inspect.getsource(f) for f in FUNCTIONS)
    gold = signature(globals())
    for old, new in MUT:
        require(src.count(old) == 1, ('mutation occurrence', old))
        loc = {'Counter': Counter, 'prod': prod, 'isqrt': isqrt}
        exec(compile(src.replace(old, new), '<numeric mutation>', 'exec'), loc)
        require(signature(loc) != gold, ('surviving semantic mutation', old))
    return len(MUT)


def escape(r, x):
    # Same shifted endpoint; check exact identities and congruence, not the external asymptotic input.
    factors, u = [], x
    for j in range(r):
        factors.append(u * u - u + 1)
        u = u ** 3
    require((x + 1) * prod(factors) == u + 1, 'telescoping')
    require(all(gcd(a, b) in (1, 3) for i, a in enumerate(factors) for b in factors[i + 1:]), 'pairwise shared primes')
    return factors


def audit_classes(ps, tris, r, outfull):
    mod, reach = prod(ps), monoid(ps)
    rows = [classify(n, ps, r, reach) for n in range(mod)]
    types = Counter(tag for tag, ks in rows)
    cert = [(n, ks[0], ks[1]) for n, (tag, ks) in enumerate(rows) if tag == 'P']
    gaps = smooth_values(ps, ps[-1])
    require(all(j-i in gaps for n, i, j in cert), 'point gaps must be smooth')
    cand = candidates(cert, tris, mod)
    exc = sorted(n for n in cand if not hit(n, 1, r))
    verified = [n for n, (tag, ks) in enumerate(rows) if tag in 'DMP']
    asympt = [n for n, (tag, ks) in enumerate(rows) if tag != 'N']
    if outfull:
        print(json.dumps({'mod': mod, 'r': r, 'numeric_classes': verified, 'effective_classes': asympt, 'numeric_exceptions': exc}, separators=(',', ':')))
    return rows, [types[k] for k in 'DMPSN'] + [len(cand), len(exc), max(exc, default=0), digest(exc)]


def verify_reach(ps, reach):
    mod = prod(ps)
    allowed = set()
    divs = {gcd(m, mod) for m in range(mod)}
    for g in divs:
        h = mod // g
        unit = {1 % h}
        while True:
            nxt = unit | {v * p % h for v in unit for p in ps if g % p == 0}
            if nxt == unit:
                break
            unit = nxt
        allowed.update((g * v) % mod for v in unit)
    require(allowed == reach, 'independent support/unit-group calculation')


def finite_lemmas():
    # Shifted smooth numbers: multiply available factors until first crossing L/y.
    for y in (5, 7, 11):
        ps = PRIMES[:PRIMES.index(y) + 1]
        for length in (41, 81, 165, 301):
            small = smooth_values(ps, length)
            cover = [d for d in small if d * y >= length]
            for start in (1, 110, 800, 3000):
                xx = {t for t in smooth_values(ps, start + length) if start <= t < start + length}
                require(all(t < length or any(t % d == 0 for d in cover) for t in xx), 'short divisor')
                require(len(xx) <= (y + 2) * len(small), 'short interval bound')
    ps = (5, 7, 11)
    for t in (1, 2, 3):
        counts = [0] * 5
        for n in range(prod(ps)):
            low = [sum((-n) % p == j for p in ps) < t for j in range(4)]
            for j in range(5):
                counts[j] += int(all(low[:j]))
        for j in range(1, 5):
            require(counts[j] * prod(ps) <= counts[j-1] * counts[1], 'negative association')
    for d in range(1, 15):
        for u in range(1, 120):
            z = u*u - u + 1
            if z % d:
                continue
            v = root(z // d, 3)
            if d * v ** 3 == z:
                xx, yy = 4*d*v, 4*d*(2*u-1)
                require(yy*yy == xx**3 - 48*d*d, 'Mordell identity')
    for r in (3, 4, 5):
        modulus = prod(PRIMES[:r-1])
        for n in range(modulus):
            k = (-n) % modulus
            require(max(0, k - (modulus-2)) <= 1, 'short-window anchor at offset 0/1')


DIG_POINT = {
    (5, 3): '3037c7837668d038c6cb6220a90e997097dfc66046b0c195f4a0fe0d501c0d31',
    (6, 3): '7224f4c4c357d278fb0e6802c11d0594a8d9d8a1a7d9a656dfcc799b9244ae33',
    (6, 4): '3dcd2d7d1fd3768a27e7734dc745e90415d7c17a7aa8f5484eac91e0ccc9061b'}
DIG_WIN = {
    (3, 8): 'a4544d81280c181e4cc035ea8445ad602d1f729677ef9c7df592667998cf9edc',
    (3, 9): 'b1970377b9cb7e9ce38adfb0ee6ff7dadcc7ec27ababff978463cc298226fdb6',
    (4, 40): '6409287f25af47bc31b9bed97795130bdcade079c9f6db125ea38b745693183d',
    (4, 41): '09104d5b7dd1c4d0d257e3cd7b29796d8b00dbc1dfe713c7730f8d80703b5c22',
    (5, 328): '83917cc75833fcdccaf365f2d389d916cb5581211686d745a06b635cc7ef98d6',
    (5, 329): 'b1dec74c126af86d1fd2dedc26b29bcdd188ee05aa4a1ac292f9720a482fc6aa'}
RULES = {
    (5, 3): [478, 588, 165, 743, 336, 55, 54, 13122],
    (5, 4): [50, 0, 0, 428, 1832, 0, 0, 0],
    (5, 5): [2, 0, 0, 48, 2260, 0, 0, 0],
    (6, 3): [8086, 12821, 1345, 5090, 2688, 125, 118, 13122],
    (6, 4): [1078, 860, 43, 6105, 21944, 5, 5, 6000],
    (6, 5): [74, 0, 0, 1004, 28952, 0, 0, 0]}
WINS = {
    (3, 8): ([1, 6931], 242, 37, 211), (3, 9): ([], 243, 32, 92),
    (4, 40): ([1, 8191], 1799, 310, 1051), (4, 41): ([], 1800, 302, 728),
    (5, 328): ([1], 18523, 3103, 8251), (5, 329): ([], 18524, 3096, 8250)}


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    require(sys.argv[1:] in ([], ['--classes']), 'use --classes or no arguments')
    for n in range(1, 65):
        for w in (1, 3, 5):
            for r in (2, 3, 4):
                require(hit(n, w, r) == direct_window(n, w, r), 'direct comparison')
    for x in range(1, 70):
        for r in (3, 4, 5):
            escape(r, x)
    for a in range(48):
        for b in range(48):
            d = 2 ** (a % 27) * 3 ** (b % 27)
            x = 2 ** (a // 27) * 3 ** (b // 27)
            require(d * x ** 27 == 2 ** a * 3 ** b, 'bounded kernel')
    finite_lemmas()
    res, winout = {}, {}
    for size in (5, 6):
        ps = PRIMES[:size]
        verify_reach(ps, monoid(ps))
        tris = triangles(ps, 2000000)
        require(len(tris) == (190 if size == 5 else 545), 'external complete cardinality')
        require(all(a + b == c and gcd(a, b) == 1 and a <= b for a, b, c in tris), 'standard triples')
        require(len(set(tris)) == len(tris), 'distinct triples')
        for r in (3, 4, 5):
            rows, sig = audit_classes(ps, tris, r, bool(sys.argv[1:]))
            require(sig[:-1] == RULES[size, r], 'class census')
            require(sig[-1] == DIG_POINT.get((size, r), digest([])), 'point exception fingerprint')
            res['%s:%s' % (prod(ps), r)] = sig
            if size == 5:
                continue
            for (target, w), ref in WINS.items():
                if target != r:
                    continue
                fails, pairs = window(rows, smooth_values(ps, w + ps[-1]), w)
                if (r, w) == (3, 8):
                    for n in fails:
                        anchor = {i + k for i in range(w) for k in rows[(n + i) % prod(ps)][1]}
                        require(anchor == {5} and gcd(n + 5, prod(ps)) == 6, 'unique 2,3 anchor')
                cand = candidates(pairs, tris, prod(ps))
                low = [n for n in cand if not hit(n, w, r)]
                sigw = (fails, len(cand), len(low), max(low, default=0))
                require(sigw == ref, ('window', r, w, sigw))
                require(digest(low) == DIG_WIN[r, w], 'window exception fingerprint')
                winout['%s:%s' % (r, w)] = [sigw, digest(low)]
    print(json.dumps({'status': 'PASS', 'classes': res, 'windows': winout, 'mutations': mutations()}, sort_keys=True, separators=(',', ':')))


if __name__ == '__main__':
    main()
