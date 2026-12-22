# -*- coding: utf-8 -*-
import ast
import hashlib
import itertools
import math
import sys
from collections import Counter
from functools import lru_cache
from pathlib import Path


def primes_upto(n):
    return tuple(k for k in range(2, n + 1) if all(k % d for d in range(2, math.isqrt(k) + 1)))


P = primes_upto(23)
M = math.prod(P)
T = 7920
PR = primes_upto(27000)
TWENTY = (1, 9699691, 23483461, 24272431, 38798761, 53371501, 58198141, 62282221, 63071191, 81681601,
          93933841, 103633531, 111569641, 116396281, 135563611, 145263301, 152131981, 174362371, 193761751, 210330121)


def smooth(n, ps):
    if not n:
        return False
    n = abs(n)
    for p in ps:
        while n % p == 0:
            n //= p
    return n == 1


def oldflags(z, ps=P):
    for d in range(-5, 25):
        k = max(0, d - 2)
        votes = sum(p > k and (z + d) % p == 0 for p in ps)
        if votes >= 3 or (votes == 2 and smooth(d, ps)):
            return False
    return True


def oddpart(n):
    while n % 2 == 0:
        n //= 2
    return n


def oldphases():
    good = {z for s in (6, 6936) for z in range(s, M, 30030) if oldflags(z)}
    ex = range(T // 6)
    a = [pow(2, 1 + 6 * u, M) for u in ex]
    b = [pow(3, 1 + 6 * v, M) for v in ex]
    rows = []
    c = [0, 0, 0]
    for u in ex:
        for v in range(3 * u % 10, T // 6, 10):
            if a[u] * b[v] % M not in good:
                c[0] += 1
            elif oddpart(math.gcd(math.gcd(6 * u, 6 * v), T)) != 3:
                c[1] += 1
            elif any((pow(2, 2 * u, p) * pow(3, 2 * v, p) + 1) % p == 0 for p in (5, 13, 17)):
                c[2] += 1
            else:
                rows.append((u, v))
    return tuple(c), rows


@lru_cache(None)
def compatible(period):
    return tuple(p for p in PR if p > 3 and pow(2, period, p) == 1 and pow(3, period, p) == 1)


def mres(u, v, ps):
    return {p: pow(2, 1 + 6 * u, p) * pow(3, 1 + 6 * v, p) % p for p in ps}


def columns(res, cap):
    boxes = {}
    for p, m in res.items():
        for d in range((5 - m) % p - 5, min(p + 2, cap + 1), p):
            boxes.setdefault(d, []).append(p)
    return boxes


@lru_cache(None)
def charvec(s, qs):
    return sum(1 << i for i, q in enumerate(qs) if pow(s % q, (q - 1) // 2, q) == q - 1)


def impossible(rs, qs, allowed):
    mask = sum(1 << i for i, r in enumerate(rs) if r)
    target = sum(1 << i for i, (r, q) in enumerate(zip(rs, qs)) if pow(r, (q - 1) // 2, q) == q - 1)
    basis = {}
    for s in allowed:
        z = charvec(s, qs) & mask
        while z:
            i = z.bit_length() - 1
            if i not in basis:
                basis[i] = z
                break
            z ^= basis[i]
    while target:
        i = target.bit_length() - 1
        if i not in basis:
            return True
        target ^= basis[i]
    return False


def support(z, d, res):
    return tuple(z) + tuple(p for p in PR if p <= d - 2 and (p not in res or (res[p] + d) % p == 0))


def ordinary(u, v, t, first):
    ps = compatible(t)
    qs = ps if first else tuple(p for p in ps if p <= 1500)
    res = mres(u, v, (2, 3) + ps)
    box = columns(res, 201)
    if any(len(z) >= 3 for z in box.values()):
        return 1
    for d, z in box.items():
        if d and len(z) == 2 and d <= 200:
            if impossible([(res[p] + d) % p for p in qs], qs, support(z, d, res)):
                return 2
    return 0


def cyclo_values(u, v, ps):
    a = {p: pow(2, 2 * u, p) * pow(3, 2 * v, p) % p for p in ps}
    return ({p: (s + 1) % p for p, s in a.items()}, {p: (s * s - s + 1) % p for p, s in a.items()})


def cyclo(u, v, t):
    ps = compatible(t // 3)
    qs = tuple(p for p in compatible(t) if p <= 1500)
    for vals in cyclo_values(u, v, ps):
        fixed = [q for q in ps if vals[q] == 0]
        if len(fixed) >= 2:
            return 3
        if fixed and impossible([vals.get(q, 0) for q in qs], qs, fixed + [2]):
            return 4
    return 0


def fours(w):
    return ((w - 1) ** 2 + 1, (w + 1) ** 2 + 1,
            w ** 4 - 2 * w ** 3 + 2 * w * w - 4 * w + 4, w ** 4 + 2 * w ** 3 + 2 * w * w + 4 * w + 4)


def orbit(p, step):
    gen = (pow(2, step, p), pow(3, step, p))
    seen, todo = {1}, [1]
    while todo:
        h = todo.pop()
        for s in gen:
            z = h * s % p
            if z not in seen:
                seen.add(z)
                todo.append(z)
    return seen


@lru_cache(None)
def possible_roots(p, step):
    h = orbit(p, step)
    roots = tuple({w for w in range(p) if fours(w)[i] % p == 0} for i in range(4))
    return tuple({r * s % p for r in rs for s in h} for rs in roots)


def aur_status(u, v, t):
    if u % 2 or v % 2 or t % 12:
        return (False,) * 4
    e = t // 12
    small = tuple(p for p in PR if 5 <= p <= 382)
    qs = compatible(e)
    w = {p: pow(2, u // 2, p) * pow(3, v // 2, p) % p for p in small + qs}
    out = []
    for i in range(4):
        allowed = [2, 3] + [p for p in small if w[p] in possible_roots(p, e)[i]]
        rs = [fours(w[q])[i] % q for q in qs]
        big = any(not r and q > 382 for q, r in zip(qs, rs))
        out.append(big or impossible(rs, qs, allowed))
    return tuple(out)


def refine(rows, t, factor):
    counts = Counter()
    left = []
    for u, v in rows:
        for j, k in itertools.product(range(factor), repeat=2):
            a, b = u + j * (t // 6), v + k * (t // 6)
            nt = t * factor
            c = ordinary(a, b, nt, False) or cyclo(a, b, nt)
            if not c and sum(aur_status(a, b, nt)) >= 3:
                c = 5
            counts[c] += 1
            if not c:
                left.append((a, b))
    return counts, left


def forty_class(n, ps):
    qs = tuple(p for p in ps if p > 5)
    if impossible([(n + 29) % q for q in qs], qs, (2, 3, 5)):
        return 1
    box = {}
    for p in ps:
        for j in range(-n % p, p + 39, p):
            box.setdefault(j, []).append(p)
    for j, z in box.items():
        if len(z) >= 4:
            return 2
        if j != 29 and len(z) == 3:
            allowed = z + [p for p in ps if p <= j - 39 and (n + j) % p == 0]
            if impossible([(n + j) % q for q in qs], qs, allowed):
                return 3
    return 0


def extend40(rows, ps, p):
    m = math.prod(ps)
    counts, left = Counter(), []
    for a in rows:
        for h in range(p):
            b = a + h * m
            c = forty_class(b, ps + (p,))
            counts[c] += 1
            if c == 0:
                left.append(b)
    return counts, left


def entries(lo, hi, off, generators, mod, allowed):
    def visit(i, start):
        if i == len(generators):
            n = start - off
            if lo <= n <= hi and n % mod in allowed:
                yield n
        else:
            x = start * generators[i]
            while x <= hi + off:
                yield from visit(i + 1, x)
                x *= generators[i]
    return sorted(visit(0, 1))


def receipt(n, width, r):
    for j in range(width):
        rem, seen = n + j, 0
        for p in PR:
            if p > 3000:
                break
            if rem % p == 0:
                seen += 1
                while rem % p == 0:
                    rem //= p
                if seen == r - 1 and rem > 1:
                    return (j, p)
    return None


def low_window(n, w, r):
    for b in range(n, n + w):
        k = 0
        while k == 0 or k ** r < b:
            num = b + k
            if sum(p > k and num % p == 0 for p in PR if p <= num) >= r:
                return False
            k += 1
    return True


def ncounts(ps):
    miss, total = 1, 1
    for i, p in enumerate(ps):
        miss *= p - i
        total *= p
    return miss, total


def base_classes(w, r, h, ps):
    mod = math.prod(ps)
    left = []
    for n in range(mod):
        off = (-n) % h
        for j in range(w + ps[-1] - 1):
            k = max(0, j - w + 1)
            votes = sum(p > k and (n + j) % p == 0 for p in ps)
            if votes >= r or (votes == r - 1 and smooth(j - off, ps)):
                break
        else:
            left.append(n)
    return left


def short_patch(lo, hi, w, r, h, gs):
    total, fail = 0, []
    step = math.prod(gs)
    for m in entries(lo, hi + h - 1, 0, gs, 1, {0}):
        for n in range(max(lo, m - step + 1), min(hi, m) + 1):
            total += 1
            if receipt(n, w, r) is None and (n > 5000 or low_window(n, w, r)):
                fail.append(n)
    return total, fail


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    driver()


SIX = ((112, 1096), (712, 736), (952, 376), (982, 1156), (1192, 16), (1192, 136))
EIGHT = (1, 9699691, 24272431, 38798761, 58198141, 93933841, 103633531, 152131981)


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def fixtures(g, group):
    def call(key, *args):
        return g[key](*args)
    pts = SIX + ((22, 76), (52, 736), (4, 32), (25, 193), (112, 976))
    if group == 'base':
        return (call('primes_upto', 49), tuple(call('smooth', d, P) for d in (-29, -23, 0, 1, 24)),
                tuple(call('oldflags', z) for z in range(3, 1900)), tuple(call('oddpart', x) for x in (2, 4, 6, 12, 18)))
    if group == 'entry':
        return (call('base_classes', 8, 3, 6, P[:5]), call('base_classes', 40, 4, 30, P[:5]),
                call('short_patch', 212, 436, 8, 3, 6, (2, 3)), call('short_patch', 1052, 1302, 40, 4, 30, (2, 3, 5)))
    if group == 'old':
        c, rows = call('oldphases')
        return c, tuple(rows)
    if group == 'period':
        return (call('compatible', 660), call('compatible', T), call('mres', 2, 3, P), call('columns', call('mres', 2, 3, P), 30))
    if group == 'chars':
        qs = (5, 7, 11, 13)
        samples = ([1, 1, 1, 1], [0, 2, 3, 5], [4, 0, 8, 9], [3, 2, 5, 0])
        return (tuple(call('charvec', n, qs) for n in range(12)),
                tuple(call('impossible', rs, qs, s) for rs in samples for s in ((), (2,), (3,), (5, 7), (2, 3, 5, 7))),
                call('support', [23, 37], 15, {2: 1, 3: 0, 5: 0, 7: 2, 11: 9, 13: 11}))
    if group == 'ord':
        xs = [(z, (3 * z) % 10 + 10 * h) for z in range(1, 60) for h in range(3)]
        return tuple(call('ordinary', a, b, T, True) for a, b in xs)
    if group == 'cyclo':
        return (call('cyclo_values', 5, 4, (7, 11, 17)), tuple(call('cyclo', u, v, T) for u, v in pts),
                tuple(call('cyclo', u + i * 1320, v + j * 1320, T * 2) for u, v in SIX for i, j in itertools.product(range(2), repeat=2)))
    if group == 'four':
        return (tuple(call('fours', i) for i in (0, 1, 3, 12)), tuple(call('orbit', p, 3) for p in (7, 13, 31, 41)),
                tuple(call('possible_roots', p, 3) for p in (5, 7, 13, 17, 31)))
    if group == 'aur':
        return tuple(call('aur_status', u, v, T) for u, v in pts)
    if group == 'refine':
        return call('refine', SIX, T, 2), call('refine', [(22, 76)], T, 1)
    if group == 'large':
        return (tuple(call('forty_class', n, P) for n in TWENTY), call('extend40', EIGHT, P, 29))
    if group == 'patch':
        return (call('entries', 31, 145, 5, (2, 3), 1, {0}), call('entries', 1, 1001, 29, (2, 3, 5), 30, {1}),
                tuple(call('receipt', n, 5, r) for n in range(1, 55) for r in (3, 4)),
                tuple(call('low_window', n, w, r) for n, w, r in ((1, 5, 3), (211, 8, 3), (212, 8, 3), (1051, 40, 4), (1052, 40, 4), (30, 1, 3))),
                call('ncounts', (2, 3, 5, 7)))
    raise ValueError('unknown fixture')


MUT = (
    ('base', 'isqrt(k) +| 1', 'isqrt(k)'),
    ('base', 'return n ==| 1', 'return n == 23'),
    ('base', 'k = max(0, d -| 2)', 'k = max(0, d + 2)'),
    ('base', 'votes == 2 and smooth(d,| ps)', 'votes == 2 and d == 0 and smooth(d, ps)'),
    ('base', 'while n % 2| == 0:', 'while n % 4 == 0:'),
    ('entry', 'off = (-n) %| h', 'off = n % h'),
    ('entry', 'smooth(j - off,| ps)', 'smooth(j + off, ps)'),
    ('entry', 'm - step +| 1', 'm - step + 2'),
    ('entry', 'min(hi, m) +| 1', 'min(hi, m)'),
    ('old', 'range(3 * u %| 10,', 'range(u % 10,'),
    ('old', 'for p in (5, 13,| 17)', 'for p in (5, 17)'),
    ('period', 'pow(3, period, p)| == 1', 'pow(3, period, p) != 1'),
    ('period', 'pow(2, 1 + 6 * u, p) *| pow(3, 1 + 6 * v, p)', 'pow(2, 2 + 6 * u, p) * pow(3, 1 + 6 * v, p)'),
    ('period', 'range((5 - m) % p -| 5,', 'range((5 - m) % p + 5,'),
    ('period', 'min(p + 2,| cap + 1)', 'min(p, cap + 1)'),
    ('chars', 'pow(s % q, (q - 1) // 2, q) ==| q - 1', 'pow(s % q, (q - 1) // 2, q) == 1'),
    ('chars', 'if pow(r, (q - 1) // 2, q) ==| q - 1', 'if pow(r, (q - 1) // 2, q) == 1'),
    ('chars', 'charvec(s, qs) &| mask', 'charvec(s, qs) | mask'),
    ('chars', 'if p <= d - 2 and| (p not in res', 'if p < d - 2 and (p not in res'),
    ('chars', 'p not in res or (res[p] + d) % p| == 0', 'p not in res or (res[p] + d) % p != 0'),
    ('ord', 'any(len(z) >= 3 for z in| box.values())', 'any(len(z) >= 4 for z in box.values())'),
    ('ord', 'if d and len(z) == 2 and| d <= 200:', 'if d and len(z) == 2 and d <= 1:'),
    ('cyclo', '(s * s - s + 1)| % p', '(s * s + s + 1) % p'),
    ('cyclo', 'ps = compatible(t| // 3)', 'ps = compatible(t // 6)'),
    ('cyclo', 'if fixed and impossible([vals.get(q, 0) for q in qs], qs, fixed +| [2])', 'if fixed and impossible([vals.get(q, 0) for q in qs], qs, list(qs))'),
    ('four', '2 * w * w - 4 * w| + 4', '2 * w * w + 4 * w + 4'),
    ('four', 'pow(3, step,| p))', '1)'),
    ('four', 'if fours(w)[i] % p| == 0', 'if fours(w)[i] % p == 1'),
    ('four', 'r * s % p for r in rs for| s in h', 'r % p for r in rs for s in h'),
    ('aur', 'e = t| // 12', 'e = t // 6'),
    ('aur', 'if 5 <= p| <= 382', 'if 5 <= p <= 37'),
    ('aur', 'rs = [fours(w[q])[i]| % q for q in qs]', 'rs = [fours(w[q])[(i + 1) % 4] % q for q in qs]'),
    ('refine', 'v + k * (t| // 6)', 'v + j * (t // 6)'),
    ('refine', 'sum(aur_status(a, b, nt))| >= 3', 'sum(aur_status(a, b, nt)) >= 4'),
    ('large', '(n + 29) % q for q in qs], qs, (2, 3,| 5)', '(n + 29) % q for q in qs], qs, (2, 3)'),
    ('large', 'range(-n % p, p + 39,| p)', 'range(-n % p, p + 29, p)'),
    ('large', 'b = a + h *| m', 'b = a + h * (m + 1)'),
    ('large', 'for h in range(p):\n            b = a| + h', 'for h in range(p - 1):\n            b = a + h'),
    ('patch', 'x = start *| generators[i]', 'x = start'),
    ('patch', 'if lo <= n <= hi and| n % mod in allowed', 'if lo < n < hi and n % mod in allowed'),
    ('patch', 'while rem % p ==| 0:', 'if rem % p == 0:'),
    ('patch', 'if seen == r - 1 and| rem > 1', 'if seen == r - 2 and rem > 1'),
    ('patch', 'sum(p > k and num % p| == 0', 'sum(p >= k and num % p == 0'),
    ('patch', 'while k == 0 or k ** r| < b:', 'while k == 0:'),
    ('patch', 'miss *= p -| i', 'miss *= p + i'),
    ('patch', 'total *=| p\n    return miss', 'total *= p - 1\n    return miss'),
)


def negatives(src):
    refs = {}
    for group, anchor, new in MUT:
        if group not in refs:
            refs[group] = fixtures(globals(), group)
        old = anchor.replace('|', '')
        need(src.count(old) == 1, 'nonunique: ' + old)
        env = {'__name__': 'mutation_only'}
        exec(compile(src.replace(old, new, 1), '<mutant>', 'exec'), env)
        actual = fixtures(env, group)
        need(actual != refs[group], 'alive: ' + old)
    return len(MUT)


def driver():
    src = Path(__file__).read_bytes()
    need(not src.startswith(b'\xef\xbb\xbf') and b'\r' not in src, 'encoding')
    need(max(map(len, src.splitlines())) <= 240, 'width')
    code = src.decode('utf-8')
    tree = ast.parse(code)
    for x in ast.walk(tree):
        need(not isinstance(x, (ast.Assert, ast.Div)), 'assertion or true division')
        need(type(x).__name__ != 'Match' and getattr(x, 'attr', '') != 'bit_count', 'new syntax')
        need(not (isinstance(x, ast.Constant) and isinstance(x.value, float)), 'floating constant')
        need(not (isinstance(x, ast.BinOp) and isinstance(x.op, ast.Pow) and isinstance(x.right, ast.UnaryOp)), 'signed power')
    base8 = base_classes(8, 3, 6, P[:6])
    base40 = base_classes(40, 4, 30, P[:6])
    need(base8 == [1, 6931, 13651, 27511] and base40 == [1, 8191], 'base')
    exp = [(a, b) for a, b in itertools.product(range(1, 61), repeat=2)
           if (pow(2, a, 30030) * pow(3, b, 30030) - 5) % 30030 in base8]
    need(len(exp) == 10 and all(a % 6 == 1 and b % 60 == (3 * a - 2) % 60 for a, b in exp), 'entry phases')
    possible = {(pow(2, a, 30030) * pow(3, b, 30030) - 5) % 30030 for a, b in exp}
    need(possible == {1, 6931}, 'entry centers')
    old40 = [n for a in base40 for n in range(a, M, 30030)
             if all(sum(p > max(0, j - 39) and (n + j) % p == 0 for p in P) < (3 if smooth(j - 29, P) else 4) for j in range(62))]
    need(sorted(old40) == list(TWENTY), 'old forty')
    small = 52 * 6313843404
    ct8, bad8 = short_patch(212, small, 8, 3, 6, (2, 3))
    ct40, bad40 = short_patch(1052, small, 40, 4, 30, (2, 3, 5))
    need(not bad8 and not bad40, 'initial finite patch')
    print('base: 8=[1,6931,13651,27511]->2; 40=[1,8191]->20; small-patches=%d,%d' % (ct8, ct40))
    counts, rows = oldphases()
    need(counts == (153780, 7708, 5872) and len(rows) == 6880, 'old eight')
    cc, rem = Counter(), []
    for u, v in rows:
        c = ordinary(u, v, T, True)
        cc[c] += 1
        if not c:
            rem.append((u, v))
    need(cc == {1: 1134, 2: 5679, 0: 67} and all(not (a % 2 or b % 2) for a, b in rem), 'phase sieve')
    c1, left = refine(rem, T, 1)
    c2, none = refine(left, T, 2)
    need(c1 == {5: 44, 4: 17, 0: 6} and tuple(left) == SIX, 'four-split')
    need(c2 == {5: 9, 4: 8, 2: 7} and not none, 'lifts')
    print('eight: 174240 -> 6880 -> 67 -> 6; lifted 24 -> 0 (7+8+9); infinite threshold 212')
    need(all(math.prod(fours(w)) == w ** 12 + 64 for w in range(15)), 'polynomial product')
    rows = [n for n in TWENTY if forty_class(n, P) == 0]
    need(tuple(rows) == EIGHT, 'forty center')
    e8 = entries(212, 10 ** 60, 5, (2, 3), 30030, possible)
    e40 = entries(1052, 10 ** 120, 29, (2, 3, 5), M, set(rows))
    for values, w, r, size, last in ((e8, 8, 3, 35, 3), (e40, 40, 4, 40, 9)):
        receipts = [receipt(n, w, r) for n in values]
        need(len(values) == size and None not in receipts and max(j for j, p in receipts) == last, 'sparse patch')
    need(low_window(211, 8, 3) and low_window(1051, 40, 4), 'last counterexamples')
    print('finite: eight 35/35 <=10^60; forty 40/40 <=10^120; last low 211/1051')
    ps = P
    for p, ans in ((29, (70, 112, 8, 42)), (31, (462, 1050, 71, 587)), (37, (3010, 8316, 554, 5214))):
        c, rows = extend40(rows, ps, p)
        need(tuple(c[i] for i in range(4)) == ans and {n % M for n in rows} == set(EIGHT), 'forty descendants')
        ps += (p,)
    print('forty: 20 -> 8 mod 223092870; lifted survivors at 29/31/37 = 70/462/3010')
    loss, total = ncounts(PR[:32])
    need((total - loss) * 100000000 // total == 99998377, 'conditional coverage')
    need(sum(len({-n % p for p in P[:4]}) == 4 for n in range(210)) == ncounts(P[:4])[0], 'density oracle')
    print('single: fixed first 32 primes, >=99.998377% effective eventual coverage')
    print('semantic source mutations: %d/%d rejected' % (negatives(code), len(MUT)))


if __name__ == '__main__':
    main()
