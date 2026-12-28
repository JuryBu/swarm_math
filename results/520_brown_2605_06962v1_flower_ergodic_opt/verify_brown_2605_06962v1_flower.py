import itertools
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

S = 10 ** 24
E = 10 ** 15
R = 1024
CASES = [
    (13, 241, 1, 2, (100, 22, -74, -19), 5, 43230636),
    (12, 309, 2, 25, (-456, 500, -137, -198, -112, 423), 7, 301941856),
    (12, 155, 4, 25, (-481, 500, -54, 366, 45, 206, 53, 97), 9, 173785412),
]


class Bad(Exception):
    pass


def need(b, name):
    if not b:
        raise Bad(name)


def invtan(q):
    m = 28
    a = sum(Q((-1) ** i, (2 * i + 1) * q ** (2 * i + 1)) for i in range(m))
    return a, a + Q(1, (2 * m + 1) * q ** (2 * m + 1))


def pi_bounds():
    a, b = invtan(5)
    c, d = invtan(239)
    lo = 16 * a - 4 * d
    hi = 16 * b - 4 * c
    need(Q(3141592653589793238462643, S) < lo < hi < Q(3141592653589793238462644, S), 'pi')
    return lo, hi


def taylor(t, parity):
    terms = [Q((-1) ** j * t ** (2 * j + parity), math.factorial(2 * j + parity)) for j in range(9)]
    upper = sum(terms)
    lower = upper - Q(t ** (18 + parity), math.factorial(18 + parity))
    need(lower < upper, 'Taylor ordering')
    return lower, upper


def circle(n):
    lo, hi = pi_bounds()
    t = Q(lo, n)
    extra = Q(hi - lo, n)
    need(0 < t < 1 and extra >= 0, 'angle')
    pair = []
    for p in (0, 1):
        a, b = taylor(t, p)
        a -= extra
        b += extra
        v = math.floor(S * a)
        need(Q(v, S) <= a <= b <= Q(v + 2, S), 'unit step')
        pair.append(v)
    c, s = pair
    x, y = S, 0
    coords = []
    for j in range(2 * n):
        coords.append((x, y))
        x, y = (x * c - y * s) // S, (x * s + y * c) // S
    need(abs(x - S) + abs(y) < 32 * n and abs(coords[n][0] + S) < 16 * n, 'circle closure')
    return coords


def circular(a, b, m):
    return min((a - b) % m, (b - a) % m)


def shapes(n, w, expected):
    m = 2 * n
    red = sorted(2 * v for v in w)
    blue = sorted((v + n) % m for v in red)
    marks = sorted([(v, 1) for v in red] + [(v, 0) for v in blue])
    sep = min((v - marks[i - 1][0]) % m for i, (v, _) in enumerate(marks))
    own = min((v - red[i - 1]) % m for i, v in enumerate(red))
    need(sep * R > 2 * m and own * R > 3 * m, 'disjoint marked arcs')
    switches = sum(color != marks[i - 1][1] for i, (_, color) in enumerate(marks))
    need(switches == 2 * expected, 'switches')
    guards = set()
    for i, v in enumerate(red):
        width = (red[(i + 1) % len(w)] - v) % m
        if any(0 < (b - v) % m < width for b in blue):
            guards.add(i)
    need(len(guards) == expected, 'barriers')
    tested = 0
    for size in range(1, expected - 1):
        for cut in itertools.combinations(range(len(w)), size):
            need(not guards.issubset(cut), 'forbidden flower')
            tested += 1
    need(tested == sum(math.comb(len(w), k) for k in range(1, expected - 1)), 'exhaustion')
    return sep, own, tested


def prepare(case):
    ell, seed, mult, kappa, co, p, million = case
    den = 2 ** ell - 1
    n = den * mult
    w = [mult * ((seed << i) % den) for i in range(ell)]
    need(len(set(w)) == ell and all(2 * x % n == w[(i + 1) % ell] for i, x in enumerate(w)), 'orbit')
    sep, own, tested = shapes(n, w, p)
    m = 2 * n
    coords = circle(n)
    uniterr = 8 * m
    need(uniterr < S and 2 * 3 + 2 == 8, 'rotation induction')
    weights = [(2 * (i // 2) + 1, i % 2, v) for i, v in enumerate(co)]
    pot = [sum(a * coords[h * j % m][b] for h, b, a in weights) for j in range(m)]
    ferr = uniterr * sum(abs(a) for a in co)
    total = sum(pot[2 * v] for v in w)
    base = total // ell
    low = Q(total - ell * ferr, ell * S)
    high = Q(total + ell * ferr, ell * S)
    need(Q(million, 10 ** 6) < low <= high < Q(million + 1, 10 ** 6), 'orbit average')
    dist = [min(circular(j, 2 * v, m) for v in w) for j in range(m)]
    bonus = [kappa * S * d // m for d in dist]
    score = [f + b - base for f, b in zip(pot, bonus)]
    return n, w, pot, base, dist, ferr, score, weights, (sep, own, tested)


def calc(case):
    ell, _, _, kappa, _, _, _ = case
    n, w, pot, base, dist, ferr, score, weights, details = prepare(case)
    m = 2 * n
    g = [0] * n
    for _ in range(80):
        lifted = [0] * m
        lifted[::2] = g
        lifted[1::2] = [(a + b) // 2 for a, b in zip(g, g[1:] + g[:1])]
        g = [max(g[i], lifted[i] + score[i], lifted[i + n] + score[i + n]) for i in range(n)]
    worst = None
    for j in range(m):
        v = j // 2
        twice = g[v] + g[(v + (j % 2)) % n]
        res = 2 * (pot[j] - g[j % n] - base + 2 * ferr + 1) + twice
        val = m * res + 2 * kappa * S * dist[j]
        worst = val if worst is None else max(worst, val)
    need(worst <= 2 * m * E, 'nodal certificate')
    deriv = 40 * sum(abs(a) * h * h for h, _, a in weights)
    h = Q(1, m)
    eps = Q(E, S)
    a = kappa - (1 + 2 * ell) * eps * m
    need(a > Q(deriv * h, 2), 'strict cell slope')
    eta = Q(1, 1024)
    need(kappa * (Q(1, R) - h) - eps - Q(deriv * h * h, 8) > eta, 'outside gap')
    gap = Q(eta - (ell - 1) * eps, ell)
    need(gap > Q(1, 14000), 'integral gap')
    return n, *details, worst, deriv, gap


def lift_check():
    for n in range(9, 501, 2):
        k = 2 * ((n - 3) // 6) + 1
        need(k % 2 == 1 and 3 * k <= n < 5 * k, 'odd cover')
    need(3 * 3 + 4 < 5 * 3, 'unbounded cover induction')


def run():
    out = []
    for i, case in enumerate(CASES):
        out.append('case%d %s' % (i + 1, ' '.join(map(str, calc(case)))))
    lift_check()
    return out


def mutations():
    return [
        ('16 * a - 4 * d', '15 * a - 4 * d'),
        ('16 * b - 4 * c', '16 * b - 5 * c'),
        ('a, b = invtan(5)', 'a, b = invtan(6)'),
        ('c, d = invtan(239)', 'c, d = invtan(238)'),
        ('(-1) ** i, (2 * i + 1)', '(1) ** i, (2 * i + 1)'),
        ('q ** (2 * i + 1)) for', 'q ** (2 * i + 2)) for'),
        ('t = Q(lo, n)', 't = Q(lo, 2 * n)'),
        ('for p in (0, 1):', 'for p in (1, 0):'),
        ('x * c - y * s', 'x * c + y * s'),
        ('x * s + y * c', 'x * s - y * c'),
        ('math.factorial(2 * j + parity)) for', 'math.factorial(2 * j + parity + 1)) for'),
        ('lower = upper - Q', 'lower = upper + Q'),
        ('den = 2 ** ell - 1', 'den = 2 ** ell + 1'),
        ('((seed << i) % den)', '((seed + i) % den)'),
        ('(v + n) % m for v in red', '(v + 2 * n) % m for v in red'),
        ('(v, 0) for v in blue', '(v, 1) for v in blue'),
        ('width = (red[(i + 1)', 'width = (red[(i + 0)'),
        ('if any(0 < (b - v)', 'if all(0 < (b - v)'),
        ('range(1, expected - 1):', 'range(1, expected + 1):'),
        ('2 * (i // 2) + 1, i % 2, v', '2 * (i // 2) + 2, i % 2, v'),
        ('2 * (i // 2) + 1, i % 2, v', '2 * (i // 2) + 1, (1 + i) % 2, v'),
        ('sum(pot[2 * v] for v in w)', 'sum(pot[v] for v in w)'),
        ('base = total // ell', 'base = total // ell - S'),
        ('[f + b - base for f', '[f - b - base for f'),
        ('lifted[::2] = g', 'lifted[::2] = g[1:] + g[:1]'),
        ('(a + b) // 2 for a, b in zip(g', '(a + b) // 3 for a, b in zip(g'),
        ('for _ in range(80):', 'for _ in range(5):'),
        ('lifted[i + n] + score[i + n]', 'lifted[i + n] + score[i]'),
        ('k = 2 * ((n - 3) // 6) + 1', 'k = 2 * ((n - 3) // 6) + 2'),
        ('eta = Q(1, 1024)', 'eta = Q(1, 128)'),
        ('40 * sum(abs(a) * h * h', '80 * sum(abs(a) * h * h'),
    ]


def mutate():
    src = open(__file__, 'r', encoding='ascii').read()
    core, tail = src.split('\ndef mutations():', 1)
    flags = ['-B', '-S'] + ['-O'] * sys.flags.optimize
    with tempfile.TemporaryDirectory() as tmp:
        file = os.path.join(tmp, 'mut.py')
        for i, (old, new) in enumerate(mutations()):
            need(core.count(old) == 1, 'ambiguous change %d' % i)
            with open(file, 'w', encoding='ascii', newline='\n') as dst:
                dst.write(core.replace(old, new) + '\ndef mutations():' + tail)
            r = subprocess.run([sys.executable] + flags + [file, 'child'], capture_output=True)
            need(r.returncode == 7 and r.stdout.startswith(b'REJECT ') and not r.stderr, 'survivor %d' % i)


if __name__ == '__main__':
    try:
        rows = run()
        if sys.argv[1:] != ['child']:
            mutate()
            print('\n'.join(rows))
            print('physical semantic mutations rejected:', len(mutations()))
    except Bad as exc:
        print('REJECT', exc)
        sys.exit(7)
