"""Finite exact checks for two resonance envelopes; not a proof of the asymptotics."""
import hashlib
import itertools
import random
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Bad(Exception):
    pass


def ck(ok, why):
    if not ok:
        raise Bad(why)


def ga(a, b):
    return a[0] + b[0], a[1] + b[1]


def gm(a, b):
    return a[0] * b[0] - a[1] * b[1], a[1] * b[0] + a[0] * b[1]


def neg(a):
    return -a[0], -a[1]


def accum(d, k, v):
    nv = ga(d.get(k, (0, 0)), v)
    if nv != (0, 0):
        d[k] = nv
    else:
        d.pop(k, None)


def site(old, x, b, c):
    # States 0=left-moving, 1=right-moving. Multiply by u=2i at each site (z=1).
    nxt = [{}, {}]
    for src in range(2):
        for (length, weight), coef in old[src].items():
            accum(nxt[src], (length, weight), gm(coef, (0, 2)))
            accum(nxt[src], (length, weight + b), gm(coef, c if src else neg(c)))
            dst = 1 - src
            dl = 2 * x if src else -2 * x
            jump = neg(c) if src else c
            accum(nxt[dst], (length + dl, weight + b), gm(coef, jump))
    return nxt


def matrix(x, b, c):
    v = [{(0, 0): (1, 0)}, {}]
    for xx, bb, cc in zip(x, b, c):
        v = site(v, xx, bb, cc)
    return v[0]


def pd(x, b, mask):
    n = len(x) - 1
    length = sum(2 * (x[j+1] - x[j]) for j in range(n) if mask >> j & 1)
    wall = mask ^ (mask << 1)
    cost = sum(b[k] for k in range(n+1) if wall >> k & 1)
    return length, cost


def chords(x, b):
    return [(0, 0)] + [(2 * (x[j]-x[i]), b[i]+b[j]) for j in range(1, len(x)) for i in range(j)]


def cross(a, b, c):
    return (b[0]-a[0])*(c[1]-b[1]) - (b[1]-a[1])*(c[0]-b[0])


def hull(points):
    low = {}
    for l, w in points:
        low[l] = min(low.get(l, w), w)
    out = []
    for p in sorted(low.items()):
        while len(out) >= 2 and cross(out[-2], out[-1], p) <= 0:
            out.pop()
        out.append(p)
    return out


def slopes(h):
    return [F(b[1]-a[1], b[0]-a[0]) for a, b in zip(h, h[1:])]


def score(pt, t):
    return t * pt[0] - pt[1]


def span(m):
    if not m:
        return 0
    return ((1 << m.bit_length()) - 1) ^ ((m & -m) - 1)


def separate(x, b, t):
    plus = max(2*y*t-v for y, v in zip(x, b))
    minus = max(-2*y*t-v for y, v in zip(x, b))
    return max(0, plus+minus)


def checkcase(x, b, c):
    n = len(x)-1
    ps = [pd(x, b, m) for m in range(1 << n)]
    h = hull(ps)
    ck(h == hull(chords(x, b)), "chord-envelope")
    ck(h == hull(matrix(x, b, c)), "exact-transfer-hull")
    ss = slopes(h)
    ck(len(ss) <= n and ss[0] > 0 and list(sorted(set(ss))) == ss, "sharp-upper")
    for m, p in enumerate(ps):
        if span(m) != m:
            q = ps[span(m)]
            ck(q[0] > p[0] and q[1] < p[1], "strict-fill")
    prev = 0
    for i, p in enumerate(h):
        t = F((([0] + ss)[i] + (ss + [ss[-1]+1])[i]), 2)
        v = score(p, t)
        win = [k for k, q in enumerate(ps) if score(q, t) == v]
        ck(len(win) == 1 and max(score(q, t) for q in ps) == v, "unique-max")
        cur = win[0]
        ck(cur & prev == prev and cur == span(cur), "nested-spans")
        ck(separate(x, b, t) == v, "separable-chord")
        prev = cur
    return h


def lattice():
    # Complete local four-bit test for positivity-weighted cut submodularity.
    for a, b, c, d in itertools.product(range(2), repeat=4):
        left = abs(a-b) + abs(c-d)
        right = abs((a|c)-(b|d)) + abs((a&c)-(b&d))
        ck(left >= right, "cut-submodularity")


def quick():
    ck(ga((2, -3), (5, 4)) == (7, 1), "sum")
    ck(gm((2, -3), (5, 4)) == (22, -7), "product")
    ck(neg((3, -4)) == (-3, 4), "sign")
    d = {(2, 5): (0, 3)}
    accum(d, (2, 5), (0, -3))
    ck(not d, "cancellation")
    x, b = [0, 1, 3, 7], [2, 5, 9, 22]
    ck(pd(x, b, 5) == (10, 38), "two-block")
    ck(pd(x, b, 7) == (14, 24), "span-endpoints")
    ck(span(10) == 14 and span(20) == 28 and span(0) == 0, "fill")
    ck(chords(x, b) == [(0, 0), (2, 7), (6, 11), (4, 14), (14, 24), (12, 27), (8, 31)], "pairs")
    ck(cross((1, 3), (4, 7), (9, 15)) == 4, "orientation")
    ck(hull([(0, 0), (4, 8), (6, 14), (2, 5), (2, 4)]) == [(0, 0), (4, 8), (6, 14)], "lower-hull")
    ck(hull([(0, 0), (1, 1), (1, 4), (2, 3)]) == [(0, 0), (1, 1), (2, 3)], "same-length")
    ck(slopes([(1, 3), (4, 7), (9, 15)]) == [F(4, 3), F(8, 5)], "edge-slopes")
    ck(score((7, 6), F(3, 2)) == F(9, 2), "duality")
    ck(separate([0, 2, 7], [2, 1, 9], 1) == 3, "separation")
    # All four entries after one jump in the two possible incoming states.
    c = (3, 1)
    unit = {(0, 0): (1, 0)}
    ck(site([unit, {}], 2, 7, c) == [{(0, 0): (0, 2), (0, 7): (-3, -1)}, {(-4, 7): c}], "column-L")
    ck(site([{}, unit], 2, 7, c) == [{(4, 7): (-3, -1)}, {(0, 0): (0, 2), (0, 7): c}], "column-R")
    ck(matrix([1, 3], [2, 4], [(1, 0), (2, 0)]) ==
       {(0, 0): (-4, 0), (0, 2): (0, -2), (0, 4): (0, -4), (0, 6): (2, 0), (4, 6): (-2, 0)}, "two-deltas")
    lattice()


def mainmath():
    quick()
    rng = random.Random(1587)
    count = 0
    for n in range(1, 11):
        x = list(range(n+1))
        b = [2 + 6*j*j for j in x]
        h = checkcase(x, b, [(1, 0)] * (n+1))
        ck(slopes(h) == [F(5)] + [F(3*(2*j-1)) for j in range(2, n+1)], "attainment")
        count += 1
    for n in (7, 8, 9, 10):
        for mode in range(6):
            gaps = [rng.randint(1, 3) if mode & 2 else 1 for _ in range(n)]
            x = [0] + list(itertools.accumulate(gaps))
            b = [rng.randint(1, 4) if mode >= 2 else 2 for _ in x]
            c = [((-1)**rng.randrange(2), (rng.randint(1, 3) if mode & 1 else 0)) for _ in x]
            checkcase(x, b, c)
            count += 1
    # Exact coefficient cancellation at an interior chord; both polygon vertices survive.
    for c in [[(1, 0), (1, 0), (-1, 0)], [(0, 1), (1, 1), (0, -1)]]:
        d = matrix([0, 1, 2], [1, 1, 1], c)
        ck((2, 2) not in d and (4, 2) in d and hull(d) == [(0, 0), (4, 2)], "cancelled-interior")
    # Smaller exhaustive lattice enables fast default regression.
    total = 0
    for b in itertools.product((1, 3), repeat=6):
        x = [0, 1, 2, 3, 4, 5]
        h = hull(pd(x, b, m) for m in range(32))
        ck(h == hull(chords(x, b)) and len(h) <= 6, "binary-grid")
        total += 1
    return "OK: full Gaussian transfer cases=%d, binary weight grids=%d, sharp N=1..10" % (count, total)


# Each pair below identifies one exact operation in the mathematical implementation.
MUT = [
    ('a[0] + b[0]', 'a[0] - b[0]'), ('a[1] + b[1]', 'a[1] - b[1]'),
    ('a[0] * b[0] -', 'a[0] * b[0] +'), ('a[1] * b[1],', 'a[0] * b[1],'),
    ('a[1] * b[0] +', 'a[1] * b[0] -'), ('a[0] * b[1]\n', 'a[0] * b[0]\n'),
    ('return -a[0],', 'return a[0],'), (', -a[1]\n', ', a[1]\n'),
    ('nv != (0, 0)', 'nv == (0, 0)'), ('d.pop(k, None)', 'd[k] = (0, 0)'),
    ('range(2):', 'range(1):'), ('gm(coef, (0, 2))', 'gm(coef, (0, 1))'),
    ('if src else neg(c)', 'if not src else neg(c)'), ('dst = 1 - src', 'dst = src'),
    ('2 * x if src', '3 * x if src'), ('else -2 * x', 'else 2 * x'),
    ('neg(c) if src else c', 'c if src else neg(c)'), ('length + dl', 'length - dl'),
    ('gm(coef, jump)', 'gm(jump, jump)'), ('return v[0]', 'return v[1]'),
    ('sum(2 * (x[j+1]', 'sum(3 * (x[j+1]'), (' - x[j]) for j', ' + x[j]) for j'),
    ('if mask >> j & 1', 'if mask >> (j+1) & 1'), ('mask ^ (mask << 1)', 'mask | (mask << 1)'),
    ('if wall >> k & 1', 'if wall >> (k+1) & 1'), ('return length, cost', 'return cost, length'),
    ('2 * (x[j]-x[i])', '2 * (x[j]+x[i])'), ('b[i]+b[j]', 'b[i]-b[j]'),
    ('(b[0]-a[0])*', '(b[0]+a[0])*'), ('(c[1]-b[1]) -', '(c[1]+b[1]) -'),
    ('(b[1]-a[1])*', '(b[1]+a[1])*'), ('(c[0]-b[0])\n', '(c[0]+b[0])\n'),
    ('min(low.get(l, w), w)', 'max(low.get(l, w), w)'), ('out[-1], p) <= 0', 'out[-1], p) < 0'),
    ('F(b[1]-a[1],', 'F(b[1]+a[1],'), ('b[0]-a[0]) for a', 'b[0]+a[0]) for a'),
    ('t * pt[0] - pt[1]', 't * pt[0] + pt[1]'), ('(m & -m) - 1', '(m & -m) + 1'),
    ('max(2*y*t-v', 'max(2*y*t+v'), ('max(-2*y*t-v', 'max(-2*y*t+v'),
    ('max(0, plus+minus)', 'max(0, plus-minus)'), ('left >= right', 'left > right'),
]


def mutations():
    src = Path(__file__).read_text(encoding="ascii")
    code, tail = src.split("# Each pair below", 1)
    with tempfile.TemporaryDirectory() as temp:
        f = Path(temp, "child.py")
        ledger = []
        for i, (needle, change) in enumerate(MUT):
            ck(code.count(needle) == 1, "site-%d" % i)
            f.write_bytes((code.replace(needle, change) + "# Each pair below" + tail).encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            p = subprocess.run([sys.executable] + flags + [str(f), "--quick"], capture_output=True)
            ck(p.returncode == 3 and p.stdout.startswith(b"REJECT:") and not p.stderr, "survivor-%d" % i)
            ledger.append(str(i).encode("ascii") + b":" + p.stdout)
    digest = hashlib.sha256(b"".join(ledger)).hexdigest()
    return "OK: %d physical mutants rejected; ledger SHA256 %s" % (len(MUT), digest)


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutations"]:
            print(mutations())
        elif sys.argv[1:] == ["--quick"]:
            quick()
            print("OK: quick")
        else:
            print(mainmath())
    except Bad as err:
        print("REJECT:" + str(err))
        sys.exit(3)
