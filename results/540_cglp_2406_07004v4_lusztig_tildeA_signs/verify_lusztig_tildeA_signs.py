"""Integer alcove-walk verification; no network or third-party packages."""
import hashlib
import itertools
import os
import subprocess
import sys
import tempfile
from collections import deque
from functools import lru_cache
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


def need(test, msg):
    if not test:
        raise ValueError(msg)


def origin(m):
    return tuple(range(m))


def act(w, s):
    m = len(w)
    v = list(w)
    if s == m:
        return w[1:] + (w[0] + m,)
    if s == 0:
        v[0], v[-1] = w[-1] - m, w[0] + m
    else:
        v[s - 1], v[s] = w[s], w[s - 1]
    return tuple(v)


def elt(m, word):
    w = origin(m)
    for s in word:
        w = act(w, s)
    return w


def length(w):
    m = len(w)
    return sum(abs((b - a) // m) for i, a in enumerate(w) for b in w[i + 1:])


def red(w):
    m = len(w)
    tail = []
    while True:
        options = [i for i in range(1, m) if w[i - 1] > w[i]]
        if w[-1] > w[0] + m:
            options.append(0)
        if not options:
            break
        s = options[0]
        tail.append(s)
        w = act(w, s)
    k = w[0]
    need(w == tuple(k + i for i in range(m)), "non-rotation in reduction")
    return (m,) * (k % m) + tuple(reversed(tail))


def compose(x, y):
    m = len(x)
    return tuple(x[a % m] + m * (a // m) for a in y)


def norm(w):
    m = len(w)
    k = (sum(w) - sum(origin(m))) // (m * m)
    return tuple(a - k * m for a in w)


def inv(w):
    m = len(w)
    v = [0] * m
    for i, t in enumerate(w):
        v[t % m] = i - m * (t // m)
    return tuple(v)


def partitions(n, cap=None):
    if n == 0:
        yield ()
    for h in range(min(n, n if cap is None else cap), 0, -1):
        for tail in partitions(n - h, h):
            yield (h,) + tail


def transpose(lam):
    return tuple(sum(h > j for h in lam) for j in range(lam[0]))


def rowids(lam):
    return tuple(k for k, h in enumerate(lam) for _ in range(h))


def columns(lam):
    return tuple(sum(lam[:i]) + j for j in range(lam[0]) for i, h in enumerate(lam) if j < h)


def longest(shape):
    return tuple(sum(shape[:k]) + j for k, h in enumerate(shape) for j in reversed(range(h)))


def canonical(lam, g):
    q = g[0] // lam[0]
    return tuple(t - q * h for h, t in zip(lam, g))


def dirs(lam):
    return tuple(sorted(set(itertools.permutations(rowids(lam)))))


def window(lam, d):
    count = [0] * len(lam)
    v = []
    for k in d:
        v.append(sum(lam[:k]) + count[k])
        count[k] += 1
    return tuple(v)


def sign_witness(lam, d):
    m = sum(lam)
    u = columns(lam)
    v = window(lam, d)
    ids = rowids(lam)
    shifts = [0] * len(lam)
    vi = inv(v)
    for k in reversed(range(len(lam) - 1)):
        first = sum(lam[:k])
        second = first + lam[k]
        bad = any(vi[first + h] > vi[second + h] for h in range(lam[k + 1]))
        shifts[k] = shifts[k + 1] + int(bad)
    tv = tuple(h + m * shifts[ids[h]] for h in v)
    y = compose(inv(u), tv)
    p = longest(transpose(lam))
    w = compose(p, y)
    need(length(w) == length(p) + length(y), "not column-dominant")
    g = canonical(lam, tuple(h * z for h, z in zip(lam, shifts)))
    return w, g


class Lab:
    def __init__(self, lam):
        self.lam = lam
        self.m = sum(lam)
        self.states = dirs(lam)
        self.index = {d: i for i, d in enumerate(self.states)}
        self.a = sum(j * h for j, h in enumerate(lam))
        self.u = self.index[tuple(rowids(lam)[i] for i in columns(lam))]
        self.zero = (0,) * len(lam)

    @lru_cache(None)
    def transitions(self, i, s):
        d = self.states[i]
        m = self.m
        if s == m:
            e = d[1:] + d[:1]
            return ((self.index[e], 0, 1, d[0], -1),)
        left, right = (s - 1, s) if s else (m - 1, 0)
        a, b = d[left], d[right]
        if a == b:
            return ((i, -1, -1, -1, -1),)
        e = list(d)
        e[left], e[right] = e[right], e[left]
        j = self.index[tuple(e)]
        plus, minus = (-1, -1) if s else (b, a)
        cross = ((j, 0, 1, plus, minus),)
        if a < b:
            return cross + ((i, 1, 1, -1, -1), (i, -1, -1, -1, -1))
        return cross

    def row(self, i, word, top=False):
        # Base encodes bounded exponents; the extra digit lookup at -1 is zero.
        width = len(word)
        base = 2 * width + 3
        powers = tuple(base ** k for k in range(len(self.lam))) + (0,)
        offset = width * sum(powers)
        data = {(i, 0, 0): 1}
        for s in word:
            new = {}
            for (j, q, g), c in data.items():
                for dest, dq, z, plus, minus in self.transitions(j, s):
                    key = (dest, q + dq, g + powers[plus] - powers[minus])
                    new[key] = new.get(key, 0) + c * z
            data = {k: c for k, c in new.items() if c}
        out = {}
        for (j, q, g), c in data.items():
            if top and q != self.a:
                need(q <= self.a, "balanced degree exceeded")
                continue
            t = g + offset
            wt = tuple((t // p) % base - width for p in powers[:-1])
            key = (j, q, canonical(self.lam, wt))
            out[key] = out.get(key, 0) + c
        return {k: c for k, c in out.items() if c}

    def matrix(self, word, top=False):
        return {(i,) + k: c for i in range(len(self.states)) for k, c in self.row(i, word, top).items()}


def parse(s):
    return tuple(map(int, s))


def test_example():
    l = Lab((2, 2))
    ids = rowids(l.lam)
    order = [l.index[tuple(ids[i] for i in elt(4, parse(s)))] for s in ('2', '', '21', '23', '213', '2132')]
    # Explicit generator arrays as crossing partner (1-based), diagonal flag per row.
    partners = ((3, 0, 1, 5, 4, 0), (2, 1, 0, 0, 6, 5), (4, 0, 5, 1, 3, 0), (6, 5, 0, 0, 2, 1))
    folds = ((1, 4), (2, 5), (1, 3), (5, 6))
    published = {}
    for idx, s in enumerate((1, 2, 3, 0)):
        want = {}
        for r, j in enumerate(partners[idx], 1):
            i = order[r - 1]
            if j:
                gamma = ((1, -1) if r in (1, 2) else (-1, 1)) if s == 0 else l.zero
                want[i, order[j - 1], 0, canonical(l.lam, gamma)] = 1
            if not j or r in folds[idx]:
                want[i, i, -1, l.zero] = -1
            if r in folds[idx]:
                want[i, i, 1, l.zero] = 1
        published[s] = [(i, j, q, c) for (i, j, q, g), c in want.items()]
        need(l.matrix((s,)) == want, "published generator")
    sig = (5, 4, 2, 6, 1, 3)
    sigmat = {}
    for r, j in enumerate(sig, 1):
        g = (1, 0) if r in (1, 2, 4) else (0, 1)
        sigmat[order[r - 1], order[j - 1], 0, g] = 1
    need(l.matrix((4,)) == sigmat, "published rotation")
    published[4] = [(i, j, q, c) for (i, j, q, g), c in sigmat.items()]
    # Independently multiply the printed matrices at z1=z2=1. No path recurrence.
    acc = {(i, i, 0): 1 for i in range(6)}
    for s in parse("201320132044"):
        nxt = {}
        for (i, j, u), b in acc.items():
            for v, k, q, c in published[s]:
                if v == j:
                    key = i, k, u + q
                    nxt[key] = nxt.get(key, 0) + b * c
        acc = {key: b for key, b in nxt.items() if b}
    need({(i, j): b for (i, j, q), b in acc.items() if q == 2} == {(order[4], order[4]): 5}, "index erratum")
    diagonal = ('13', '2132', '3203', '1201', '02', '0130')
    upper = ('132', '1304', '1324', '134', '13244', '21304', '21324', '2134', '213244',
             '3201', '320', '32014', '120', '12014', '2014')
    weights = (0, 0, -1, -1, -1, -2)
    for r, s in enumerate(diagonal):
        need(l.matrix(parse(s), True) == {(order[r], order[r], 2, (0, 0)): 1}, "published Duflo")
    for (r, j), s in zip(itertools.combinations(range(6), 2), upper):
        g = canonical(l.lam, (weights[r] - weights[j], 0))
        need(l.matrix(parse(s), True) == {(order[r], order[j], 2, g): 1}, "published transition")
        w = inv(elt(4, parse(s)))
        g = canonical(l.lam, (weights[j] - weights[r], 0))
        need(l.matrix(red(w), True) == {(order[j], order[r], 2, g): 1}, "inverse transition")
    want = {}
    for g in ((5, 1), (1, 5), (2, 0), (0, 2), (1, 1)):
        want[order[4], order[4], 2, canonical(l.lam, g)] = 1
    need(l.matrix(parse('201320132044'), True) == want, "published Schur example")
    hard = Lab((2, 1, 1, 1))
    ii = hard.index[rowids(hard.lam)]
    got = hard.row(ii, parse('434234123'))
    diag = {q: v for (j, q, g), v in got.items() if j == ii}
    need(diag == {1: -1, -1: 2, -5: -3, -7: 3, -9: -1}, "Remark 4.9 cancellation")


def find_duflos(lab):
    m = lab.m
    s = [act(origin(m), j) for j in range(m + 1)]
    raw = {longest(shape) for shape in set(itertools.permutations(transpose(lab.lam)))}
    todo = deque(sorted(raw))
    seen = set()
    known = {}
    while todo and len(known) < len(lab.states):
        w = norm(todo.popleft())
        if w in seen:
            continue
        seen.add(w)
        need(norm(compose(w, w)) == origin(m), "not an involution")
        word = red(w)
        top = lab.matrix(word, True)
        if len(top) != 1:
            continue
        key, c = next(iter(top.items()))
        i, j, q, g = key
        if i != j or c != 1 or g != lab.zero:
            continue
        need(i not in known or known[i] == w, "duplicate basis idempotent")
        known[i] = w
        for h in s:
            v = norm(compose(compose(h, w), inv(h)))
            if v not in seen:
                todo.append(v)
    return known, len(seen)


def signs(lab, duf):
    m = lab.m
    n = len(lab.states)
    gens = [act(origin(m), s) for s in range(m + 1)]
    pos = {}
    for i in range(n):
        found = {}
        seen = set()
        todo = deque([duf[i]])
        while todo and len(found) < n:
            w = norm(todo.popleft())
            if w in seen:
                continue
            seen.add(w)
            row = lab.row(i, red(w), True)
            if len(row) != 1:
                continue
            (j, q, g), c = next(iter(row.items()))
            if j in found:
                continue
            need(c == 1, "negative or nonunit transition")
            found[j] = w
            pos[i, j] = (w, g)
            for h in gens:
                todo.append(compose(w, h))
        # Different translations of a representative need not give the same search frontier.
    return pos


def lab_suite():
    shapes = tuple(partitions(3)) + tuple(partitions(4))
    shapes += ((3, 2), (2, 2, 1), (3, 1, 1), (4, 2), (5, 1), (3, 2, 1))
    for lam in shapes:
        l = Lab(lam)
        n = len(l.states)
        ds, inspected = find_duflos(l)
        need(len(ds) == n, "missing Duflo")
        for j, d in enumerate(l.states):
            w, g = sign_witness(lam, d)
            row = l.row(l.u, red(w), True)
            need(row.get((j, l.a, g)) == 1, "exposed monomial")
            need(all(z > 0 and t == j for (t, q, b), z in row.items()), "wrong Schur sign")
        pos = signs(l, ds)
        need(len(pos) == n * n, "missing ordered pairs")
        evidence = hashlib.sha256()
        for (i, j), (w, g) in sorted(pos.items()):
            word = red(w)
            expected = {(i, j, l.a, g): 1}
            need(l.matrix(word, True) == expected, "full transition matrix")
            evidence.update(repr((i, j, w, g)).encode("ascii") + b"\n")
        print(lam, n, inspected, len(pos), evidence.hexdigest(), flush=True)


def small():
    w = (2, 1, 5, 3, 4)
    need(elt(5, (0, 2, 4, 5)) == w, "affine action")
    need(inv(w) == (-3, 1, 0, 3, 4), "window inverse")
    need(compose(w, inv(w)) == origin(5), "inverse composition")
    need(length(w) == 3, "window length")
    need(norm(tuple(x + 10 for x in w)) == w, "quotient by central translation")
    need(norm(elt(5, red(w))) == w, "window reduction")
    need(tuple(partitions(3)) == ((3,), (2, 1), (1, 1, 1)), "partitions")
    l = Lab((3, 2, 1))
    d = l.states[-1]
    need(transpose(l.lam) == (3, 2, 1), "column heights")
    need(columns(l.lam) == (0, 3, 5, 1, 4, 2), "column reading")
    need(window(l.lam, d) == (5, 3, 4, 0, 1, 2), "minimal representative")
    need(l.u == 22 and l.a == 4, "distinguished anchor")
    target, g = sign_witness(l.lam, d)
    need(target == (0, 7, 9, 14, 16, 17) and g == (0, -2, -2), "exposed endpoint")
    need(l.row(l.u, red(target), True).get((59, 4, g)) == 1, "exposed coefficient")
    need(canonical((2, 2), (1, 1)) == (1, 1), "nonzero torsion")
    need(canonical((2, 2), (2, 2)) == (0, 0), "torsion order")
    test_example()


# Each pair changes one mathematical line in a physical copy of this source.
EDITS = (
    ('return tuple(range(m))', 'return tuple(range(1, m + 1))'),
    ('w[1:] + (w[0] + m,)', 'w[1:] + (w[0] - m,)'),
    ('w[-1] - m, w[0] + m', 'w[-1] + m, w[0] - m'),
    ('= w[s], w[s - 1]', '= w[s - 1], w[s]'),
    ('abs((b - a) // m)', 'abs((a - b) // m)'),
    ('tuple(reversed(tail))', 'tuple(tail)'),
    ('x[a % m] + m * (a // m)', 'x[a % m] - m * (a // m)'),
    ('(sum(w) - sum(origin(m))) // (m * m)', '(sum(w) - sum(origin(m))) // m'),
    ('i - m * (t // m)', 'i + m * (t // m)'),
    ('yield (h,) + tail', 'yield tail + (h,)'),
    ('sum(h > j for h in lam)', 'sum(h >= j for h in lam)'),
    ('for k, h in enumerate(lam) for _ in range(h)', 'for k, h in enumerate(lam) for _ in range(h - 1)'),
    ('enumerate(lam) if j < h', 'enumerate(lam) if j <= h'),
    ('for j in reversed(range(h))', 'for j in range(h)'),
    ('q = g[0] // lam[0]', 'q = g[0] % lam[0]'),
    ('t - q * h for h, t', 't + q * h for h, t'),
    ('sum(lam[:k]) + count[k]', 'sum(lam[:k]) - count[k]'),
    ('shifts[k + 1] + int(bad)', 'shifts[k + 1] - int(bad)'),
    ('h + m * shifts[ids[h]]', 'h - m * shifts[ids[h]]'),
    ('y = compose(inv(u), tv)', 'y = compose(tv, inv(u))'),
    ('w = compose(p, y)', 'w = compose(y, p)'),
    ('tuple(h * z for h, z in zip(lam, shifts))', 'tuple(z for h, z in zip(lam, shifts))'),
    ('sum(j * h for j, h in enumerate(lam))', 'sum((j + 1) * h for j, h in enumerate(lam))'),
    ('e = d[1:] + d[:1]', 'e = d[-1:] + d[:-1]'),
    ('0, 1, d[0], -1', '0, 1, d[-1], -1'),
    ('(m - 1, 0)', '(0, m - 1)'),
    ('i, -1, -1, -1, -1),)', 'i, -1, 1, -1, -1),)'),
    ('if s else (b, a)', 'if s else (a, b)'),
    ('cross = ((j, 0, 1, plus, minus),)', 'cross = ((j, 0, -1, plus, minus),)'),
    ('if a < b:', 'if a > b:'),
    ('((i, 1, 1, -1, -1), (i, -1, -1, -1, -1))', '((i, 1, -1, -1, -1), (i, -1, -1, -1, -1))'),
    ('offset = width * sum(powers)', 'offset = (width + 1) * sum(powers)'),
    ('g + powers[plus] - powers[minus]', 'g - powers[plus] + powers[minus]'),
    ('new.get(key, 0) + c * z', 'new.get(key, 0) - c * z'),
    ('(t // p) % base - width', '(t // p) % base + width'),
    ('if top and q != self.a:', 'if top and q == self.a:'),
)


def mutations():
    src = Path(__file__).read_bytes().decode("ascii")
    code, test = src.split("# Each pair changes", 1)
    flags = (["-B"] if sys.dont_write_bytecode else []) + (["-S"] if sys.flags.no_site else [])
    flags += ["-O"] * sys.flags.optimize
    mode = str((sys.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize))
    with tempfile.TemporaryDirectory() as folder:
        for k, (old, new) in enumerate(EDITS):
            lines = [i for i, line in enumerate(code.splitlines(True)) if old in line]
            need(len(lines) == 1, "nonunique mutation " + str(k))
            changed = code.replace(old, new, 1) + "# Each pair changes" + test
            need(sum(a != b for a, b in zip(src.splitlines(), changed.splitlines())) == 1, "not one line")
            path = os.path.join(folder, "variant_" + str(k) + ".py")
            Path(path).write_bytes(changed.encode("ascii"))
            args = [sys.executable] + flags + [path, "--mutant", mode]
            proc = subprocess.run(args, capture_output=True, timeout=20)
            need(proc.returncode == 41 and proc.stdout == b"DETECTED\n", "mutation escaped " + str(k))
    print("physical mathematical single-line mutants killed: %d/%d" % (len(EDITS), len(EDITS)))


if __name__ == "__main__":
    if sys.argv[1:2] == ["--mutant"]:
        need(str((sys.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)) == sys.argv[2], "mode")
        try:
            small()
        except (ValueError, KeyError, IndexError):
            print("DETECTED")
            sys.exit(41)
    else:
        small()
        mutations()
        if sys.argv[1:] != ["--quick"]:
            lab_suite()
