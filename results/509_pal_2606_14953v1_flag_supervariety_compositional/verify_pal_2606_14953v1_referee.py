"""Standalone finite audit. With no arguments, includes real on-disk mutation trials."""
import ast
import itertools as it
import math
import subprocess
import sys
import tempfile
from functools import lru_cache
from pathlib import Path


def need(value, name):
    if not value:
        raise ValueError(name)


@lru_cache(None)
def support(path, s, k):
    best = 0
    for ii in it.combinations_with_replacement(range(len(path)), k):
        score = sum((1 if (s + j) % 2 == 0 else -1) * path[i] for j, i in enumerate(reversed(ii)))
        best = max(best, score)
    return best


def profiles(layers, depth):
    dims = [sum(z[s] for z in layers) for s in (0, 1)]
    path = [0]
    for a, b in layers:
        path.append(path[-1] + a - b)
    return [[dims[s] - support(tuple(path), s, k) for k in range(depth + 1)] for s in (0, 1)]


def peel(layers, depth):
    base = sum(min(z) for z in layers)
    rr = [[base] * (depth + 1) for _ in range(2)]
    for x, y in reversed(layers):
        col = int(x < y)
        size = abs(x - y)
        old = [z[:] for z in rr]
        rr[col][0] += size
        for k in range(1, depth + 1):
            s = (col - k) % 2
            rr[s][k] = min(old[s][k] + size, old[s][k - 1])
    return rr


def compositions():
    rows = [(0, 1), (1, 0), (1, 1), (2, 0), (0, 2), (2, 1), (1, 2)]
    count = 0
    for length in range(1, 5):
        for layers in it.product(rows, repeat=length):
            height = length + 2
            r = profiles(layers, height)
            need(r == peel(layers, height), 'bottom and alternating supports')
            regular = sum(min(z) for z in layers)
            need(all(row[length:] == [regular] * 3 for row in r), 'constant tail')
            count += 1
    return count


# An exhaustive finite-field audit independent of the two recurrences.
# Subspaces are actual element sets; inclusion and incidence are tested literally.
def spaces(n):
    whole = tuple(range(1 << n))
    return [set(t) for k in range(1, len(whole) + 1) for t in it.combinations(whole, k)
            if 0 in t and all((a ^ b) in t for a in t for b in t)]


def binary_map(cols, n):
    result = []
    for v in range(1 << n):
        w = 0
        for i, target in enumerate(cols):
            if v & (1 << i):
                w ^= target
        result.append(w)
    return result


def incidence(maps, dims, layers, choices):
    reachable = [(set([0]), set([0]))]
    level = [0, 0]
    for layer in layers:
        level = [level[s] + layer[s] for s in (0, 1)]
        cand = [[u for u in choices[s] if len(u) == 1 << level[s]] for s in (0, 1)]
        next_level = []
        for u, v in it.product(*cand):
            if not all(maps[0][i] in v for i in u) or not all(maps[1][j] in u for j in v):
                continue
            if any(a <= u and b <= v for a, b in reachable):
                next_level.append((u, v))
        reachable = next_level
    return bool(reachable)


def finite_flags():
    counter = [0, 0, 0]
    for n0, n1 in it.product(range(3), repeat=2):
        dims = (n0, n1)
        choices = [spaces(n) for n in dims]
        flags = []
        for base in range(min(dims) + 1):
            word = (0,) * (n0 - base) + (1,) * (n1 - base)
            for letters in sorted(set(it.permutations(word))):
                layers = [(1 - c, c) for c in letters] + [(base, base)]
                flags.append((layers, peel(layers, 5), [[0] * 6 for _ in dims], []))
        for a, b in it.product(it.product(range(1 << n1), repeat=n0), it.product(range(1 << n0), repeat=n1)):
            maps = [binary_map(a, n0), binary_map(b, n1)]
            ranks = []
            for s in (0, 1):
                image = set(range(1 << dims[s]))
                row = [dims[s]]
                for k in range(5):
                    image = {maps[(s + k) % 2][i] for i in image}
                    row.append(len(image).bit_length() - 1)
                ranks.append(row)
            for layers, bounds, maxima, attained in flags:
                actual = incidence(maps, dims, layers, choices)
                predicted = all(x <= y for r, bnd in zip(ranks, bounds) for x, y in zip(r, bnd))
                need(predicted == actual, 'explicit incidence equivalence')
                counter[0] += 1
                if actual:
                    counter[1] += 1
                    for s in (0, 1):
                        maxima[s] = list(map(max, maxima[s], ranks[s]))
                    if ranks == bounds:
                        attained.append(1)
                        counter[2] += 1
        for layers, bounds, maxima, attained in flags:
            need(bounds == maxima and attained, 'finite simultaneous sharp ranks')
    return tuple(counter)


# Rational rank by exact integral row operations; matrices are stored by columns.
def rank(columns):
    if not columns:
        return 0
    rows = [list(line) for line in zip(*columns)]
    pivot = 0
    for j in range(len(columns)):
        q = next((q for q in range(pivot, len(rows)) if rows[q][j]), None)
        if q is None:
            continue
        rows[pivot], rows[q] = rows[q], rows[pivot]
        p = rows[pivot][j]
        for q in range(pivot + 1, len(rows)):
            x = rows[q][j]
            if x:
                v = [p * u - x * y for u, y in zip(rows[q], rows[pivot])]
                h = math.gcd(*v) or 1
                rows[q] = [u // h for u in v]
        pivot += 1
    return pivot


def unit(n, i):
    return [int(j == i) for j in range(n)]


def matrows(f, g, depth):
    result = []
    for s in (0, 1):
        cols = [unit(len((f, g)[s]), i) for i in range(len((f, g)[s]))]
        row = [rank(cols)]
        for k in range(depth):
            table = (f, g)[(s + k) % 2]
            cols = [[sum(x * y for x, y in zip(v, w)) for w in zip(*table)] for v in cols]
            row.append(rank(cols))
        result.append(row)
    return result


def witness(c, extra):
    a, d = 4, 2
    n = a + c
    b = a + c - d
    layers = [(a, 0), (0, b), (c, 0), (0, d)] + [(1, 1)] * extra
    xs = [0]
    for x, y in layers:
        xs.append(xs[-1] + x - y)
    need(xs == [0, 4, 2 - c, 2, 0] + [0] * extra, 'affine inputs')
    bounds = profiles(layers, 6)
    true = [[n, c, min(a, c), 0, 0, 0, 0], [n, a + d, d, d, 0, 0, 0]]
    need(bounds == [[x + extra for x in v] for v in true], 'four-run caps')
    total = n + extra
    f, g = [], []
    for i in range(total):
        left = i if i >= n or i < (4 if c == 3 else 5) else -1
        right = i if i >= n else i + 5 if c != 3 and i < 5 else -1
        f.append(unit(total, left))
        g.append(unit(total, right))
    rr = matrows(f, g, 6)
    pattern = [[4, 0, 0, 0, 0, 0], [0] * 6] if c == 3 else [[5, 5, 0, 0, 0, 0], [5, 0, 0, 0, 0, 0]]
    need(rr == [[total] + [x + extra for x in v] for v in pattern], 'actual matrix ranks')
    bad = [(s, k) for s in (0, 1) for k in range(1, 7) if rr[s][k] > bounds[s][k]]
    which = 1 if c == 3 else 2
    need(bad == [(0, which)], 'one violated cap')
    low = total - rr[0][which] + 1
    high = total - bounds[0][which]
    need(low == high, 'unique integral threshold')
    return high


def fork():
    for extra in (0, 1):
        y3, y6, y7 = [witness(c, extra) for c in (3, 6, 7)]
        at_three = y6 + (3 - 6) * (y7 - y6)
        need((y3, y6, y7, at_three) == (4, 6, 7, 3) and at_three < y3, 'affine contradiction')


def wall():
    vals = []
    for u, w in ((1, 3), (2, 2), (3, 1)):
        v = 6
        path = (0, u, u - v, u - v + w)
        need(sorted(range(4), key=lambda i: (-path[i], -i)) == [1, 0, 3, 2], 'one type chamber')
        row = profiles([(u, 0), (0, v), (w, 0)], 4)
        sharp = row[0][0] - row[0][2]
        vals.append(sharp)
        loose = min(w, v)
        implied = min(loose, row[1][1])
        need((sharp, implied, row[0][1]) == (max(u, w), row[0][2], loose), 'redundant middle rank')
        need(row[0][0] - loose == u, 'linear loose threshold')
    need(vals == [3, 2, 3] and vals[0] + vals[2] != 2 * vals[1], 'sharp kink')


def loose_three(layers):
    segments = []
    base = sum(min(a, b) for a, b in layers)
    for a, b in layers:
        c = int(b > a)
        size = abs(a - b)
        if segments and segments[-1][0] == c:
            segments[-1][1] += size
        else:
            segments.append([c, size])
    cap = [[base] * 4 for _ in range(2)]
    if len(segments) == 2:
        (a, u), (b, v) = segments
        cap[b][0] += min(u, v)
    if len(segments) == 3:
        (a, u), (b, v), (_, w) = segments
        cap[a][0] += min(v, w)
        cap[a][1] += min(v, w)
        cap[b][0] += min(u, v)
    return cap


def typecheck():
    def key(layers):
        path = [0]
        for a, b in layers:
            path.append(path[-1] + a - b)
        return tuple(sorted(range(len(path)), key=lambda i: (-path[i], -i)))

    def params(layers):
        cap = loose_three(layers)
        return [[sum(z[s] for z in layers) - n for n in cap[s]] for s in (0, 1)]

    samples = [z for z in it.product(range(3), repeat=2) if any(z)]
    count, seen = 0, {}
    for length in (1, 2, 3):
        for layers in it.product(samples, repeat=length):
            order = key(layers)
            other = seen.setdefault(order, layers)
            merged = [tuple(i + j for i, j in zip(x, y)) for x, y in zip(layers, other)]
            need(key(merged) == order, 'order cone')
            theta, theta1, theta2 = params(merged), params(layers), params(other)
            need(theta == [[i + j for i, j in zip(u, v)] for u, v in zip(theta1, theta2)], 'type additivity')
            cap = loose_three(layers)
            rr = profiles(layers, 4)
            for s in (0, 1):
                need(cap[s] == sorted(cap[s], reverse=True), 'weak cap admissibility')
                for k in range(4):
                    implied = min(cap[(s + j) % 2][k - j] for j in range(k + 1))
                    need(rr[s][k + 1] == implied, 'subword implications')
            count += 1
    return count, len(seen)


def kernel(exhaustive):
    need(rank([[1, 2], [2, 4]]) == 1 and rank([[2, 1], [3, 2]]) == 2, 'rational elimination')
    fork()
    wall()
    r = profiles([(2, 1), (0, 2), (3, 1)], 5)
    need(r == [[5, 4, 3, 2, 2, 2], [4, 3, 2, 2, 2, 2]], 'mixed blocks')
    need(peel([(2, 1), (0, 2), (3, 1)], 5) == r, 'mixed bottom peeling')
    if exhaustive:
        return compositions(), finite_flags(), typecheck()


def modifications():
    return [
        ('best = max(best, score)', 'best = min(best, score)'),
        ('(s + j) % 2 == 0', '(s + j) % 2 == 1'),
        ('enumerate(reversed(ii))', 'enumerate(ii)'),
        ('range(len(path)), k', 'range(len(path) - 1), k'),
        ('path[-1] + a - b', 'path[-1] - a + b'),
        ('dims[s] - support', 'dims[s] + support'),
        ('sum(min(z) for z in layers)', 'sum(max(z) for z in layers)'),
        ('in reversed(layers):', 'in layers:'),
        ('col = int(x < y)', 'col = int(x > y)'),
        ('size = abs(x - y)', 'size = abs(x - y) + 1'),
        ('rr[col][0] += size', 'rr[col][0] -= size'),
        ('s = (col - k) % 2', 's = (col - k + 1) % 2'),
        ('min(old[s][k] + size, old[s][k - 1])', 'max(old[s][k] + size, old[s][k - 1])'),
        ('old[s][k] + size, old[s][k - 1]', 'old[s][k] + size, old[s][k]'),
        ('p * u - x * y', 'p * u + x * y'),
        ('int(j == i)', 'int(j != i)'),
        ('(f, g)[(s + k) % 2]', '(g, f)[(s + k) % 2]'),
        ('a, d = 4, 2', 'a, d = 4, 3'),
        ('b = a + c - d', 'b = a + c + d'),
        ('(0, b), (c, 0)', '(c, 0), (0, b)'),
        ('[(1, 1)] * extra', '[(2, 1)] * extra'),
        ('(4 if c == 3 else 5)', '(3 if c == 3 else 5)'),
        ('i + 5 if c != 3', 'i + 4 if c != 3'),
        ('1 if c == 3 else 2', '2 if c == 3 else 1'),
        ('rr[0][which] + 1', 'rr[0][which] - 1'),
        ('(3 - 6) * (y7 - y6)', '(6 - 3) * (y7 - y6)'),
        ('u - v + w)', 'u + v + w)'),
        ('loose = min(w, v)', 'loose = max(w, v)'),
        ('implied = min(loose, row[1][1])', 'implied = max(loose, row[1][1])'),
        ('((1, 3), (2, 2), (3, 1))', '((1, 3), (2, 3), (3, 1))'),
    ]


def physical():
    raw = Path(__file__).read_bytes()
    need(raw.isascii() and b'\r' not in raw and raw.endswith(b'\n'), 'source encoding')
    need(max(map(len, raw.splitlines())) <= 115, 'source width')
    for node in ast.walk(ast.parse(raw)):
        need(not isinstance(node, (ast.Div, ast.Assert)), 'forbidden operation')
        need(not (isinstance(node, ast.Constant) and type(node.value).__name__ == 'float'), 'noninteger')
    before, marker, tail = raw.decode('ascii').partition('\ndef modifications():')
    flags = ['-B', '-S'] + ['-O'] * sys.flags.optimize
    mode = str(sys.flags.optimize)
    changed = set()
    with tempfile.TemporaryDirectory() as tmp:
        file = Path(tmp).joinpath('variant.py')
        for old, new in modifications():
            pos = before.find(old)
            need(pos >= 0, 'mutation needle')
            original = before[:pos] + before[pos:].replace(old, new, 1) + marker + tail
            code = original.encode('ascii')
            need(code not in changed, 'distinct mutation')
            need(sum(a != b for a, b in zip(raw.splitlines(), code.splitlines())) == 1, 'physical line')
            changed.add(code)
            file.write_bytes(code)
            run = subprocess.run([sys.executable] + flags + [str(file), 'child', mode], capture_output=True)
            need(run.returncode == 1 and not run.stderr and run.stdout.startswith(b'REJECT '), 'survived ' + old)
    return len(changed)


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding='utf-8', newline='\n')
    child = len(sys.argv) > 1
    if child and (sys.flags.optimize != int(sys.argv[2]) or not sys.flags.no_site or not sys.dont_write_bytecode):
        print('MODE ERROR')
        return 2
    try:
        results = kernel(not child)
        if not child:
            print('PASS mixed profiles=%s; incidence pairs/yes/simultaneous=%s; loose samples/types=%s' % results)
            print('PASS exact witnesses c=3,6,7; t=3,4; two-step wall; physical kills=%d' % physical())
    except ValueError as error:
        print('REJECT', error)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
