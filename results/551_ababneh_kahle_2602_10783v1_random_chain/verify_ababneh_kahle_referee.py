import ast
import itertools
import math
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding='utf-8', newline='\n')
sys.stderr.reconfigure(encoding='utf-8', newline='\n')


class Disagreement(Exception):
    pass


def need(ok, name):
    if not ok:
        raise Disagreement(name)


def possible(a):
    partial = [()]
    for left, right in zip(a, a[1:]):
        partial = [r + (v,) for r in partial
                   for v in range(1 + min(right, left - (r[-1] if r else 0)))]
    return partial


def deficits(a, r):
    v = (0,) + r + (0,)
    return tuple(x - u - w for x, u, w in zip(a, v, v[1:]))  # MUT01


def sq(v):
    return sum(x * x for x in v)  # MUT02


def flags_dimension(a, r):
    # At each vertex choose the image, then the kernel containing it.
    v = (0,) + r + (0,)
    flags = sum(w * (x - w) + (x - u - w) * u for x, u, w in zip(a, v, v[1:]))  # MUT03
    return flags + sum(t ** 2 for t in r)  # MUT04


def printed_dimension(a, r):
    prev = (0,) + r
    return sum(t * (a[i] + a[i + 1] - prev[i] - t) for i, t in enumerate(r))  # MUT05


def all_covers(a):
    # Enumerate binary subsets, independent of the two-state recursion.
    return min(sum(x * bit for x, bit in zip(a, v))
               for v in itertools.product(range(2), repeat=len(a))
               if all(left or right for left, right in zip(v, v[1:])))


def cover(a):
    no, yes = 0, a[0]  # MUT06
    for x in a[1:]:
        no, yes = yes, x + min(no, yes)  # MUT07
    return min(no, yes)  # MUT08


def hall(a, start, runs):
    shore = tuple(range(start, len(a), 2))
    if runs:
        family = (shore[i:j] for i in range(len(shore)) for j in range(i + 1, len(shore) + 1))
    else:
        family = (s for k in range(1, len(shore) + 1) for s in itertools.combinations(shore, k))
    for s in family:
        nbr = {v for u in s for v in (u - 1, u + 1) if 0 <= v < len(a)}  # MUT09
        if sum(a[u] for u in s) > sum(a[v] for v in nbr):  # MUT10
            return False
    return True


def local_data(a):
    frame = (0,) + a + (0,)
    test = tuple(x <= u + v for u, x, v in zip(frame, frame[1:], frame[2:]))  # MUT11
    return all(test), all(test[1:-1])


def changes(a, r):
    b = deficits(a, r)
    for i in range(len(r)):
        for first in (-1, 1):
            sign = first
            for j in range(i, len(r)):
                if sign < 0 and r[j] == 0:  # MUT12
                    break
                if (first < 0 or b[i] > 0) and (sign < 0 or b[j + 1] > 0):  # MUT13
                    delta = 2 - 2 * (first * b[i] + sign * b[j + 1])  # MUT14
                    yield i, j, first, delta
                sign = -sign  # MUT15


def stepcounts(groups, level):
    return [max(0, min(k, (level - lo) // 2 + 1)) for lo, k in groups]  # MUT16


def split(groups, q, reverse=False):
    # Take q entries in sorted order. Last group is this vertex's fresh quadratic cost.
    need(0 <= q <= sum(k for v, k in groups), 'split domain')
    if q == 0:
        return [0] * len(groups)
    nonempty = [(v, k) for v, k in groups if k]
    bot = min(v for v, k in nonempty)
    top = max(v + 2 * (k - 1) for v, k in nonempty)
    while bot < top:
        mid = (bot + top) // 2
        if sum(stepcounts(groups, mid)) < q:  # MUT17
            bot = mid + 1
        else:
            top = mid
    used = stepcounts(groups, bot - 1)  # MUT18
    available = stepcounts(groups, bot)
    rest = q - sum(used)
    need(0 < rest <= sum(available) - sum(used), 'threshold ties')
    order = range(len(used) - 1, -1, -1) if reverse else range(len(used))
    for j in order:
        add = min(rest, available[j] - used[j])  # MUT19
        used[j] += add
        rest -= add
    need(rest == 0 and sum(used) == q, 'prefix cardinality')
    need(all(n <= v for n, v in zip(used, available)), 'prefix membership')
    return used


def packed(a):
    hist = []
    old = []
    base = 0
    for x in a:
        groups = old + [(1, x)]  # MUT20
        hist.append(groups)
        counts = split(groups, x)
        base += sum(z * (v + z - 1) for (v, k), z in zip(groups, counts))  # MUT21
        old = [(-v - 2 * (z - 1), z) for (v, k), z in zip(groups, counts) if z]  # MUT22
    return base, hist


def solutions(a, hist):
    def trace(i, q, trail):
        if i < 0:
            need(q == 0, 'left terminal')
            yield trail
            return
        y = a[i] - q  # MUT23
        g = hist[i]
        choices = set()
        for rev in (False, True):  # MUT24
            pick = split(g, y, rev)
            p = sum(pick[:-1])  # MUT25
            choices.add(p)
        for p in sorted(choices):
            yield from trace(i - 1, p, ((p,) + trail) if i else trail)
    return set(trace(len(a) - 1, 0, ()))


def integer_rank(rows):
    # Fraction-free row elimination over Q using primitive integer rows.
    pivots = {}
    for seq in rows:
        row = list(seq)
        for j in sorted(pivots):
            if row[j]:
                pivot = pivots[j]
                x, y = row[j], pivot[j]
                row = [y * s - x * t for s, t in zip(row, pivot)]  # MUT26
                g = math.gcd(*row) if row else 1
                if g > 1:
                    row = [s // g for s in row]
        for j, x in enumerate(row):
            if x:
                pivots[j] = row
                break
    return len(pivots)  # MUT27


def tangents(a, r, orbit_expected, b):
    # Coordinates for the maps d_i and the independent infinitesimal basis changes X_i.
    entries = [(i, u, v) for i in range(1, len(a)) for u in range(a[i - 1]) for v in range(a[i])]
    variables = [(i, u, v) for i, x in enumerate(a) for u in range(x) for v in range(x)]
    d = {(i, t, a[i] - rank + t) for i, rank in enumerate(r, 1) for t in range(rank)}  # MUT28
    for i in range(2, len(a)):
        for u in range(a[i - 2]):
            for v in range(a[i]):
                z = sum(((i - 1, u, h) in d) * ((i, h, v) in d) for h in range(a[i - 1]))
                need(z == 0, 'chain identity')
    # Column of derivative d_i -> X_(i-1) d_i - d_i X_i.
    orbit = []
    for j, s, t in variables:
        col = []
        for i, u, v in entries:
            plus = (j == i - 1 and s == u and (i, t, v) in d)  # MUT29
            minus = (j == i and t == v and (i, u, s) in d)
            col.append(int(plus) - int(minus))
        orbit.append(col)
    dim = integer_rank(orbit)
    need(dim == orbit_expected, 'orbit tangent')
    constraints = []
    for j in range(2, len(a)):
        for s in range(a[j - 2]):
            for t in range(a[j]):
                row = []
                for i, u, v in entries:
                    x = (i == j and v == t and (j - 1, s, u) in d)  # MUT30
                    y = (i == j - 1 and u == s and (j, v, t) in d)
                    row.append(int(x) + int(y))
                constraints.append(row)
    cod = integer_rank(constraints)
    jac = len(entries) - cod  # MUT31
    normal = sum(x * y for x, y in zip(b, b[1:]))  # MUT32
    need(jac == dim + normal, 'Jacobian vs orbit')
    return len(entries), cod, jac, dim


def one(a, heavy, tangent=False):
    ranks = possible(a)
    bdict = {r: deficits(a, r) for r in ranks}
    dims = {r: flags_dimension(a, r) for r in ranks}
    high = max(dims.values())
    top = {r for r in ranks if dims[r] == high}
    flow = max(sum(r) for r in ranks)
    m = cover(a)
    need(all_covers(a) == m == flow, 'cover dual')
    e, o = sum(a[::2]), sum(a[1::2])
    eq = flow == min(e, o)
    for par, cap in enumerate((e, o)):
        need(hall(a, par, True) == hall(a, par, False) == (flow == cap), 'weighted Hall')
    full, inner = local_data(a)
    baseline = [a[i] <= sum(a[j] for j in range(len(a)) if abs(i - j) == 1) for i in range(len(a))]
    need((full, inner) == (all(baseline), all(baseline[1:-1])), 'local neighbors')
    if full and len(a) <= 7 or len(a) <= 3:
        need(eq, 'sharp lower lengths')
    en, hist = packed(a)
    need(en == sq(a) - 2 * high and solutions(a, hist) == top, 'packed energy and all traces')
    for r, b in bdict.items():
        need(min(b) >= 0 and 2 * dims[r] == sq(a) - sq(b), 'square dimension')
        need(dims[r] == printed_dimension(a, r), 'classical dimension')
        if r in top:
            need(sum(b[::2]) == e - m and sum(b[1::2]) == o - m, 'parity totals')
        if heavy:
            costs = []
            for i, j, sign, delta in changes(a, r):
                nxt = list(r)
                for k in range(i, j + 1):
                    nxt[k] += sign
                    sign = -sign
                t = tuple(nxt)
                need(t in dims and delta == 2 * (dims[r] - dims[t]), 'signed change')
                costs.append(delta)
            need((r in top) == all(v >= 0 for v in costs), 'exchange sufficiency')
            if r in top:
                need((len(top) == 1) == (0 not in costs), 'exchange uniqueness')
        if tangent:
            tangents(a, r, dims[r], b)
    return len(ranks), len(top), not eq, full, inner


def probes():
    a = (1, 1, 2, 1, 1, 2, 1, 1)
    s = (2, 1, 1, 2)
    for v in (a, s, (0,), (2,), (1, 2), (2, 2, 2), (2, 3, 1, 3), (1, 0, 1), (3, 3, 2, 3, 3)):
        one(v, True, True)
    need(one(s, True)[1:5] == (1, True, False, True), 'interior-only example')
    expected = {(1-u, u, 1, 0, 1, v, 1-v) for u in range(2) for v in range(2)}
    energy, hist = packed(a)
    need(energy == 2 and solutions(a, hist) == expected, 'four strata')
    for r in expected:
        need(tangents(a, r, 6, deficits(a, r)) == (11, 5, 6, 6), 'sharp tangent')
    for k in (2, 3, 2 ** 210 + 1, 2 ** 210):
        v = tuple(x * k for x in a)
        lo = k // 2  # MUT33
        hi = k - lo  # MUT34
        choices = {(k-x, x, k, 0, k, y, k-y) for x in (lo, hi) for y in (lo, hi)}
        e, hist = packed(v)
        need(e == 2 * (lo * lo + hi * hi) and solutions(v, hist) == choices, 'scaled witnesses')


def census():
    vectors = strata = matrices = flips = 0
    per_size = []
    for size in range(1, 9):
        fail_full = fail_inner = ok_full = 0
        for a in itertools.product(range(3), repeat=size):
            heavy = size <= 5
            tangent = size <= 4
            count, tops, bad, full, inner = one(a, heavy, tangent)
            vectors += 1
            strata += count
            matrices += count if tangent else 0
            flips += count if heavy else 0
            fail_full += int(full and bad)
            fail_inner += int(inner and bad)
            ok_full += int(full)
        per_size.append((size - 1, ok_full, fail_full, fail_inner))
    return vectors, strata, matrices, flips, per_size


EDITS = [
    ('x - u - w', 'x - u + w'),
    ('x * x', 'x + x'),
    ('(x - u - w) * u', '(x - u) * u'),
    ('t ** 2', 't'),
    ('- prev[i] - t', '+ prev[i] - t'),
    ('0, a[0]', 'a[0], 0'),
    ('x + min(no, yes)', 'x + max(no, yes)'),
    ('min(no, yes)', 'max(no, yes)'),
    ('(u - 1, u + 1)', '(u - 1, u - 1)'),
    (' > sum(', ' >= sum('),
    ('x <= u + v', 'x < u + v'),
    ('sign < 0 and r[j] == 0', 'sign < 0 and r[j] <= 1'),
    ('b[j + 1] > 0', 'b[j + 1] >= 0'),
    ('2 - 2 *', '1 - 2 *'),
    ('sign = -sign', 'sign = sign'),
    ('// 2 + 1', '// 2'),
    ('< q:', '> q:'),
    ('groups, bot - 1', 'groups, bot'),
    ('available[j] - used[j]', 'available[j]'),
    ('[(1, x)]', '[(3, x)]'),
    ('v + z - 1', 'v + z'),
    ('-v - 2', '-v + 2'),
    ('a[i] - q', 'a[i] + q'),
    ('(False, True)', '(False,)'),
    ('pick[:-1]', 'pick[1:]'),
    ('y * s - x * t', 'y * s + x * t'),
    ('len(pivots)', 'len(pivots) + 1'),
    ('a[i] - rank + t', 't'),
    ('s == u', 's != u'),
    ('v == t', 'v != t'),
    ('len(entries) - cod', 'len(entries) + cod'),
    ('b[1:]', 'b[:-1]'),
    ('k // 2', '(k + 1) // 2 + 1'),
    ('k - lo', 'lo'),
]


def flags():
    return (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)


def source_rules(raw):
    need(raw.isascii() and b'\r' not in raw and raw.endswith(b'\n'), 'source bytes')
    need(not raw.startswith(b'#!') and max(map(len, raw.splitlines())) <= 115, 'source layout')
    nodes = list(ast.walk(ast.parse(raw)))
    need(not any(isinstance(x, (ast.Assert, ast.Div)) for x in nodes), 'source statements')
    for x in nodes:
        if isinstance(x, ast.Constant):
            need(isinstance(x.value, (int, str, bytes, type(None))), 'source literals')


def child():
    tag = ','.join(map(str, flags()))
    need(tag == sys.argv[2], 'child flags')
    print('modes ' + tag)
    try:
        need(integer_rank([[1, 1], [1, 0]]) == 2, 'independent two rows')
        probes()
    except Disagreement as err:
        print('math disagreement: ' + str(err))
        return 23
    print('control accepted')
    return 0


def mutants(raw):
    lines = raw.decode('ascii').splitlines(True)
    tag = ','.join(map(str, flags()))
    argv = [sys.executable, '-B', '-S'] + ['-O'] * flags()[2]
    prefix = ('modes ' + tag + '\n').encode('ascii')
    with tempfile.TemporaryDirectory(prefix='referee-math-') as folder:
        for k in range(len(EDITS) + 1):
            copy = lines[:]
            if k:
                marker = '# MUT%02d' % k
                at = [j for j, line in enumerate(copy) if line.rstrip().endswith(marker)]
                need(len(at) == 1, 'unique mutation line')
                j = at[0]
                x, y = EDITS[k - 1]
                need(copy[j].count(x) == 1, 'unique expression')
                copy[j] = copy[j].replace(x, y)
                need(sum(s != t for s, t in zip(lines, copy)) == 1, 'single line write')
            path = Path(folder, 'variant_%02d.py' % k)
            data = ''.join(copy).encode('ascii')
            path.write_bytes(data)
            need(path.read_bytes() == data, 'physical readback')
            res = subprocess.run(argv + [str(path), 'child', tag], capture_output=True, timeout=45)
            if k:
                good = res.returncode == 23 and res.stdout.startswith(prefix + b'math disagreement: ')
            else:
                good = res.returncode == 0 and res.stdout == prefix + b'control accepted\n'
            if not good or res.stderr:
                raise RuntimeError((k, res.returncode, res.stdout, res.stderr))
    return len(EDITS)


def main():
    need(sys.implementation.name == 'cpython' and sys.version_info[:2] == (3, 9), 'runtime')
    need(flags()[:2] == (1, 1) and flags()[2] in (0, 1), 'launch with required modes')
    if len(sys.argv) > 1 and sys.argv[1] == 'child':
        return child()
    raw = Path(__file__).read_bytes()
    source_rules(raw)
    probes()
    total = mutants(raw)
    counts = census()
    print('n, fully local tested, fully local failures, interior-only failures:')
    for row in counts[-1]:
        print(*row)
    print('vectors=%d strata=%d matrix-strata=%d exchange-strata=%d' % counts[:4])
    print('sharp n=7: four top orbits; ambient=11 Jacobian-rank=5 tangent=orbit=6')
    print('physical one-line mutants killed=%d; separate pristine child accepted' % total)
    return 0


if __name__ == '__main__':
    sys.exit(main())
