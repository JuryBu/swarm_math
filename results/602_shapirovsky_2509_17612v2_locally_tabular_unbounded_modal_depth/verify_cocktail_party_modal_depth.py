"""Finite Kripke semantics, independent private-colour elimination and mutation replay."""
import itertools
from pathlib import Path
import subprocess
import sys
import tempfile


def ck(test):
    if not test:
        raise ValueError("mathematical check failed")


def bitset(indices):
    val = 0
    for i in indices:
        val |= 1 << i  # m01
    return val


def parts(rows):
    groups = []
    cols = []
    for i, row in enumerate(rows):
        for a in row:
            groups.append(i)
            cols.append(a)
    return tuple(groups), tuple(cols)


def frame(groups):
    return [bitset(j for j, b in enumerate(groups) if a != b) for a in groups]  # m02


def cellset(keys):
    bins = {}
    for i, key in enumerate(keys):
        bins[key] = bins.get(key, 0) | (1 << i)  # m03
    return tuple(sorted(bins.values()))


def diamond(rel, val):
    return bitset(i for i, row in enumerate(rel) if row & val)  # m04


def split(rel, cells):
    img = [diamond(rel, z) for z in cells]
    bits = cells + tuple(img)  # m05
    return cellset(tuple(bool(v & (1 << x)) for v in bits) for x in range(len(rel)))  # m06


def trace(rel, colors):
    cells = cellset(colors)
    layers = [cells]
    for _ in range(len(rel) + 1):
        nex = split(rel, cells)
        if nex == cells:  # m07
            return tuple(layers)
        cells = nex
        layers.append(cells)
    raise ValueError("not stable")


def palette_cells(groups, colors):
    bags = {g: frozenset(c for h, c in zip(groups, colors) if g == h) for g in groups}  # m08
    return cellset((c, bags[g]) for c, g in zip(colors, groups))  # m09


def tuned(rel, partition):
    return all((u & w) in (0, u) for z in partition for w in [diamond(rel, z)] for u in partition)  # m10


def private(rows):
    groups, colors = parts(rows)
    rem = set(range(len(rows)))
    layers = []
    for _ in range(len(rows) + 2):
        layer = cellset((c, -1 if g in rem else g) for g, c in zip(groups, colors))  # m11
        if layers and layer == layers[-1]:
            return tuple(layers)
        layers.append(layer)
        owners = {}
        for g in rem:
            for c in rows[g]:
                owners.setdefault(c, set()).add(g)  # m12
        wave = {g for gs in owners.values() if len(gs) == 1 for g in gs}  # m13
        rem -= wave  # m14
    raise ValueError("peeling did not stabilize")


def unions(cells):
    subsets = {0}
    for u in cells:
        subsets |= {u | v for v in subsets}  # m15
    return subsets


def bool_close(generators, n):
    whole = (1 << n) - 1  # m16
    family = {0, whole}
    for x in generators:
        small = {x & y for y in family}
        comp = whole ^ x  # m17
        other = {comp & y for y in family}  # m18
        family = {a | b for a in small for b in other}  # m19
    return family


def algebra_check(rel, colors, expected):
    fam = bool_close(cellset(colors), len(rel))
    for p in expected:
        ck(fam == unions(p))
        # Images of atoms suffice by additivity; dense powerset control below checks all members.
        img = {diamond(rel, x) for x in fam}
        nxt = bool_close(tuple(p) + tuple(img), len(rel))
        if fam == nxt:
            ck(p == expected[-1])
        fam = nxt
    ck(fam == unions(expected[-1]))


def chain(m):
    return tuple((i, i + 1) for i in range(m)) + ((m, m),)  # m20


def explicit(m, d):
    groups, colors = parts(chain(m))
    return cellset((c, g if c <= d else -1) for g, c in zip(groups, colors))  # m21


def sep(m):
    rows = chain(m)
    g, c = parts(rows)
    rel = frame(g)
    now = bitset(i for i, a in enumerate(c) if a == 0)
    for j in range(1, m + 1):
        new = bitset(i for i, a in enumerate(c) if a == j)  # m22
        now = new & diamond(rel, now)  # m23
        want = bitset(i for i in range(len(g)) if g[i] == j and c[i] == j)
        ck(now == want)


def reach2(rel, x):
    s = rel[x] | (1 << x)  # m24
    for j in range(len(rel)):
        if rel[x] & (1 << j):
            s |= rel[j]  # m25
    return s


def signatures(models):
    colors = [cs for rel, cs in models]
    history = []
    for _ in range(sum(map(len, colors)) + 1):
        ntypes = len({c for cs in colors for c in cs})
        if history and ntypes == history[-1]:
            return tuple(history)
        history.append(ntypes)
        ids = {}
        after = []
        for (rel, _), cs in zip(models, colors):
            row = []
            for old, mask in zip(cs, rel):
                visible = frozenset(c for j, c in enumerate(cs) if mask & (1 << j))  # m26
                key = (old, visible)  # m27
                row.append(ids.setdefault(key, len(ids)))
            after.append(row)
        colors = after
    raise ValueError("global types did not stabilize")


def profiles(q):
    return tuple((a, b) for a in range(q) for b in range(a, q))  # m28


def canonical(q):
    options = profiles(q)
    for counts in itertools.product(range(3), repeat=len(options)):  # m29
        if sum(counts) >= 2:  # m30
            yield tuple(row for row, n in zip(options, counts) for _ in range(n))


def examples(rows, power=False):
    g, c = parts(rows)
    rel = frame(g)
    path = trace(rel, c)
    ck(path == private(rows))
    ck(len(path) <= len(set(c)))  # model depth <= q-1
    p = palette_cells(g, c)
    ck(tuned(rel, p))
    ck(all(any((w & u) == w for u in path[-1]) for w in p))
    ck(len(p) <= len(set(c)) * (1 << (len(set(c)) - 1)))
    if all(len(r) == 2 for r in rows):
        ck(len(p) <= len(set(c)) ** 2)
    for i, r in enumerate(rel):
        ck(reach2(rel, i) == (1 << len(rel)) - 1)
        ck(not (r & (1 << i)))
    if power:
        algebra_check(rel, c, path)
    return path


def smoke():
    ck(bitset((0, 1, 1, 3)) == 11)
    ck(cellset((3, 9, 3)) == (2, 5))
    ck(frame((0, 0, 1)) == [4, 4, 3])
    ck(diamond([4, 4, 3], 3) == 4)
    ck(split([6, 1, 1], (1, 6)) == (1, 6))
    ck(not tuned([2, 0], (3,)))
    ck(tuned([2, 1], (3,)))
    ck(palette_cells((0, 0, 1, 1, 2, 2), (0, 1, 0, 1, 0, 2)) == (5, 10, 16, 32))
    ck(unions((2, 5)) == {0, 2, 5, 7})
    ck(bool_close([3, 6], 3) == set(range(8)))
    ck(chain(1) == ((0, 1), (1, 1)))
    ck(profiles(2) == ((0, 0), (0, 1), (1, 1)))
    ck(tuple(canonical(1)) == (((0, 0), (0, 0)),))
    ck(reach2([2, 4, 0], 0) == 7)
    ck(signatures([([2, 0], (0, 0)), ([2, 1], (0, 0))]) == (1, 2, 3))
    for m in range(1, 5):
        seq = examples(chain(m), m <= 2)
        ck(seq == tuple(explicit(m, j) for j in range(m + 1)))
        ck(tuple(map(len, seq)) == tuple(range(m + 1, 2 * m + 2)))
        sep(m)
    pair_test(2)
    ck(fast_global(2) == (23, (2, 6, 16, 22)))
    # Covers general parts, same/different palettes, repeated colours, sparse/dense truth sets.
    examples(((2, 2, 0), (1, 0), (1, 1), (2, 0, 1)))
    ck(split([0, 0], (1, 2)) == (1, 2))


def pair_test(m):
    left = chain(m)
    right = left + ((m, m),)  # m31
    group, color = parts(left)
    grp, col = parts(right)
    a = frame(group)
    b = frame(grp)
    n = len(a)
    rel = a + [z << n for z in b]  # m32
    cs = color + col
    # Compare both components in a single type calculation, not independent partitions.
    layers = trace(rel, cs)
    ck(len(layers) == m + 3)
    for i in range(len(group)):
        for d in range(m + 1):
            ck(any((z >> i) & 1 and (z >> (n + i)) & 1 for z in layers[d]))
        same = any((z >> i) & 1 and (z >> (n + i)) & 1 for z in layers[m + 1])
        ck(same == (group[i] != m))
        ck(not any((z >> i) & 1 and (z >> (n + i)) & 1 for z in layers[m + 2]))
    form = bitset(i for i, c in enumerate(cs) if c == 0)
    for j in range(1, m + 1):
        form = bitset(i for i, c in enumerate(cs) if c == j) & diamond(rel, form)
    final = diamond(rel, form & diamond(rel, form))  # m33
    ck(final == (((1 << len(b)) - 1) << n))


def fast_global(q):
    # The local coordinates are (palette, colour); a doubled palette sees every coordinate.
    coordinates = profiles(q)
    models = []
    for mult in itertools.product(range(3), repeat=len(coordinates)):
        if sum(mult) < 2:
            continue
        blocks = []
        colors = []
        for j, ((a, b), h) in enumerate(zip(coordinates, mult)):
            if h:
                lo = len(colors)
                colors.append(a)
                if a != b:  # m34
                    colors.append(b)
                blocks.append((lo, len(colors), h > 1))  # m35
        models.append((blocks, colors))
    hist = [q]
    for _ in range(q + 4):
        idx = {}
        for blocks, ids in models:
            old = ids.copy()
            alltypes = tuple(sorted(set(old)))
            for lo, hi, doubled in blocks:
                visible = alltypes if doubled else tuple(sorted(set(old[:lo] + old[hi:])))  # m36
                for j in range(lo, hi):
                    key = (old[j], visible)  # m37
                    ids[j] = idx.setdefault(key, len(idx))
        if len(idx) == hist[-1]:
            return len(models), tuple(hist)
        hist.append(len(idx))
    raise ValueError("not stable")


def suite():
    smoke()
    counts = []
    for q in (1, 2, 3):
        components = []
        for rows in canonical(q):
            g, c = parts(rows)
            rel = frame(g)
            examples(rows)
            components.append((rel, c))
        hist = signatures(components)
        counts.append((len(components), hist))
        ck(counts[-1] == fast_global(q))
    powers = 0
    for rows in itertools.product(profiles(3), repeat=2):
        examples(rows, True)
        powers += 1
    for cs in itertools.product(range(3), repeat=5):
        rows = (cs[:1], cs[1:3], cs[3:])
        examples(rows)
    for m in (5, 7, 11, 15, 23, 31):
        seq = examples(chain(m))
        ck(seq == tuple(explicit(m, j) for j in range(m + 1)))
        sep(m)
    ck(counts == [(1, (1,)), (23, (2, 6, 16, 22)), (722, (3, 21, 165, 273, 303))])
    counts.append(fast_global(4))
    ck(counts[-1] == (59038, (4, 60, 1480, 3148, 3952, 4120)))
    for m in (1, 2, 3, 4, 5, 7, 11, 15, 23, 31):
        pair_test(m)
    return counts, powers


MUT = {
    1: ('|=', '^='),
    2: ('a != b', 'a == b'),
    3: ('| (1 << i)', '| 1'),
    4: ('row & val', 'row == val'),
    5: ('cells + tuple(img)', 'tuple(img)'),
    6: ('v & (1 << x)', 'v & 1'),
    7: ('nex == cells', 'len(nex) >= len(cells)'),
    8: ('g == h', 'g != h'),
    9: ('(c, bags[g])', 'bags[g]'),
    10: ('(0, u)', '(0,)'),
    11: ('g in rem', 'g not in rem'),
    12: ('.add(g)', '.add(0)'),
    13: ('len(gs) == 1', 'len(gs) > 1'),
    14: ('rem -= wave', 'rem &= wave'),
    15: ('u | v', 'u & v'),
    16: ('(1 << n) - 1', '(1 << n)'),
    17: ('whole ^ x', 'whole & x'),
    18: ('comp & y', 'comp | y'),
    19: ('a | b', 'a & b'),
    20: ('((m, m),)', '((0, m),)'),
    21: ('c <= d', 'c < d'),
    22: ('a == j', 'a != j'),
    23: ('new & diamond', 'new | diamond'),
    24: ('rel[x] | (1 << x)', 'rel[x]'),
    25: ('s |= rel[j]', 's &= rel[j]'),
    26: ('mask & (1 << j)', 'mask & 1'),
    27: ('(old, visible)', '(old,)'),
    28: ('range(a, q)', 'range(a + 1, q)'),
    29: ('range(3)', 'range(2)'),
    30: ('>= 2', '>= 1'),
    31: ('((m, m),)', '((0, m),)'),
    32: ('z << n', 'z'),
    33: ('form & diamond', 'form | diamond'),
    34: ('a != b', 'a == b'),
    35: ('h > 1', 'h > 0'),
    36: ('if doubled', 'if not doubled'),
    37: ('(old[j], visible)', '(visible,)'),
}


def mutate():
    src = Path(__file__).read_bytes().decode('ascii').splitlines(True)
    with tempfile.TemporaryDirectory() as temp:
        for i, (a, b) in sorted(MUT.items()):
            suffix = '# m%02d' % i
            idx = [j for j, line in enumerate(src) if line.rstrip().endswith(suffix)]
            ck(len(idx) == 1)
            j = idx[0]
            ck(src[j].count(a) == 1)
            changed = src.copy()
            changed[j] = changed[j].replace(a, b)
            code = Path(temp).joinpath('mutant_%02d.py' % i)
            code.write_bytes(''.join(changed).encode('ascii'))
            args = [sys.executable]
            if sys.dont_write_bytecode:
                args.append('-B')
            if sys.flags.no_site:
                args.append('-S')
            if sys.flags.optimize:
                args.append('-' + 'O' * sys.flags.optimize)
            flags = '%s:%s:%s' % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
            pr = subprocess.run(args + [str(code), '--child', flags], capture_output=True, timeout=30)
            if (pr.returncode, pr.stdout, pr.stderr) != (11, b'MATH-MISMATCH\n', b''):
                raise RuntimeError('survived or invalid mathematical mutation: %d %r' % (i, pr))


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    if sys.argv[1:2] == ['--child']:
        flags = '%s:%s:%s' % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if flags != sys.argv[2]:
            return 13
        try:
            smoke()
        except ValueError as e:
            if str(e) not in ('mathematical check failed', 'not stable', 'peeling did not stabilize'):
                raise
            print('MATH-MISMATCH')
            return 11
        return 0
    ck(sys.argv[1:] in ([], ['--mutate']))
    counts, powers = suite()
    if '--mutate' in sys.argv:
        mutate()
    print('Complete multipartite modal-depth certificate')
    print('capped models / global type counts by round:', counts)
    print('full Boolean-algebra cross-checks:', powers, '; 3-colour ordered mixed profiles: 243')
    print('chain depths verified: 1,2,3,4,5,7,11,15,23,31')
    return 0


if __name__ == '__main__':
    sys.exit(main())
