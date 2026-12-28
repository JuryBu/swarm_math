"""Finite signed-obstruction and modal truth-table checks. Add --five for the orbit census."""
import itertools
import pathlib
import subprocess
import sys
import tempfile
from functools import lru_cache


def demand(test, why):
    if not test:
        raise ValueError(why)


@lru_cache(None)
def members(mask):
    return tuple(i for i in range(mask.bit_length()) if (mask >> i) & 1)


@lru_cache(None)
def universe(n):
    cap = (1 << (1 << n)) - 1
    atoms = tuple(sum(1 << p for p in range(1 << n) if (p >> i) & 1) for i in range(n))
    return cap, atoms


def meet(values, cap):
    v = cap
    for t in values:
        v &= t
    return v


def join(values):
    v = 0
    for t in values:
        v |= t
    return v


def modal(rows):
    cap, atoms = universe(len(rows))
    succ = tuple(map(members, rows))

    def box(values):
        return tuple(meet((values[z] for z in links), cap) for links in succ)

    def diamond(values):
        return tuple(join(values[z] for z in links) for links in succ)

    def pen(pos, neg, possible_neg):
        stable = box(neg)
        guard = box(tuple(v | h for v, h in zip(pos, stable)))
        return tuple(a & b & c for a, b, c in zip(pos, possible_neg, guard))

    inv = tuple(cap ^ v for v in atoms)
    may_pos = diamond(atoms)
    may_neg = diamond(inv)
    first = pen(atoms, inv, may_neg)
    other = pen(inv, atoms, may_pos)
    hit = diamond(tuple(a | b for a, b in zip(first, other)))
    return tuple(a & b & (cap ^ c) for a, b, c in zip(may_pos, may_neg, hit))


def direct(rows, p):
    succ = tuple(map(members, rows))
    def val(i):
        return (p >> i) & 1
    def pen(v, sign):
        return (val(v) == sign and any(val(z) != sign for z in succ[v])
                and all(val(z) == sign or all(val(t) != sign for t in succ[z]) for z in succ[v]))
    def fails(s):
        return (any(val(i) for i in s) and not all(val(i) for i in s)
                and not any(pen(i, 0) or pen(i, 1) for i in s))
    return tuple(bool(fails(s)) for s in succ)


@lru_cache(None)
def literal_merge(state, a, b, diff):
    x = state[2 * a]
    y = state[2 * b + diff]
    z = state[2 * b + (1 ^ diff)]
    if x == z:
        return None
    if x == y:
        return state
    u = state[2 * a + 1]
    alpha = min(x, y)
    beta = min(u, z)
    return tuple(alpha if v in (x, y) else beta if v in (u, z) else v for v in state)


@lru_cache(None)
def fold(state, edges):
    for a, b, parity in edges:
        state = literal_merge(state, a, b, parity)
        if state is None:
            break
    return state


def signed(rows):
    succ = tuple(map(members, rows))
    base = tuple(range(2 * len(rows)))
    menu = []
    for y, links in enumerate(succ):
        rest = tuple((y, v, 0) for v in links)
        options = [rest]
        for z in links:
            if z == y:
                continue
            for t in succ[z]:
                if t != z:
                    options.append(((y, z, 1), (z, t, 1)))
        menu.append(options)

    def extend(vertices, j, st):
        if j == len(vertices):
            return True
        for edges in menu[vertices[j]]:
            merged = fold(st, edges)
            if merged is not None and extend(vertices, j + 1, merged):
                return True
        return False

    def fails(s):
        return any(extend(s, 0, literal_merge(base, s[0], b, 1)) for b in s[1:])
    return tuple(fails(s) for s in succ)


def transitive(rows):
    return all((rows[z] & ~r) == 0 for r in rows for z in members(r))


def thin(rows):
    return all(a == z or not (rows[z] & (1 << a)) for a, r in enumerate(rows) for z in members(r))


def connected(rows, s):
    if s == 0:
        return True
    old = 0
    part = s & -s
    while part != old:
        old = part
        for a in members(s):
            if part & (1 << a):
                part |= rows[a] & s
            if part & rows[a]:
                part |= 1 << a
    return part == s


def reflexive_split(rows):
    if not transitive(rows):
        return
    n = len(rows)
    succ = tuple(map(members, rows))
    closed = tuple(r | (1 << i) for i, r in enumerate(rows))
    for p in range(1 << n):
        fail = direct(rows, p)
        rf = direct(closed, p)
        bit = tuple(bool(p & (1 << i)) for i in range(n))
        active = tuple(any(bit[i] != bit[j] for j in ys) for i, ys in enumerate(succ))
        weak = tuple(not bit[i] and all(not bit[j] or all(bit[k] for k in succ[j]) for j in ys)
                     for i, ys in enumerate(succ))
        gr = tuple(bit[i] or weak[i] or any(weak[j] for j in ys) for i, ys in enumerate(succ))
        for i, ys in enumerate(succ):
            mixed = any(bit[j] for j in ys) and any(not bit[j] for j in ys)
            ku = not mixed or any(active[j] for j in ys)
            go = all(bit[j] for j in ys) or any(weak[j] for j in ys)
            demand(fail[i] or (ku and not rf[i]), 'decomposition')
            demand(not ku or any(rf[j] for j in ys) or not fail[i], 'decomposition')
            demand(not go or gr[i], 'decomposition')
            demand(not all(gr[j] for j in ys) or go, 'decomposition')


def check(rows, all_bits=False):
    broken = modal(rows)
    if all_bits:
        reflexive_split(rows)
        for p in range(1 << len(rows)):
            demand(tuple(bool((v >> p) & 1) for v in broken) == direct(rows, p), 'semantic')
    demand(tuple(bool(v) for v in broken) == signed(rows), 'obstruction')
    valid = not any(broken)
    k4 = transitive(rows)
    if k4:
        demand(valid == (thin(rows) and all(connected(rows, s) for s in rows)), 'transitive')
    return valid, k4


def examples():
    cases = (
        ((0,), True, True), ((1,), True, True), ((2, 1), True, False), ((3, 3), False, True),
        ((6, 0, 0), False, True), ((7, 0, 0), True, True), ((6, 4, 0), True, True),
        ((2, 4, 0), True, False), ((6, 4, 4), True, True), ((14, 8, 8, 0), True, True),
        ((6, 8, 8, 0), True, False), ((6, 8, 0, 0), False, False),
        ((6, 2, 4), False, True), ((7, 2, 4), True, True),
        ((30, 28, 24, 16, 0), True, True), ((31, 30, 28, 24, 16), True, True),
        ((2, 4, 8, 16, 1), True, False),
    )
    for rows, good, k4 in cases:
        demand(check(rows, True) == (good, k4), 'example')


def fences():
    for m in (2, 3, 4, 5, 8):
        # Vertex m+1 is the root. All other labels record graph distance from the first endpoint.
        rows = [1 << i for i in range(m + 1)]
        for i in range(m):
            low, high = (i, i + 1) if i % 2 == 0 else (i + 1, i)
            rows[low] |= 1 << high
        rows.append((1 << (m + 1)) - 1)
        demand(check(tuple(rows)) == (True, True), 'fence')
        reached = 1
        for i in range(m):
            demand(not (reached & (1 << m)), 'fence')
            nxt = reached
            for j in range(m + 1):
                if reached & (1 << j):
                    nxt |= rows[j]
                if reached & rows[j]:
                    nxt |= 1 << j
            demand(nxt == (1 << (i + 2)) - 1, 'fence')
            reached = nxt


def probe():
    examples()
    fences()
    for n in (1, 2, 3):
        for rows in itertools.product(range(1 << n), repeat=n):
            check(rows, True)
    # Exercise parity constraints, including separated components and odd closed walks.
    base = tuple(range(10))
    for i, j, k in itertools.product(range(2), repeat=3):
        a = fold(base, ((0, 1, i), (1, 2, j), (2, 0, k)))
        demand((a is None) == bool(i ^ j ^ k), 'triangle')
    for s in range(1 << 4):
        for r in itertools.product(range(1 << 4), repeat=2):
            rows = (r[0], r[1], 3, 0)
            vertices = members(s)
            reached = set(vertices[:1])
            for _ in vertices:
                reached.update(j for i in tuple(reached) for j in vertices
                               if ((rows[i] >> j) | (rows[j] >> i)) & 1)
            demand(connected(rows, s) == (len(reached) == len(vertices)), 'connectivity')
    for n in (2, 3):
        for rows in itertools.product(range(1 << n), repeat=n):
            vertices = range(n)
            edges = {(a, b) for a in vertices for b in members(rows[a])}
            demand(transitive(rows) == all((a, c) in edges for a, b in edges
                                           for u, c in edges if b == u), 'edge-composition')
            demand(thin(rows) == all(a == b or (b, a) not in edges for a, b in edges), 'mutuality')


def census(n):
    good = k4 = tk = non = 0
    for rows in itertools.product(range(1 << n), repeat=n):
        ok, trans = check(rows)
        good += ok
        k4 += trans
        tk += ok and trans
        non += 1
    demand(non == 1 << (n * n), 'total')
    return non, good, k4, tk


def five():
    n = 5
    lim = 1 << n
    tables = []
    for perm in itertools.permutations(range(n)):
        rmap = [sum(1 << perm[i] for i in members(s)) for s in range(lim)]
        tables.append(tuple(tuple(m << (n * perm[a]) for m in rmap) for a in range(n)))
    seen = bytearray(1 << (n * n))
    idx = reps = count = valid = trans = vt = 0
    while idx >= 0:
        rows = tuple((idx >> (n * a)) & (lim - 1) for a in range(n))
        a, b, c, d, e = rows
        orbit = {h[a] | i[b] | j[c] | k[d] | l[e] for h, i, j, k, l in tables}
        size = len(orbit)
        for q in orbit:
            seen[q] = 1
        ok, k4 = check(rows)
        count += size
        valid += size * ok
        trans += size * k4
        vt += size * (ok and k4)
        reps += 1
        idx = seen.find(bytes(1), idx + 1)
    demand(count == len(seen), 'orbit-total')
    print('n=5 reps=%d frames=%d valid=%d transitive=%d both=%d' % (reps, count, valid, trans, vt))


# Physical edits to mathematical operations. The driver edits only the preceding source.
def changes():
    return (
        ('v &= t', 'v |= t'),
        ('v |= t', 'v &= t'),
        ('v = cap', 'v = 0'),
        ('stable = box(neg)', 'stable = diamond(neg)'),
        ('guard = box(tuple', 'guard = diamond(tuple'),
        ('v | h for v, h', 'v & h for v, h'),
        ('a & b & c for a, b, c', 'a & b for a, b, c'),
        ('a & b & c for a, b, c', 'a & c for a, b, c'),
        ('a & b & c for a, b, c', 'b & c for a, b, c'),
        ('hit = diamond(tuple', 'hit = box(tuple'),
        ('a | b for a, b in zip(first, other)', 'a & b for a, b in zip(first, other)'),
        ('for a, b in zip(first, other)', 'for a, b in zip(first, first)'),
        ('a & b & (cap ^ c)', 'a & b & c'),
        ('for z in links), cap)', 'for z in links if z != 0), cap)'),
        ('diamond(inv)', 'box(inv)'),
        ('diamond(atoms)', 'box(atoms)'),
        ('y = state[2 * b + diff]', 'y = state[2 * b + (1 ^ diff)]'),
        ('z = state[2 * b + (1 ^ diff)]', 'z = state[2 * b + diff]'),
        ('if x == z:', 'if x == z and a == b:'),
        ('if x == y:', 'if x != y:'),
        ('u = state[2 * a + 1]', 'u = state[2 * a]'),
        ('beta if v in (u, z) else v', 'beta if v == u else v'),
        ('rest = tuple((y, v, 0)', 'rest = tuple((y, v, 1)'),
        ('options = [rest]', 'options = [()]'),
        ('for t in succ[z]:', 'for t in succ[y]:'),
        ('if t != z:', 'if t == z:'),
        ('((y, z, 1), (z, t, 1))', '((y, z, 0), (z, t, 1))'),
        ('((y, z, 1), (z, t, 1))', '((y, z, 1), (z, t, 0))'),
        ('j == len(vertices):', 'j + 1 == len(vertices):'),
        ('for b in s[1:])', 'for b in s[2:])'),
        ('base, s[0], b, 1)', 'base, s[0], b, 0)'),
        ('(rows[z] & ~r) == 0', '(r & ~rows[z]) == 0'),
        ('a == z or not (rows[z]', 'a != z or not (rows[z]'),
        ('part |= rows[a] & s', 'part |= rows[a]'),
        ('if part & rows[a]:', 'if part & (1 << a):'),
        ('while part != old:', 'while part == old:'),
    )


def mutants():
    src = pathlib.Path(__file__).read_bytes().decode('ascii')
    marker = '# Physical edits'
    before, sep, after = src.partition(marker)
    demand(bool(sep), 'section')
    opt = sys.flags.optimize
    flags = (['-B'] if sys.flags.dont_write_bytecode else []) + (['-S'] if sys.flags.no_site else [])
    flags.extend(['-O'] * opt)
    mode = '%d:%d:%d' % (sys.flags.dont_write_bytecode, sys.flags.no_site, opt)
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(changes()):
            demand(before.count(old) == 1, 'anchor %d %s' % (i + 1, old))
            edited = before.replace(old, new, 1) + sep + after
            path = pathlib.Path(tmp).joinpath('m%d.py' % (i + 1))
            path.write_bytes(edited.encode('ascii'))
            p = subprocess.run([sys.executable] + flags + [str(path), '--child', mode], capture_output=True)
            demand(p.returncode == 71 and p.stdout == b'mathematical mismatch\n' and not p.stderr,
                   'survivor or infrastructure fault: %d %s %r %r' % (i + 1, old, p.stdout, p.stderr))
    return len(changes())


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    if sys.argv[1:2] == ['--child']:
        mode = '%d:%d:%d' % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        demand(sys.argv[2:] == [mode], 'flags')
        try:
            probe()
        except ValueError as exc:
            if str(exc) not in ('semantic', 'obstruction', 'transitive', 'example', 'triangle',
                                'connectivity', 'edge-composition', 'mutuality', 'decomposition', 'fence'):
                raise
            print('mathematical mismatch')
            return 71
        return 0
    demand(sys.argv[1:] in ([], ['--five']), 'usage')
    probe()
    for n in (1, 2, 3, 4):
        counts = census(n)
        print('n=%d frames=%d valid=%d transitive=%d both=%d' % ((n,) + counts))
    print('physical mathematical changes detected=%d' % mutants())
    if sys.argv[1:]:
        five()
    return 0


if __name__ == '__main__':
    sys.exit(main())
