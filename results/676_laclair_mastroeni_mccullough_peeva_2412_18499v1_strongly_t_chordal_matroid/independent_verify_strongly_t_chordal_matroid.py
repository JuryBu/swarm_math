"""Independent finite geometry, circuit, lattice and order checks (no third-party packages)."""
import itertools as it
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

C = it.combinations
COL = (
    (1, 0, 0),  # @v0
    (0, 1, 0),  # @v1
    (0, 0, 1),  # @v2
    (1, 0, 1),  # @v3
    (0, 1, 1),  # @v4
    (0, 1, 2),  # @v5
    (1, 1, 0),  # @v6
    (2, 1, 0),  # @v7
    (1, 1, 1),  # @v8
)
LINES = '0167 023 1245 138 048 346 05 357 268 56 27 47 58 78'.split()
MATES = '58 56 78 05 357 05 138 048 05 023 138 023 0167 023'.split()


class Invalid(Exception):
    pass


def test(condition, reason):
    if not condition:
        raise Invalid(reason)


def mul(a, b):
    c = 0
    while b:
        if b & 1:
            c ^= a  # @add
        a <<= 1
        if a & 4:
            a ^= 7  # @red
        b >>= 1
    return c


def det(x, y, z):
    return (mul(x[0], mul(y[1], z[2]) ^ mul(y[2], z[1]))
            ^ mul(x[1], mul(y[0], z[2]) ^ mul(y[2], z[0]))
            ^ mul(x[2], mul(y[0], z[1]) ^ mul(y[1], z[0])))  # @minor


def bits(s):
    return [i for i in range(s.bit_length()) if (s >> i) & 1]


def m(seq):
    return sum(1 << p for p in seq)


def sz(s):
    return bin(s).count('1')


def subset(x, y):
    return (x & y) == x


def ranks(n, good):
    # Vectors are nonzero and projectively different (checked by the caller).
    return [min(sz(s), 2) if not any(subset(t, s) for t in good) else 3 for s in range(1 << n)]  # @rk


def lattice(r):
    E = len(r) - 1
    flats = [s for s in range(E + 1) if all(r[s | 1 << i] > r[s] for i in bits(E ^ s))]  # @fl
    mu = {}
    mod = set()
    for x in flats:
        mu[x] = -sum(mu[y] for y in mu if subset(y, x)) if x else 1  # @mu
        if all(r[x] + r[y] == r[x & y] + r[x | y] for y in flats):  # @mod
            mod.add(x)
    coeff = tuple(sum(mu[x] for x in flats if r[x] == k) for k in range(r[E] + 1))
    reached = {0}
    for x in sorted(mod):
        if any(subset(y, x) and r[y] + 1 == r[x] for y in reached):  # @cover
            reached.add(x)
    return flats, coeff, mod, E in reached


def circuits(r):
    return [s for s in range(len(r)) if r[s] < sz(s)
            and all(r[s ^ (1 << i)] == sz(s) - 1 for i in bits(s))]  # @circ


def axioms(r):
    I = {s for s in range(len(r)) if r[s] == sz(s)}
    test(0 in I, 'empty independent')
    test(all((s ^ (1 << i)) in I for s in I for i in bits(s)), 'heredity')
    count = 0
    for a, b in it.product(I, repeat=2):
        if sz(a) < sz(b):
            test(any((a | (1 << i)) in I for i in bits(b & ~a)), 'augmentation')
            count += 1
    return count


def jobs(circ):
    return [(bits(s), i, tuple((u, v, w) for u, v in C(bits(s ^ 1 << i), 2)
                               for t in circ if sz(t) == 3 and subset((1 << u) | (1 << v), t)
                               for w in bits(t & ~((1 << u) | (1 << v)))))
            for s in circ if sz(s) >= 4 for i in bits(s)]  # @big


def outcome(j, order, early=False):
    # Smaller numerical position means HIGHER in the specified order.
    pos = {p: k for k, p in enumerate(order)}
    hist = Counter()
    for pts, i, triples in j:
        if pos[i] == max(pos[p] for p in pts):  # @skip
            continue
        count = sum(pos[w] < max(pos[u], pos[v]) for u, v, w in triples)  # @wit
        hist[count] += 1
        if not count and early:
            break
    return hist


def geom():
    n = len(COL)
    test(mul(2, 2) == 3 and mul(2, 3) == 1 and mul(3, 3) == 2, 'field')
    test(all(any(x) for x in COL), 'nonzero')
    test(all(all(tuple(mul(a, b) for b in x) != y for a in (1, 2, 3)) for x, y in C(COL, 2)), 'simple')
    d = {m(p): det(*(COL[i] for i in p)) for p in C(range(n), 3)}
    lines = [m(map(int, a)) for a in LINES]
    mates = [m(map(int, a)) for a in MATES]
    test(len(set(lines)) == 14, 'distinct listed lines')
    pairs = [m(p) for p in C(range(n), 2)]
    test(len(pairs) == 36 and all(sum(subset(p, l) for l in lines) == 1 for p in pairs), 'pairs')
    test(len(d) == 84 and all((v == 0) == any(subset(t, l) for l in lines) for t, v in d.items()), 'triples')
    test(d[m((0, 1, 2))] == 1, 'basis')
    r = ranks(n, [t for t, v in d.items() if v])
    f, chi, mod, ss = lattice(r)
    test(set(lines) == {s for s in f if r[s] == 2}, 'full lines')
    test(all(h in lines and not (g & h) for g, h in zip(lines, mates)), 'disjoint mates')
    test(chi == (1, -9, 24, -16) and not ss and not mod.intersection(lines), 'lattice')
    num = axioms(r)
    circ = circuits(r)
    cc = Counter(map(sz, circ))
    test(set(cc) == {3, 4} and cc[3] == sum(x == 0 for x in d.values()), 'circuit sizes')
    j = jobs(circ)
    test(all(w not in s for s, _, ww in j for _, _, w in ww), 'minimal dependence')
    h = outcome(j, range(n))
    test(not h[0] and sum(h.values()) == 3 * cc[4], 'elimination order')
    clean = {m(sorted(bits(l))[:2]) for l in lines}
    nbr = [tuple(i for i in range(k) if m((i, k)) in clean) for k in range(n)]
    test(nbr == [(), (0,), (0, 1), (1,), (0, 3), (0, 3), (2, 5), (2, 4), (5, 7)], 'clean pairs')
    triangles = [p for p in C(range(n), 3) if all(m(q) in clean for q in C(p, 2))]
    test(triangles == [(0, 1, 2)], 'clean triangle')
    k = [r[s & 511] + ((s >> 9) & 1) for s in range(1024)]  # @coloop
    f4, chi4, mod4, ss4 = lattice(k)
    test(k[-1] == 4 and len(f4) == 2 * len(f) and not ss4, 'product chain')
    test([s for s in sorted(mod4) if k[s] == 3] == [511], 'rank four modular coatoms')
    test(chi4 == (1, -10, 33, -40, 16), 'product polynomial')
    c4 = circuits(k)
    test(c4 == circ and outcome(jobs(c4), range(10)) == h, 'product order')
    print('matrix: determinants=%s; lines=%s; independent augmentation pairs=%d' %
          (sorted(Counter(d.values()).items()), sorted(Counter(map(sz, lines)).items()), num))
    print('rank three: flats=%d; circuits=%s; tested deletions=%d; witnesses-per-deletion=%s' %
          (len(f), sorted(cc.items()), sum(h.values()), sorted(h.items())))
    print('rank three: chi=%s; modular lines=0; clean triangles=%s' % (chi, triangles))
    print('rank four: flats=%d; chi=%s; modular coatom=original ground set; modular chain=no' % (len(f4), chi4))
    return r


def controls(r):
    ids = (0, 1, 2, 3, 4, 6, 8)
    test({COL[i] for i in ids} == set(it.product(range(2), repeat=3)) - {(0, 0, 0)}, 'binary points')
    rf = [r[m(ids[i] for i in bits(s))] for s in range(128)]  # @fano
    f, chi, mod, ss = lattice(rf)
    cf = circuits(rf)
    test(len(f) == 16 and ss and len(mod) == 16 and chi == (1, -7, 14, -8), 'Fano lattice')
    test(Counter(map(sz, cf)) == {3: 7, 4: 7}, 'Fano circuits')
    test(not outcome(jobs(cf), range(7))[0], 'Fano order')
    p = list(it.product(range(3), repeat=2))
    def area(i, j, k):
        a, b = p[i]
        c, d = p[j]
        e, f = p[k]
        return ((c - a) * (f - b) - (e - a) * (d - b)) % 3  # @area
    ra = ranks(9, [m(t) for t in C(range(9), 3) if area(*t)])
    fa, ca, ma, sa = lattice(ra)
    ac = circuits(ra)
    test(len(fa) == 23 and ca == (1, -9, 24, -16) and not sa, 'affine lattice')
    test(Counter(map(sz, ac)) == {3: 12, 4: 54}, 'affine circuits')
    aj = jobs(ac)
    # AGL(2,3) maps any ordered pair onto (0,1); stabilizer is transitive off their line.
    # Verify the orbit counts directly, without assuming results about AGL.
    maps = []
    for a, b, c, d in it.product(range(3), repeat=4):
        if (a * d - b * c) % 3:  # @gl
            for h, k in p:
                maps.append(tuple(3 * ((a*x + b*y + h) % 3) + (c*x + d*y + k) % 3 for x, y in p))
    test(len(set(maps)) == 432, 'affine maps')
    reps = [(0, 1, 2), (0, 1, 3)]
    orb = [{tuple(g[i] for i in t) for g in maps} for t in reps]
    test([len(o) for o in orb] == [72, 432] and len(orb[0] | orb[1]) == 504, 'orbits')
    total = 0
    for t, o in zip(reps, orb):
        for tail in it.permutations(sorted(set(range(9)) - set(t))):
            test(outcome(aj, t + tail, True)[0] > 0, 'affine negative order control')
            total += len(o)
    test(total == 362880, 'all affine orders')
    print('Fano: 7 lines, 7 quadrangles, modular chain, strong order; affine plane: 0 of %d orders' % total)


def small_orders():
    # Point labels are insertion order, from highest to lowest. Each new pencil
    # partitions the old points into old whole lines and singleton blocks.
    # No quotient by relabeling, representability assumption, or catalogue.
    counts = Counter()
    bad = Counter()

    def visit(n, lines):
        old = (1 << n) - 1
        rank_three = old not in lines
        if rank_three:
            counts[n] += 1
            if not any(all(l & h for h in lines) for l in lines):
                bad[n] += 1
        if n == 8:
            return
        clean = {m(bits(l)[:2]) for l in lines}

        def grow(left, pencils, singles):
            if not left:
                # For rank-three old E, a new clean triangle with two old
                # singleton neighbors extends to a forbidden quadrangle:
                # choose an old point outside the line of that old pair.
                # For rank-two old E there is no quadrangle with the new point.
                if rank_three and any(m(ab) in clean for ab in C(bits(singles), 2)):
                    return
                used = set(pencils)
                new = tuple(l for l in lines if l not in used)
                new += tuple(l | (1 << n) for l in pencils)
                new += tuple((1 << i) | (1 << n) for i in bits(singles))
                visit(n + 1, new)
                return
            x = left & -left
            grow(left ^ x, pencils, singles | x)
            for l in lines:
                if (l & x) and subset(l, left):
                    grow(left ^ l, pencils + (l,), singles)
        grow(old, (), 0)
    visit(2, (3,))
    test(not bad and set(counts) == set(range(3, 9)), 'small rank-three counterexample')
    print('strong ordered simple rank-three systems through eight points: %s; nonsupersolvable=0' %
          sorted(counts.items()))


CHANGES = {
    'v0': ('1, 0, 0', '1, 0, 3'), 'v1': ('0, 1, 0', '1, 1, 0'), 'v2': ('0, 0, 1', '0, 2, 1'),
    'v3': ('1, 0, 1', '1, 0, 2'), 'v4': ('0, 1, 1', '0, 1, 3'), 'v5': ('0, 1, 2', '1, 1, 2'),
    'v6': ('1, 1, 0', '1, 1, 3'), 'v7': ('2, 1, 0', '2, 1, 1'), 'v8': ('1, 1, 1', '1, 1, 3'),
    'add': ('c ^= a', 'c |= a'), 'red': ('a ^= 7', 'a ^= 5'), 'minor': ('y[0], z[1]', 'y[0], z[2]'),
    'rk': ('min(sz(s), 2)', 'min(sz(s), 1)'), 'fl': ('> r[s]', '>= r[s]'),
    'mu': ('-sum', 'sum'), 'mod': ('r[x & y]', 'r[x | y]'), 'cover': ('+ 1', '+ 2'),
    'circ': ('== sz(s) - 1', '< sz(s) - 1'), 'big': ('>= 4', '> 4'),
    'skip': ('== max', '== min'), 'wit': ('< max', '< min'),
    'coloop': ('+ ((s >> 9) & 1)', '+ 0'), 'fano': ('ids[i]', 'i'),
    'area': (' - (e - a)', ' + (e - a)'), 'gl': ('a * d - b * c', 'a * d + b * c')
}


def mutations():
    lines = Path(__file__).read_bytes().decode('ascii').splitlines(keepends=True)
    flags = (['-B'] if sys.dont_write_bytecode else []) + (['-S'] if sys.flags.no_site else [])
    flags += ['-O'] * sys.flags.optimize
    with tempfile.TemporaryDirectory() as wd:
        for tag, (a, b) in CHANGES.items():
            ix = [i for i, s in enumerate(lines) if s.rstrip().endswith('# @' + tag)]
            test(len(ix) == 1 and lines[ix[0]].count(a) == 1, 'bad edit site ' + tag)
            trial = lines[:]
            trial[ix[0]] = trial[ix[0]].replace(a, b)
            f = Path(wd, 'case_' + tag + '.py')
            f.write_bytes(''.join(trial).encode('ascii'))
            res = subprocess.run([sys.executable] + flags + [str(f)], capture_output=True, cwd=wd)
            test(res.returncode == 73 and not res.stderr and b'INVALID ' in res.stdout, 'survivor/crash ' + tag)


if __name__ == '__main__':
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding='utf-8', newline='\n')
    try:
        test(sys.argv[1:] in ([], ['--mutate']), 'arguments')
        if sys.argv[1:]:
            mutations()
        controls(geom())
        small_orders()
    except Invalid as exc:
        print('INVALID ' + str(exc))
        sys.exit(73)
