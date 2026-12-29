"""Exact Bass multiplicities and degree-one obstructions for finite posets."""
import sys
import itertools
import json
import gzip
import hashlib
import math
import subprocess
import tempfile
from pathlib import Path
from fractions import Fraction
from functools import lru_cache
from collections import Counter

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(test, label):
    if not test:
        raise RuntimeError(label)


def bits(m):
    while m:
        b = m & -m
        yield b.bit_length() - 1
        m ^= b


def closure(n, edges):
    up = [1 << i for i in range(n)]
    for a, b in edges:
        up[a] |= 1 << b
    for k in range(n):
        for i in range(n):
            if up[i] & (1 << k):
                up[i] |= up[k]
    return tuple(up)


def down(up):
    return tuple(sum(1 << i for i, u in enumerate(up) if u & (1 << j)) for j in range(len(up)))


def minima(mask, dn):
    return tuple(i for i in bits(mask) if (dn[i] & mask) == 1 << i)


def witnesses(up):
    n = len(up)
    allv = (1 << n) - 1
    dn = down(up)
    for x in range(n):
        if len(minima(up[x] ^ (1 << x), dn)) != 1:
            continue
        outside = allv ^ dn[x]
        lo = allv
        for z in bits(outside):
            lo &= dn[z]
        b, = minima(lo, up)
        if dn[x] & (1 << b):
            yield (x, b, outside)


def rank(cols, p):
    piv = {}
    for c in cols:
        v = {i: a for i, a in c.items() if a}
        if p:
            v = {i: a % p for i, a in v.items() if a % p}
        while v:
            k = min(v)
            if k not in piv:
                piv[k] = v
                break
            w = piv[k]
            a, b = w[k], v[k]
            v = {i: v.get(i, 0) * a - w.get(i, 0) * b for i in v.keys() | w.keys()}
            if p:
                v = {i: z % p for i, z in v.items() if z % p}
            else:
                g = math.gcd(*v.values()) or 1
                v = {i: z // g for i, z in v.items() if z}
    return len(piv)


def bar(up, module, p, cap=None):
    # module is a convex thin support with identity on all surviving arrows.
    # Hom against each P(y); boundary on the dual chain spaces via deletion.
    n = len(up)
    chains = [(x,) for x in bits(module)]
    levels = []
    while chains:
        levels.append(chains)
        if cap is not None and len(levels) == cap + 2:
            break
        chains = [c + (z,) for c in chains for z in bits(up[c[-1]] ^ (1 << c[-1]))]
    ans = [0] * len(levels)
    for y in range(n):
        prev = {}
        ranks = [0]
        dims = []
        for j, lvl in enumerate(levels):
            cells = [c for c in lvl if up[y] & (1 << c[-1])]
            if j:
                cols = []
                for c in cells:
                    col = {}
                    for i in range(j + 1):
                        key = c[:i] + c[i + 1:]
                        if key in prev:
                            col[prev[key]] = (-1) ** i
                    cols.append(col)
                ranks.append(rank(cols, p))
            dims.append(len(cells))
            prev = {c: i for i, c in enumerate(cells)}
        ranks.append(0)
        for j, size in enumerate(dims):
            ans[j] += size - ranks[j] - ranks[j + 1]
    if cap is not None:
        return ans[:cap + 1]
    while ans and not ans[-1]:
        ans.pop()
    return ans


def table(up, p):
    return [bar(up, 1 << x, p) for x in range(len(up))]


@lru_cache(maxsize=32768)
def micro(faces, p):
    dims = Counter()
    diffs = {}
    loc = {m: i for i, m in enumerate(faces)}
    for m in faces:
        size = bin(m).count('1')
        dims[size] += 1
        col = {}
        for j, v in enumerate(bits(m)):
            f = m ^ (1 << v)
            if f in loc:
                col[loc[f]] = (-1) ** j
        diffs.setdefault(size, []).append(col)
    ranks = {j: rank(c, p) for j, c in diffs.items()}
    return tuple((j, k - ranks[j] - ranks.get(j + 1, 0)) for j, k in dims.items()
                 if k != ranks[j] + ranks.get(j + 1, 0))


def taylor(up, p):
    # Dual Taylor coresolution of each P(y); cancel equal-meet blocks via the socle.
    n = len(up)
    dn = down(up)
    full = (1 << n) - 1
    top, = minima(full, up)
    out = [Counter() for i in up]
    idx = {v: k for k, v in enumerate(dn)}
    for y in range(n):
        coat = minima(full ^ up[y], up)
        mt = [full]
        for a in coat:
            mt.extend([s & dn[a] for s in mt])
        groups = {}
        for m, v in enumerate(mt):
            groups.setdefault(idx[v], []).append(m)
        for z, masks in groups.items():
            for j, v in micro(tuple(masks), p):
                out[z][j] += v
    return [[h[j] for j in range(max(h) + 1)] for h in out]


def subsets_lattice(elements):
    return closure(len(elements), [(i, j) for i, a in enumerate(elements)
                                   for j, b in enumerate(elements) if a != b and a & b == a])


def diamond(k):
    return closure(k + 2, [(0, i) for i in range(1, k + 1)] + [(i, k + 1) for i in range(1, k + 1)])


def pentagon():
    return closure(5, [(0, 1), (0, 2), (1, 4), (2, 3), (3, 4)])


def grids():
    pg = [0] + [1 << i for i in range(7)]
    pg += sorted({(1 << (a - 1)) | (1 << (b - 1)) | (1 << ((a ^ b) - 1))
                  for a in range(1, 8) for b in range(a + 1, 8)})
    pg += [127]
    eq = []
    pairs = list(itertools.combinations(range(4), 2))
    for m in range(64):
        cls = [{i} for i in range(4)]
        for k in bits(m):
            a, b = pairs[k]
            for c in cls:
                if a in c:
                    x = c
                if b in c:
                    y = c
            if x != y:
                x.update(y)
                cls.remove(y)
        z = sum(1 << k for k, (a, b) in enumerate(pairs) if any(a in c and b in c for c in cls))
        if z == m:
            eq.append(m)
    # Coordinate order on right-bracketing functions.
    br = [r for r in itertools.product(*(range(i, 4) for i in range(4)))
          if all(r[j] <= r[i] for i in range(4) for j in range(i, r[i] + 1))]
    tam = closure(len(br), [(i, j) for i, a in enumerate(br) for j, b in enumerate(br)
                            if a != b and all(x <= y for x, y in zip(a, b))])
    polygon = [0] + [1 << i for i in range(6)] + [(1 << i) | (1 << ((i + 1) % 6)) for i in range(6)] + [63]
    return [subsets_lattice(pg), subsets_lattice(eq), tam, subsets_lattice(polygon)]


def oracle():
    a = pentagon()
    need(a == (31, 18, 28, 24, 16), 'closure')
    need(down(a) == (1, 3, 5, 13, 31), 'dual')
    need(list(bits(26)) == [1, 3, 4], 'bit traversal')
    need(minima(30, down(a)) == (1, 2), 'minimal elements')
    need(list(witnesses(a)) == [(2, 0, 26)], 'pentagon obstruction')
    dy = diamond(3)
    need(len(list(witnesses(dy))) == 3, 'diamond obstructions')
    need(not list(witnesses(diamond(2))), 'Boolean obstruction')
    configs = [a, dy, diamond(2), diamond(6)] + grids()
    need([len(x) for x in configs] == [5, 5, 4, 8, 16, 15, 14, 14], 'size')
    # This at most one nonzero coefficient per row precondition does not hold in general.
    for p in (0, 2, 3):
        need(rank([{0: 1, 1: 1}, {0: 1, 1: -1}], p) == 2 - (p == 2), 'torsion')
        need(rank([{0: 6}], p) == int(p == 0), 'initial reduction')
        need(rank([{0: 1}, {0: 1}, {}], p) == 1, 'elimination')
        need(micro((3, 5, 6, 7), p) == ((2, 2),), 'reduced triangle skeleton')
        for up in configs:
            t = taylor(up, p)
            need(table(up, p) == t, 'Taylor vs bar')
            dn = down(up)
            for x, b, outside in witnesses(up):
                support = up[b] & dn[x]
                need(bar(up, support, p, 1) == [0, 0], 'interval obstruction')
                need(t[x][1] > 0, 'occurrence')
                need((up[b] & ~dn[x]) == outside, 'kernel support')
    nonlat = closure(8, [(0, 1), (0, 3), (1, 2), (1, 6), (2, 4),
                         (3, 4), (3, 5), (4, 7), (5, 6), (6, 7)])
    rows = table(nonlat, 0)
    need(rows == table(nonlat, 2), 'nonlattice')
    for p in (0, 2, 3):
        for u in (a, dy, nonlat):
            need(compare_minimal(u, p) == table(u, p), 'minimal differential vs Bass')
        injectives = [bar(nonlat, m, p) for m in down(nonlat)]
        need(all(len(s) == len(h) and not any(s[:-1] + h[:-1]) for s, h in zip(rows, injectives)),
             'grade and projective dimension of nonlattice injectives')
    return configs, rows


def distributive(up):
    dn = down(up)
    joins = {m: i for i, m in enumerate(up)}
    meets = {m: i for i, m in enumerate(dn)}
    for a in range(len(up)):
        ma = [meets[dn[a] & x] for x in dn]
        for b in range(len(up)):
            for c in range(b):
                j = joins[up[b] & up[c]]
                if ma[j] != joins[up[ma[b]] & up[ma[c]]]:
                    return False
    return True


def census(folder):
    expected = (1, 1, 2, 5, 15, 53, 222, 1078, 5994, 37622, 262776)
    for n in range(2, 13):
        count = bad = 0
        h = hashlib.sha256()
        with gzip.open(Path(folder).joinpath('lat%d.gz' % n), 'rb') as f:
            for line in f:
                u = closure(n, json.loads(line))
                wit = next(witnesses(u), None)
                need(distributive(u) == (wit is None), 'direct distributivity law')
                if wit is not None:
                    bad += 1
                # All complete Bass profiles, not just first-degree shapes.
                q = taylor(u, 0)
                for p in (2, 3):
                    need(q == taylor(u, p), 'census characteristic discrepancy')
                if wit is not None:
                    need(q[wit[0]][1] > 0, 'witness occurrence in census')
                h.update((str(q) + '\n').encode('ascii'))
                count += 1
        need(count == expected[n - 2], 'catalogue size')
        print(n, count, bad, h.hexdigest(), flush=True)


def mutations():
    rules = [
        ('        m ^= b',
         '        m = 0'),
        ('    up = [1 << i for i in range(n)]',
         '    up = [0 for i in range(n)]'),
        ('        up[a] |= 1 << b',
         '        up[b] |= 1 << a'),
        ('                up[i] |= up[k]',
         '                up[k] |= up[i]'),
        ('if u & (1 << j))',
         'if i == j)'),
        ('(dn[i] & mask) == 1 << i',
         '(dn[i] & mask) == mask'),
        ('    allv = (1 << n) - 1',
         '    allv = (1 << n) - 2'),
        ('minima(up[x] ^ (1 << x), dn)',
         'minima(up[x], dn)'),
        ('        outside = allv ^ dn[x]',
         '        outside = allv ^ up[x]'),
        ('            lo &= dn[z]',
         '            lo &= up[z]'),
        ('        b, = minima(lo, up)',
         '        b, = minima(lo, dn)'),
        ('if dn[x] & (1 << b):',
         'if not dn[x] & (1 << b):'),
        ('v.items() if a % p',
         'v.items() if a'),
        ('                piv[k] = v',
         '                piv[k] = {k: 1}'),
        ('        ranks = [0]',
         '        ranks = [1]'),
        ('if up[y] & (1 << c[-1])',
         'if up[c[-1]] & (1 << y)'),
        ('for i in range(j + 1):',
         'for i in range(j):'),
        ('col[prev[key]] = (-1) ** i',
         'col[prev[key]] = 1'),
        ('            prev = {c: i for i, c in enumerate(cells)}',
         '            prev = {}'),
        ('size - ranks[j] - ranks[j + 1]',
         'size + ranks[j] - ranks[j + 1]'),
        ('        return ans[:cap + 1]',
         '        return ans[:cap]'),
        ('bar(up, 1 << x, p) for x',
         'bar(up, up[x], p) for x'),
        ("        size = bin(m).count('1')",
         "        size = bin(m).count('1') + 1"),
        ('            f = m ^ (1 << v)',
         '            f = m | (1 << v)'),
        ('col[loc[f]] = (-1) ** j',
         'col[loc[f]] = 1'),
        ('        coat = minima(full ^ up[y], up)',
         '        coat = minima(full ^ up[y], dn)'),
        ('        mt = [full]',
         '        mt = [1]'),
        ('mt.extend([s & dn[a] for s in mt])',
         'mt.extend([s & up[a] for s in mt])'),
        ('            groups.setdefault(idx[v], []).append(m)',
         '            groups.setdefault(y, []).append(m)'),
        ('                out[z][j] += v',
         '                out[z][j] = v'),
        ('range(a + 1, 8)',
         'range(a + 1, 6)'),
        ('all(r[j] <= r[i]',
         'all(r[j] < r[i]'),
    ]
    raw = Path(__file__).read_bytes()
    code, tests = raw.split(b'def mutations():', 1)
    flags = ['-B', '-S'] + ['-O'] * sys.flags.optimize
    with tempfile.TemporaryDirectory() as tmp:
        for k, (before, after) in enumerate(rules):
            a, b = before.encode('ascii'), after.encode('ascii')
            need(code.count(a) == 1, 'edit-site ' + str(k))
            path = Path(tmp).joinpath('mut%d.py' % k)
            path.write_bytes(code.replace(a, b) + b'def mutations():' + tests)
            proc = subprocess.run([sys.executable] + flags + [str(path)], capture_output=True, timeout=20)
            need(proc.returncode != 0 and b'SyntaxError' not in proc.stderr, 'survivor ' + str(k))
    print('physical one-line mathematical mutants killed:', len(rules))

def kupisch(n):
    def gen(a):
        if len(a) == n:
            if a[-1] <= a[0] + 1 and a == min(a[k:] + a[:k] for k in range(n)):
                yield a
        else:
            for z in range(max(a[0], a[-1] - 1), min(2 * n, a[0] + n - len(a)) + 1):
                yield from gen(a + (z,))
    for i in range(1, n + 2):
        yield from gen((i,))


def serial(c):
    n = len(c)

    def chain(i, size):
        seq = []
        seen = set()
        while size:
            s = (i, size)
            if s in seen:
                return None
            seen.add(s)
            seq.append(s)
            i, size = (i + size) % n, c[i] - size
        return seq

    def grd(seq):
        old = 0
        for j, (u, size) in enumerate(seq):
            dim = sum(1 for v in range(n) for k in range(c[v]) if (v + k) % n == u)
            rk = sum(1 for v in range(n) for k in range(c[v] - size) if (v + k) % n == u)
            if dim > old + rk:
                return j
            old = rk
        raise ArithmeticError('empty extension profile')

    ps = [chain(i, 1) for i in range(n)]
    if None in ps:
        return (1, 0, 0)
    gs = [grd(s) for s in ps]
    if any(len(s) - 1 != g for s, g in zip(ps, gs)):
        return (1, 1, 0)
    inj = [max((size, i) for i in range(n) for size in range(1, c[i] + 1)
               if (i + size - 1) % n == j) for j in range(n)]
    for j, (size, i) in enumerate(inj):
        for k in range(size):
            if grd(chain((i + k) % n, size - k)) != gs[j]:
                return (1, 1, 0)
    need(all(len(chain(i, size)) - 1 == gs[j] for j, (size, i) in enumerate(inj)), 'serial counterexample')
    return (1, 1, 1)


def nakayama():
    for n in range(2, 12):
        totals = [0, 0, 0]
        for c in kupisch(n):
            for j, z in enumerate(serial(c)):
                totals[j] += z
        print(n, totals, flush=True)


def minimal_complex(up, y, p):
    # Injective bar complex of P(y), sparse differentials keyed (target, source).
    n = len(up)
    lv = [[(v,) for v in bits(up[y])]]
    while lv[-1]:
        lv.append([(w,) + c for c in lv[-1] for w in range(n) if w != c[0] and up[w] & (1 << c[0])])
    lv.pop()
    maps = []
    for j in range(len(lv) - 1):
        edges = {}
        pre = set(lv[j])
        for v in lv[j + 1]:
            for k in range(len(v)):
                u = v[:k] + v[k + 1:]
                if u in pre:
                    edges[v, u] = (-1) ** k
        maps.append(edges)

    def norm(z):
        return z % p if p else z

    for j, d in enumerate(maps):
        while True:
            pivot = next(((v, u) for (v, u), z in d.items() if u[0] == v[0] and norm(z)), None)
            if pivot is None:
                break
            v, u = pivot
            a = d[v, u]
            inv = pow(a % p, -1, p) if p else Fraction(a.denominator, a.numerator)
            col = [(t, z) for (t, s), z in d.items() if s == u and t != v]
            row = [(s, z) for (t, s), z in d.items() if t == v and s != u]
            for t, b in col:
                for s, c in row:
                    z = norm(d.get((t, s), 0) - b * inv * c)
                    if z:
                        d[t, s] = z
                    else:
                        d.pop((t, s), None)
            for key in [e for e in d if e[0] == v or e[1] == u]:
                del d[key]
            if j:
                old = maps[j - 1]
                for key in [e for e in old if e[0] == u]:
                    del old[key]
            if j + 1 < len(maps):
                nxt = maps[j + 1]
                for key in [e for e in nxt if e[1] == v]:
                    del nxt[key]
            lv[j].remove(u)
            lv[j + 1].remove(v)
    for j, d in enumerate(maps):
        need(all(a[0] != b[0] and up[a[0]] & (1 << b[0]) for a, b in d), 'minimality and direction')
        if j:
            comp = Counter()
            for (t, v), z in d.items():
                for (w, s), b in maps[j - 1].items():
                    if v == w:
                        comp[t, s] += z * b
            need(not any(norm(z) for z in comp.values()), 'complex condition')
    for v in range(n):
        active = [[c for c in row if up[v] & (1 << c[0])] for row in lv]
        ranks = [int(bool(up[y] & (1 << v)))]
        for j, d in enumerate(maps):
            dst = {t: k for k, t in enumerate(active[j + 1])}
            cols = [{dst[t]: z for (t, s), z in d.items() if s == c and t in dst} for c in active[j]]
            if not p:
                for col in cols:
                    mul = math.lcm(*(z.denominator for z in col.values()))
                    for key, z in col.items():
                        col[key] = int(z * mul)
            ranks.append(rank(cols, p))
        ranks.append(0)
        need(all(len(r) == ranks[j] + ranks[j + 1] for j, r in enumerate(active)), 'pointwise exactness')
    return lv, maps


def compare_minimal(up, p):
    terms = [Counter() for z in up]
    for y in range(len(up)):
        lv, maps = minimal_complex(up, y, p)
        for j, vs in enumerate(lv):
            for v in vs:
                terms[v[0]][j] += 1
    return [[cs[j] for j in range(max(cs) + 1)] for cs in terms]


def main():
    if sys.argv[1:] == ["--nakayama"]:
        nakayama()
        return
    if len(sys.argv) == 3 and sys.argv[1] == '--census':
        census(sys.argv[2])
        return
    configs, rows = oracle()
    print('poset sizes:', [len(x) for x in configs])
    print('obstruction counts:', [len(list(witnesses(x))) for x in configs])
    print('pentagon Bass:', table(configs[0], 0))
    print('nonlattice Bass:', rows)
    if sys.argv[1:] == ['--mutate']:
        mutations()
    elif sys.argv[1:]:
        raise ValueError('unknown option')


if __name__ == '__main__':
    need(sys.version_info >= (3, 9), 'Python 3.9 required')
    main()
