"""Exact signed matching, class-algebra and block tests. Use --mutate for physical controls."""
import ast
import hashlib
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile
from collections import defaultdict
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(b, msg):
    if not b:
        raise ValueError(msg)


def sign(seq):
    inv = sum(a > b for i, a in enumerate(seq) for b in seq[i + 1:])
    return (-1) ** inv


def move(x, g):
    y = [0] * len(g)
    for i, j in enumerate(x):
        y[g[i]] = g[j]
    un = tuple(g[i] for i, j in enumerate(x) if i == j)
    return tuple(y), sign(un)


def cycles(g):
    seen = set()
    lens = []
    for v in range(len(g)):
        if v in seen:
            continue
        w = v
        n = 0
        while w not in seen:
            seen.add(w)
            n += 1
            w = g[w]
        if n > 1:
            lens.append(n)
    return tuple(sorted(lens))


def diagram(x, y):
    rem = set(range(len(x)))
    circ, paths = [], []
    while rem:
        stack = [min(rem)]
        sub = set()
        while stack:
            i = stack.pop()
            if i not in sub:
                sub.add(i)
                stack.extend((x[i], y[i]))
        rem -= sub
        nr = sum(x[i] == i for i in sub)
        nb = sum(y[i] == i for i in sub)
        if nr != nb:
            return None
        h = len(sub) // 2
        if nr and h:
            paths.append(h)
        if not nr and h > 1:
            circ.append(h)
    return tuple(sorted(circ)), tuple(sorted(paths))


def order(d):
    c, h = d
    return sum(c) - len(c) + sum(h), len(c) + len(h), len(h)


@lru_cache(None)
def parts(n, lim):
    if n == 0:
        return ((),)
    return tuple((a,) + b for a in range(1, min(n, lim) + 1) for b in parts(n - a, a))


def cells(a):
    return {(r, c) for r, size in enumerate(a) for c in range(size)}


@lru_cache(None)
def chi(a, mu):
    if not mu:
        return int(not a)
    s = len(cells(a)) - mu[0]
    total = 0
    outer = cells(a)
    for b in parts(s, s):
        inner = cells(b)
        if not inner <= outer:
            continue
        strip = outer - inner
        if any({(r+1, c), (r, c+1), (r+1, c+1)} <= strip for r, c in strip):
            continue
        grow = [min(strip)]
        seen = set()
        while grow:
            r, c = grow.pop()
            if (r, c) in strip and (r, c) not in seen:
                seen.add((r, c))
                grow.extend(((r+1, c), (r-1, c), (r, c+1), (r, c-1)))
        if seen == strip:
            ht = len({r for r, c in strip}) - 1
            total += (-1) ** ht * chi(b, mu[1:])
    return total


def dimension(a):
    s = cells(a)
    hookprod = 1
    for r, c in s:
        hookprod *= 1 + sum(i == r and j > c or j == c and i > r for i, j in s)
    return math.factorial(len(s)) // hookprod


def content(a, p):
    t = [0] * p
    for r, c in cells(a):
        t[(c - r) % p] += 1
    return tuple(t)


def rref(rows, p):
    pivots = {}
    for row in rows:
        v = [e % p for e in row]
        for k in sorted(pivots):
            if v[k]:
                v = [(a - v[k] * b) % p for a, b in zip(v, pivots[k])]
        j = next((i for i, a in enumerate(v) if a), None)
        if j is not None:
            inv = pow(v[j], -1, p)
            pivots[j] = [(a * inv) % p for a in v]
    return list(pivots.values())


def pairperm(n, pairs):
    q = list(range(n))
    for a, b in pairs:
        q[a], q[b] = b, a
    return tuple(q)


def cycperm(n, seq):
    q = list(range(n))
    for i, a in enumerate(seq):
        q[a] = seq[(i + 1) % len(seq)]
    return tuple(q)


def direction():
    for r in (2, 3):
        n = 2*r
        x = pairperm(n, ((i, i+1) for i in range(0, n, 2)))
        y = pairperm(n, ((i, (i+1) % n) for i in range(1, n, 2)))
        one = cycperm(n, list(range(0, n, 2)))
        two = cycperm(n, list(range(n-1, 0, -2)))
        actual = {g for g in itertools.permutations(range(n)) if cycles(g) == (r,) and move(x, g)[0] == y}
        check(actual == {one, two} and len(actual) == 2, 'two circle directions')
    for j in (1, 2, 3):
        n = 2*j + 1
        x = pairperm(n, ((i, i+1) for i in range(1, n-1, 2)))
        y = pairperm(n, ((i, i+1) for i in range(0, n-1, 2)))
        exact = cycperm(n, [0] + list(range(2*j, 0, -2)))
        actual = {g for g in itertools.permutations(range(n)) if cycles(g) == (j+1,) and move(x, g)[0] == y}
        check(actual == {exact}, 'unique forward path')
    x = pairperm(4, [(0, 1)])
    g = cycperm(4, [0, 3])
    y, q = move(x, g)
    check(q == -1 and y == pairperm(4, [(1, 3)]), 'negative path transport')
    for typ in ('circle', 'path'):
        j = 2 if typ == 'circle' else 1
        size = 2*j + int(typ == 'path')
        n = 2*size
        start = int(typ == 'path')
        reds, blues = [], []
        for off in (0, size):
            for i in range(start, size-1, 2):
                reds.append((off+i, off+i+1))
            for i in range(1-start, size-start, 2):
                blues.append((off+i, off+(i+1) % size))
        x, y = pairperm(n, reds), pairperm(n, blues)
        witnesses = []
        for g in itertools.permutations(range(n)):
            if cycles(g) == (2, 2) and move(x, g)[0] == y:
                witnesses.append(move(x, g)[1])
        count = 4 if typ == 'circle' else 1
        check(len(witnesses) == count and len(set(witnesses)) == 1, 'unordered repeated supports')


def char_projections(n, classes, p):
    # Integer group-algebra numerator of sum of the ordinary primitive central idempotents.
    out = {}
    for a in parts(n, n):
        row = out.setdefault(content(a, p), dict.fromkeys(classes, 0))
        for t in classes:
            full = t + (1,) * (n - sum(t))
            row[t] += dimension(a) * chi(a, full)
    denom = math.factorial(n)
    result = {}
    for tag, row in out.items():
        coeff = {}
        for t, val in row.items():
            gcd = math.gcd(val, denom)
            b = denom // gcd
            check(b % p != 0, 'p-integral block coefficient')
            coeff[t] = (val // gcd) * pow(b, -1, p) % p
        result[tag] = coeff
    return result


def run(m, k):
    n = 2*m + k
    base = pairperm(n, ((2*i, 2*i+1) for i in range(m)))
    perms = [(g, cycles(g)) for g in itertools.permutations(range(n))]
    transport = {}
    stab = []
    for g, typ in perms:
        y, q = move(base, g)
        transport.setdefault(y, (g, q))
        if y == base:
            stab.append((g, q))
    states = list(transport)
    index = {x: i for i, x in enumerate(states)}
    size = len(states)
    check(size*len(stab) == math.factorial(n), 'orbit size')
    remaining = set(range(size))
    columns, diagrams, reps = [], [], []
    while remaining:
        i = min(remaining)
        vals = {}
        ok = True
        for g, q in stab:
            y, s = move(states[i], g)
            j = index[y]
            entry = s*q
            if vals.setdefault(j, entry) != entry:
                ok = False
        remaining -= vals.keys()
        D = diagram(base, states[i])
        check(ok == (D is not None), 'stabilizer consistency')
        if ok:
            check(D not in diagrams, 'shape classifies orbit')
            columns.append(tuple(vals.get(j, 0) for j in range(size)))
            diagrams.append(D)
            reps.append(i)
    d = len(reps)
    unit = (1,) + (0,)*(d-1)
    check(diagrams[0] == ((), ()), 'base orbit first')
    trans = []
    for y in states:
        g, q = transport[y]
        tab = [None]*size
        for i, x in enumerate(states):
            z, t = move(x, g)
            tab[index[z]] = (i, q*t)
        trans.append(tab)

    def mat(col):
        return [tuple(col[i]*s for i, s in tab) for tab in trans]

    orbit = [mat(col) for col in columns]
    mult = []
    for a in orbit:
        row = []
        for b in columns:
            row.append(tuple(sum(a[j][r]*b[j] for j in range(size)) for r in reps))
        mult.append(row)
    check(all(mult[i][j] == mult[j][i] for i in range(d) for j in range(d)), 'all orbital commutators')

    def mul(a, b, p=0):
        z = [0]*d
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                if x and y:
                    for l, coeff in enumerate(mult[i][j]):
                        z[l] += x*y*coeff
        return tuple(i % p if p else i for i in z)

    def full(v):
        return [tuple(sum(v[i]*orbit[i][j][r] for i in range(d)) for r in range(size)) for j in range(size)]

    def classes_at(x):
        a = defaultdict(lambda: [0]*size)
        b = defaultdict(lambda: [0]*size)
        single = [i for i in range(n) if x[i] == i]
        for g, typ in perms:
            y, q = move(x, g)
            a[typ][index[y]] += q
            if all(g[i] == i for i in single):
                b[typ][index[y]] += q
        return a, b

    swaps = []
    for l in range(n-1):
        g = pairperm(n, [(l, l+1)])
        act = [move(x, g) for x in states]
        swaps.append([(index[y], q) for y, q in act])
    fingerprints = {p: hashlib.sha256() for p in (3, 5)}

    def inspect(matrix):
        for action in swaps:
            for j, (jj, s) in enumerate(action):
                left, right = matrix[j], matrix[jj]
                check(all(t * left[i] == s * right[ii] for i, (ii, t) in enumerate(action)), 'equivariance')
        for p, digest in fingerprints.items():
            for column in matrix:
                digest.update(bytes(t % p for t in column))

    raw = classes_at(base)
    images = []
    probes = {0, size//2, size-1}
    more = {i: classes_at(states[i]) for i in probes}
    for f, classes in enumerate(raw):
        vectors = {}
        for typ, col in classes.items():
            z = tuple(col[r] for r in reps)
            matrix = full(z)
            check(all(list(matrix[i]) == more[i][f][typ] for i in probes), 'direct translated class action')
            check(matrix == mat(col), 'all entries signed class expansion')
            inspect(matrix)
            vectors[typ] = z
        images.append(vectors)
    target, source = images
    tri = []
    diagonal = []
    for i, (c, h) in enumerate(diagrams):
        left, right = target[tuple(j+1 for j in h)], source[c]
        z = mul(left, right)
        zmat = full(z)
        inspect(zmat)
        lm, rm = full(left), full(right)
        for j in range(size):
            supp = [(w, a) for w, a in enumerate(rm[j]) if a]
            check(all(zmat[j][r] == sum(lm[w][r]*a for w, a in supp) for r in range(size)), 'matrix product')
        check(abs(z[i]) == 2 ** len(c), 'circle diagonal')
        for l, a in enumerate(z):
            if a and i != l:
                check(order(diagrams[l]) < order((c, h)), 'strict triples')
        tri.append(z)
        diagonal.append(z[i])
    out = []
    for p in (3, 5):
        check(len(rref(tri, p)) == d, 'triangular span mod p')
        both = [mul(a, b, p) for a in target.values() for b in source.values()]
        check(len(rref(both, p)) == d, 'full center image')
        for z in tri:
            check(all(x % p == y % p for x, y in zip(z, mul(z, unit, p))), 'reduction')
        blocks = []
        for t, algebra in ((n, target), (2*m, source)):
            projs = {}
            for tag, coeff in char_projections(t, algebra, p).items():
                projs[tag] = tuple(sum(c*algebra[typ][i] for typ, c in coeff.items()) % p for i in range(d))
            for x, a in projs.items():
                check(mul(a, a, p) == a, 'block idempotence')
                check(all(not any(mul(a, b, p)) for y, b in projs.items() if y != x), 'block orthogonality')
            check(tuple(sum(row[i] for row in projs.values()) % p for i in range(d)) == unit, 'sum of blocks')
            blocks.append(projs)
        pred = defaultdict(list)
        for lam in parts(n, n):
            if sum(v % 2 for v in lam) != k:
                continue
            prev = tuple(v-v%2 for v in lam if v > 1)
            tags = content(lam, p), content(prev, p)
            odd = [0]*p
            for r, v in enumerate(lam):
                if v % 2:
                    odd[(v - 1 - r) % p] += 1
            check(tuple(b-a for b, a in zip(*tags)) == tuple(odd), 'odd endpoint residue')
            pred[tags].append(lam)
        if (p, m, k) == (3, 1, 3):
            fiber = [a for (b, c), vals in pred.items() if all(x-y == 1 for x, y in zip(b, c)) for a in vals]
            check(fiber == [(2, 1, 1, 1)], 'no-zero boundary')
        dims = []
        for b, v in blocks[0].items():
            for a, w in blocks[1].items():
                e = mul(v, w, p)
                ordinary = pred.get((b, a), [])
                check(bool(ordinary) == any(e), 'nonvanishing')
                if not any(e):
                    continue
                check(mul(e, e, p) == e, 'corner projection')
                module_rank = len(rref(full(e), p))
                check(module_rank == sum(dimension(x) for x in ordinary), 'rank of projected module')
                basis = [tuple(int(j == i) for j in range(d)) for i in range(d)]
                corner = rref([mul(e, a0, p) for a0 in basis], p)
                check(len(corner) == len(ordinary), 'ordinary constituent count')
                power = p
                while power < len(corner):
                    power *= p
                ghosts = []
                for a0 in corner:
                    y = e
                    for _ in range(power):
                        y = mul(y, a0, p)
                    ghosts.append(y)
                check(len(rref(ghosts, p)) == 1, 'stable Frobenius image dimension')
                idem = set()
                for coeff in itertools.product(range(p), repeat=len(corner)):
                    z = tuple(sum(c*t[i] for c, t in zip(coeff, corner)) % p for i in range(d))
                    if mul(z, z, p) == z:
                        idem.add(z)
                check(idem == {e, (0,)*d}, 'corner idempotents')
                dims.append((b, a, module_rank, len(corner), len(corner)-1))
        check(sum(t[2] for t in dims) == size, 'total rank')
        out.append((p, dims))
    print('m,k=%d,%d size=%d commutant=%d diag=%s' % (m, k, size, d, diagonal))
    print('  reduced class and product matrices:', [fingerprints[p].hexdigest() for p in (3, 5)])
    for p, values in out:
        print('  p=%d (target,source,module-rank,corner-dim,radical-dim)=%s' % (p, values))


def smoke():
    check(sign((1, 0, 2)) == -1 and sign((0, 1)) == 1, 'sign parity')
    check(cycles((1, 0, 2)) == (2,), 'cycle type')
    check(move((0, 1), (1, 0)) == ((0, 1), -1), 'singleton sign')
    check(diagram((1, 0, 3, 2), (2, 3, 0, 1)) == ((2,), ()), 'circle size')
    check(diagram((1, 0, 2), (0, 2, 1)) == ((), (1,)), 'path size')
    check(diagram((1, 0, 2, 3), (0, 1, 3, 2)) is None, 'bad endpoints')
    check(order(((3, 2), (1,))) == (4, 3, 1), 'triple')
    check(set(parts(3, 3)) == {(3,), (2, 1), (1, 1, 1)}, 'partitions')
    check(chi((2, 1), (3,)) == -1 and chi((2, 2), (4,)) == 0, 'hook sign')
    check(dimension((3, 2, 1)) == 16, 'hook dimension')
    check(content((2, 1, 1, 1), 3) == (2, 2, 1), 'cell residues')
    check(rref([(0, 2), (0, 1)], 3) == [[0, 1]], 'modular elimination')
    check(len(rref([(1, 1), (1, 2)], 3)) == 2, 'modular pivots')
    check(cycperm(3, [0, 2, 1]) == (2, 0, 1), 'cycle direction')
    check(pairperm(4, [(1, 3)]) == (0, 3, 2, 1), 'matching involution')
    check(char_projections(2, [(), (2,)], 3)[(1, 1, 0)] == {(): 2, (2,): 2}, 'block fractions')


# Physical controls
def mutations():
    return [
        ('return (-1) ** inv', 'return 1 ** inv'),
        ('if n > 1:', 'if n > 2:'),
        ('return tuple(y), sign(un)', 'return tuple(y), 1'),
        ('if nr != nb:', 'if nr == nb:'),
        ('h = len(sub) // 2', 'h = (len(sub) + 1) // 2'),
        ('if not nr and h > 1:', 'if not nr and h > 2:'),
        ('sum(c) - len(c) + sum(h)', 'sum(c) + len(c) + sum(h)'),
        ('len(c) + len(h), len(h)', 'len(c) + len(h), len(c)'),
        ('min(n, lim) + 1', 'min(n, lim) + 0'),
        ('total += (-1) ** ht', 'total += 1 ** ht'),
        ('if seen == strip:', 'if seen != strip:'),
        ('hookprod *= 1 + sum', 'hookprod *= 2 + sum'),
        ('t[(c - r) % p]', 't[(r - c) % p]'),
        ('(a - v[k] * b) % p', '(a + v[k] * b) % p'),
        ('inv = pow(v[j], -1, p)', 'inv = 1'),
        ('seq[(i + 1)', 'seq[(i - 1)'),
        ('q[a], q[b] = b, a', 'q[a], q[b] = a, b'),
        ('row[t] += dimension(a)', 'row[t] -= dimension(a)'),
        ('(val // gcd) * pow', '(val // gcd + 1) * pow'),
        ('2 ** len(c)', '3 ** len(c)'),
        ('entry = s*q', 'entry = s'),
        ('a[typ][index[y]] += q', 'a[typ][index[y]] += 1'),
        ('sum(v % 2 for v in lam) != k', 'sum(v % 2 for v in lam) != k + 1'),
        ('odd[(v - 1 - r) % p]', 'odd[(v - r) % p]'),
        ('z[l] += x*y*coeff', 'z[l] -= x*y*coeff'),
    ]


def physical():
    data = pathlib.Path(__file__).read_bytes()
    front, tail = data.decode('ascii').split('# Physical controls\n', 1)
    with tempfile.TemporaryDirectory() as loc:
        for i, (old, new) in enumerate(mutations(), 1):
            check(front.count(old) == 1, 'nonunique mutation anchor ' + str(i))
            changed = front.replace(old, new) + '# Physical controls\n' + tail
            check(sum(a != b for a, b in zip(data.decode('ascii').splitlines(), changed.splitlines())) == 1,
                  'not exactly one physical line')
            target = pathlib.Path(loc, 'mutant_%02d.py' % i)
            target.write_bytes(changed.encode('ascii'))
            receipts = []
            for flags in (['-B', '-S'], ['-B', '-S', '-O']):
                proc = subprocess.run([sys.executable] + flags + [str(target)], capture_output=True)
                check(proc.returncode != 0 and b'ValueError:' in proc.stderr, 'mutant survived ' + str(i))
                receipts.append(proc.stderr.split(b'ValueError:')[-1].strip().decode('ascii'))
            check(receipts[0] == receipts[1], 'mode-dependent mutant')
            print('M%02d %s %s' % (i, hashlib.sha256(target.read_bytes()).hexdigest(), receipts[0]))


def main():
    source = pathlib.Path(__file__).read_bytes()
    s = source.decode('ascii')
    check(b'\r' not in source and source.endswith(b'\n'), 'text encoding')
    check(max(map(len, s.splitlines())) <= 115, 'line limit')
    mod = ast.parse(s)
    check(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(mod)), 'operator')
    check(not any(isinstance(n, ast.Constant) and type(n.value).__name__ == 'float' for n in ast.walk(mod)),
          'numeric literal')
    smoke()
    direction()
    for m, k in ((0, 0), (0, 3), (1, 3), (2, 0), (2, 2), (2, 3), (3, 0), (3, 1)):
        run(m, k)
    if sys.argv[1:] == ['--mutate']:
        physical()
    print('PASS')


if __name__ == '__main__':
    main()
