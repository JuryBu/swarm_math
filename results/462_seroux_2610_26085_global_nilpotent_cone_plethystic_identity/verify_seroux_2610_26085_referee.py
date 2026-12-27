"""Independent finite audits. Run -B -S [ -O ] verify_r26_a1481_referee.py [--mutations]."""
import ast
import itertools as it
import math
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path


class Mismatch(Exception):
    pass


def eq(a, b, label):
    if a != b:
        raise Mismatch((label, a, b))


def parts(n, cap):
    if n == 0:
        yield ()
    for j in range(min(cap, n), 0, -1):
        for tail in parts(n - j, j):
            yield (j,) + tail


def ceilrat(a, b):
    return -((-a) // b)


def raw(h, w, d, emit=None):
    """Raw D, without x, edges, zonotopes, or orbit sorting. Original R_1=0 only."""
    s = len(w)
    n = sum(w)
    r = tuple(a - b for a, b in zip(w, w[1:] + (0,)))
    total = d + h * sum(i * (i + 1) * r[i] for i in range(s))
    groups = [[] for i in w]
    for bits in it.product((0, 1), repeat=s-1):
        if not any(bits):
            continue
        R = tuple(it.accumulate((0,) + bits))
        start = next(i for i, a in enumerate(R) if a)
        mass = sum(a * b for a, b in zip(R, r))
        lower = sum(a * (a - 1) * b for a, b in zip(R, r))
        upper = sum(a * (2*i+1-a) * r[i] for i, a in enumerate(R))
        lo = ceilrat(d * mass + n * h * lower, n)
        hi = (d * mass + n * h * upper) // n
        groups[start].append((R[start+1:], lo, hi))

    def descend(i, tail):
        if i == 0:
            d1 = total - sum((j + 2) * t for j, t in enumerate(tail))
            keep = int(r[0] != 0 or d1 >= 0)
            if keep and emit is not None:
                emit((d1,) + tail)
            return keep
        # All newly active regions have R_i=1. Intersect their raw D_i intervals.
        lo, hi = None, None
        for coeff, left, right in groups[i]:
            used = sum(a*b for a, b in zip(coeff, tail))
            left -= used
            right -= used
            lo = left if lo is None else max(left, lo)
            hi = right if hi is None else min(right, hi)
        if r[i] == 0:
            lo = max(lo, 0)
        return sum(descend(i-1, (v,) + tail) for v in range(lo, hi+1))

    return descend(s-1, ())


def cycles(w):
    """Enumerate actual permutations (not partitions of integers); aggregate fixed-set types."""
    groups = [tuple(j for j, x in enumerate(w) if x == p) for p in sorted(set(w))]
    hist = Counter()
    for choices in it.product(*(it.permutations(block) for block in groups)):
        perm = dict(zip(it.chain.from_iterable(groups), it.chain.from_iterable(choices)))
        unseen = set(perm)
        profile = []
        while unseen:
            j = min(unseen)
            size = 0
            p = w[j]
            while j in unseen:
                unseen.remove(j)
                size += 1
                j = perm[j]
            profile.append((p, size))
        hist[tuple(sorted(profile))] += 1
    return hist


def lattice(h, cycleset, d):
    """Enumerate fixed integer vectors using original-vertex cuts, not forest indices."""
    n = sum(p*l for p, l in cycleset)
    w = tuple(p for p, l in cycleset for _ in range(l))
    owner = tuple(i for i, (_, l) in enumerate(cycleset) for _ in range(l))
    ng = len(cycleset)
    bylast = [[] for _ in cycleset]
    for mask in range(1, (1 << len(w))-1):
        a = [i for i in range(len(w)) if mask & (1 << i)]
        b = [i for i in range(len(w)) if i not in a]
        radius = h * sum(min(w[i], w[j]) for i in a for j in b)
        center = d * sum(w[i] for i in a)
        top = max(owner[i] for i in a)
        row = tuple(sum(owner[i] == j for i in a) for j in range(top+1))
        bylast[top].append((row, ceilrat(center-n*radius, n), (center+n*radius)//n))
    bylast[-1].append((tuple(l for p, l in cycleset), d, d))

    def solve(tail):
        i = len(tail)
        if i == ng:
            return 1
        lo, hi = None, None
        for row, left, right in bylast[i]:
            used = sum(x*y for x, y in zip(row, tail))
            c = row[-1]
            low, high = ceilrat(left-used, c), (right-used)//c
            lo = low if lo is None else max(lo, low)
            hi = high if hi is None else min(hi, high)
        return sum(solve(tail+(v,)) for v in range(lo, hi+1))

    return solve(())


def det(rows):
    if not rows:
        return 1
    return sum(((-1)**i)*a*det(tuple(row[:i]+row[i+1:] for row in rows[1:]))
               for i, a in enumerate(rows[0]) if a)


@lru_cache(None)
def forest(h, cyc):
    """Standalone unspecialized translated-index formula, both d and coprime selector."""
    m = len(cyc)
    edges = list(it.combinations(range(m), 2))
    n = sum(p*l for p, l in cyc)
    totals = [0, 0]
    tree_weight = 0
    for k in range(m):
        for sel in it.combinations(edges, k):
            parent = list(range(m))

            def root(i):
                while i != parent[i]:
                    i = parent[i]
                return i

            cols = []
            for i, j in sel:
                a, b = root(i), root(j)
                if a == b or h == 0:
                    break
                parent[a] = b
                pi, li = cyc[i]
                pj, lj = cyc[j]
                mult = 2 * h * min(pi, pj)
                col = [0]*m
                col[i] = mult * lj
                col[j] = -mult * li
                cols.append(col)
            else:
                # GCD of ALL maximal minors, including the 0 x 0 minor.
                idx = 0
                for rows in it.combinations(range(m), k):
                    matrix = tuple(tuple(col[i] for col in cols) for i in rows)
                    idx = math.gcd(idx, det(matrix))
                blocks = defaultdict(list)
                for i in range(m):
                    blocks[root(i)].append(cyc[i])
                if len(blocks) == 1:
                    tree_weight += idx
                for d in range(2):
                    allowed = all(d * sum(p*l for p, l in group) % (n * math.gcd(*(l for p, l in group))) == 0
                                  for group in blocks.values())
                    if allowed:
                        totals[d] += idx
    if h:
        primitive = math.gcd(*(l for _, l in cyc)) == 1
        eq(totals[1], tree_weight if primitive else 0, ('tree', h, cyc))
    return tuple(totals), tree_weight


def geometry(h, w):
    if h:
        return tuple(raw(h, w, d) for d in range(2))
    # Elliptic input from semistable category; no use of Bozec Thm 3.1 at h=0.
    return (1, int(len(w) == 1))


def case(h, w, cut=True):
    ans = geometry(h, w)
    values = [0, 0]
    hist = cycles(w)
    order = math.prod(math.factorial(k) for k in Counter(w).values())
    eq(sum(hist.values()), order, ('group', w))
    for cyc, freq in hist.items():
        pair, wt = forest(h, cyc)
        if cut:
            eq(pair, tuple(lattice(h, cyc, d) for d in range(2)), ('cuts/forests', h, w, cyc))
        for d in range(2):
            values[d] += freq * pair[d]
    eq(tuple(values), tuple(order*z for z in ans), ('geometry/orbits', h, w))
    return ans


def add(a, b):
    return tuple(sorted(a + b, reverse=True))


def series(h, cap):
    types = [w for n in range(1, cap+1) for w in parts(n, n)]
    table = {w: case(h, w) for w in types}
    # Euler product, by multiplying (1-M)^(-e) as a truncated binomial series.
    prod = {(): 1}
    for w, (_, exp) in table.items():
        if not exp:
            continue
        nxt = dict(prod)
        for base, v in prod.items():
            for k in range(1, (cap-sum(base))//sum(w)+1):
                key = add(base, w*k)
                nxt[key] = nxt.get(key, 0) + v*math.comb(exp+k-1, k)
        prod = nxt
    # Separate literal Adams expansion followed by exp via homogeneous Euler recurrence.
    log = defaultdict(Q)
    for w, (_, exp) in table.items():
        for k in range(1, cap//sum(w)+1):
            log[add((), w*k)] += Q(exp, k)
    ex = {(): Q(1)}
    for w in types:
        count = Counter(w)
        v = Q(0)
        for t, coeff in log.items():
            tc = Counter(t)
            if not (tc-count):
                tail = tuple(sorted((count-tc).elements(), reverse=True))
                v += sum(t)*coeff*ex[tail]
        ex[w] = Q(v, sum(w))
        eq((prod[w], ex[w]), (table[w][0],)*2, ('plethysm', h, w))
    for a in range(1, cap+1):
        # Univariate Euler product AFTER specifying the bounded amplitude.
        one = [1]+[0]*cap
        for j in range(1, cap+1):
            e = sum(value[1] for w, value in table.items() if sum(w) == j and max(w) <= a)
            for _ in range(e):
                for n in range(j, cap+1):
                    one[n] += one[n-j]
        for n in range(1, cap+1):
            exp = sum(value[0] for w, value in table.items() if sum(w) == n and max(w) <= a)
            eq(one[n], exp, ('amplitude', h, a, n))
    for n in range(1, cap+1):
        ans = sum(table[(2,)+(1,)*(k-2)][1] * (table[(1,)*(n-k)][0] if n > k else 1)
                  for k in range(2, n+1))
        target = table[(2,)+(1,)*(n-2)][0] if n >= 2 else 0
        eq(ans, target, ('subregular', h, n))
    return len(types)


def small():
    # Asymmetric heights and nontrivial equal-height stabilizers from the outset.
    eq(case(1, (3, 2, 1)), (29, 20), 'asymmetric')
    eq(case(2, (1, 1)), (3, 2), 'weak-wall')
    eq(case(1, (2, 2, 1)), (16, 11), 'mixed')
    eq(case(0, (3,)), (1, 1), 'ell-one')
    eq(case(0, (2, 1)), (1, 0), 'ell-many')
    # Tree-weight scaling is checked on nonprimitive multisets without needing 18 original columns.
    cyc = ((1, 2), (2, 3), (4, 1))
    base = forest(1, cyc)[1]
    for k in (2, 3, 5):
        larger = tuple((p, k*l) for p, l in cyc)
        eq(forest(1, larger)[1], base*k**(len(cyc)-1), ('scaling', k))
    eq(series(1, 3), 6, 'small-series')


def polygon_witness(h, w, d):
    """Exact independent endpoint hull vs transformed raw D points, in two affine dimensions."""
    n = sum(w)
    r = [w[0]-w[1], w[1]-w[2], w[2]]
    raw_pts = []
    raw(h, w, d, raw_pts.append)
    mapped = set()
    for D in raw_pts:
        v = [sum(D[k] - h*k*r[k] for k in range(i, 3)) for i in range(3)]
        eq(sum(v), d, 'degree-map')
        mapped.add(tuple(v))
    vertices = set()
    for signs in it.product((-1, 1), repeat=3):
        v = [d*p for p in w]
        for (i, j), sign in zip(it.combinations(range(3), 2), signs):
            delta = sign*n*h*min(w[i:j+1])
            v[i] += delta
            v[j] -= delta
        vertices.add(tuple(v[:2]))

    def cross(u, v, z):
        return (v[0]-u[0])*(z[1]-u[1]) - (v[1]-u[1])*(z[0]-u[0])

    def chain(seq):
        arc = []
        for z in seq:
            while len(arc) > 1 and cross(arc[-2], arc[-1], z) <= 0:
                arc.pop()
            arc.append(z)
        return arc[:-1]

    vertices = sorted(vertices)
    hull = chain(vertices) + chain(reversed(vertices))
    boxes = [range(ceilrat(min(x[j] for x in hull), n), 1 + max(x[j] for x in hull)//n) for j in (0, 1)]
    actual = set()
    for i, j in it.product(*boxes):
        v = (i, j, d-i-j)
        if all(w[k] != w[k+1] or v[k] >= v[k+1] for k in (0, 1)):
            if all(cross(x, y, (n*i, n*j)) >= 0 for x, y in zip(hull, hull[1:]+hull[:1])):
                actual.add(v)
    eq(mapped, actual, ('closed polygon', h, w, d))


def run():
    small()
    for h, d, w in it.product((1, 2), (0, 1), ((3, 2, 1), (2, 2, 1), (2, 1, 1), (1, 1, 1))):
        polygon_witness(h, w, d)
    profiles = 0
    for h, cap in ((0, 5), (1, 5), (2, 4), (3, 4)):
        profiles += series(h, cap)
    for h, w in ((2, (3, 2, 1)), (1, (2, 2, 1, 1)), (2, (2, 2, 2)), (4, (4, 2, 1))):
        case(h, w)
    print('OK profiles=%d extra=4 endpoint-hulls=16 genera=1,2,3,4,5' % profiles)


# All substitutions affect functional statements, never a test oracle or constant expected answer.
CHANGES = (
    ('i * (i + 1) * r[i]', 'i * i * r[i]'),
    ('a * (a - 1) * b', 'a * a * b'),
    ('(2*i+1-a)', '(2*i+2-a)'),
    ('d * mass + n * h * lower', 'n * h * lower'),
    ('d * mass + n * h * upper', 'n * h * upper - d * mass'),
    ('r[0] != 0 or d1 >= 0', 'r[0] != 0 or d1 > 0'),
    ('lo = max(lo, 0)', 'lo = max(lo, 1)'),
    ('max(left, lo)', 'min(left, lo)'),
    ('min(right, hi)', 'max(right, hi)'),
    ('range(lo, hi+1))', 'range(lo, hi))'),
    ('(v,) + tail', 'tail + (v,)'),
    ('min(w[i], w[j])', 'w[i] * w[j]'),
    ('center = d * sum', 'center = -d * sum'),
    ('radius = h * sum', 'radius = (h+1) * sum'),
    ('mult = 2 * h', 'mult = h'),
    ('mult * lj', 'mult * li'),
    ('-mult * li', '-mult * lj'),
    ('min(pi, pj)', 'max(pi, pj)'),
    ('idx = math.gcd(idx, det(matrix))', 'idx += abs(det(matrix))'),
    ('d * sum(p*l for p, l in group)', 'd * sum(p for p, l in group)'),
    ('n * math.gcd(*(l for p, l in group))', 'n'),
    ('totals[d] += idx', 'totals[d] += 1'),
    ('freq * pair[d]', 'pair[d]'),
    ('int(len(w) == 1)', 'int(sum(w) == 1)'),
    ('v*math.comb(exp+k-1, k)', 'v*math.comb(exp+k, k)'),
    ('+= Q(exp, k)', '+= Q(exp, 1)'),
    ('v += sum(t)*coeff*ex[tail]', 'v += coeff*ex[tail]'),
    ('one[n] += one[n-j]', 'one[n] += one[n-j] + 1'),
    ('range(2, n+1))', 'range(2, n))'),
)


def schema(body):
    if not body.isascii() or b'\r' in body or not body.endswith(b'\n') or body.startswith(b'#!'):
        raise ValueError('bytes')
    if max(map(len, body.splitlines())) > 115:
        raise ValueError('line width')
    tree = ast.parse(body)
    bad = (ast.Div, ast.Assert)
    if any(isinstance(a, bad) for a in ast.walk(tree)):
        raise ValueError('operators')


def mutations():
    body = Path(__file__).read_bytes()
    schema(body)
    src = body.decode('ascii')
    main, tail = src.split('# All substitutions', 1)
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp).joinpath('candidate.py')
        for i, (old, new) in enumerate(CHANGES):
            a, b = main.count(old), main.count(new)
            # The range edit deliberately targets only its first occurrence (raw recursion).
            if a != 1 and not (i == 9 and a == 2):
                raise ValueError(('ambiguous patch', i, a, b))
            patched = main.replace(old, new, 1) + '# All substitutions' + tail
            p.write_bytes(patched.encode('ascii'))
            outputs = []
            for opt in ([], ['-O']):
                cmd = [sys.executable, '-B', '-S'] + opt + [str(p), '--witness']
                proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=60)
                if proc.returncode != 17 or proc.stderr or not proc.stdout.startswith(b'MISMATCH:'):
                    raise ValueError(('invalid kill', i+1, proc.returncode, proc.stdout, proc.stderr))
                outputs.append(proc.stdout)
            eq(outputs[0], outputs[1], ('mode discrepancy', i+1))
    print('MUTATIONS %d/%d killed independently in both modes' % (len(CHANGES), len(CHANGES)))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] == ['--witness']:
        try:
            small()
            series(1, 4)
        except Mismatch as e:
            print('MISMATCH:', str(e))
            return 17
        return 0
    if sys.argv[1:] not in ([], ['--mutations']):
        raise ValueError('use [--mutations]')
    schema(Path(__file__).read_bytes())
    run()
    if sys.argv[1:]:
        mutations()
    return 0


if __name__ == '__main__':
    sys.exit(main())
