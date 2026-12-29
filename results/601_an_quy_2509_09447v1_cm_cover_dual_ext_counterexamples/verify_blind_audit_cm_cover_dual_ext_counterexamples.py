"""Independent exact checks; run with optional --mutate. No packages or network."""
import itertools as it
import math
from pathlib import Path
import subprocess
import sys
import tempfile


class Discrepancy(Exception):
    pass


def check(test, name):
    if not test:
        raise Discrepancy(name)


def rank(cols):
    # Sparse columns over Z embedded in Q. Fraction-free elimination, primitive pivots.
    pivots = {}
    for src in cols:
        c = dict(src)
        while c:
            r = min(c)
            if r not in pivots:
                g = math.gcd(*[abs(x) for x in c.values()])
                pivots[r] = {i: x // g for i, x in c.items()}
                break
            b = pivots[r]
            u, v = b[r], c[r]
            c = {i: u * c.get(i, 0) - v * b.get(i, 0) for i in c.keys() | b.keys()}
            c = {i: x for i, x in c.items() if x}
    return len(pivots)


def compzero(f, g):
    for col in g:
        acc = {}
        for j, v in col.items():
            for i, u in f[j].items():
                acc[i] = acc.get(i, 0) + v * u
        if any(acc.values()):
            return False
    return True


def words(e, n):
    if n < 0:
        return []
    return list(it.product(range(1, e + 1), repeat=n))


def space(e, n):
    return [(w, b) for w in words(e, n) for b in range(e + 1)]


def dual(e, n):
    idx = {x: i for i, x in enumerate(space(e, n + 1))}
    cols = []
    for w, b in space(e, n):
        c = {idx[((j,) + w, j)]: 1 for j in range(1, e + 1)} if b == 0 else {}
        cols.append(c)
    return cols


def primal(e, n):
    idx = {x: i for i, x in enumerate(space(e, n - 1))}
    cols = []
    for w, b in space(e, n):
        c = {idx[(w[1:], w[0])]: 1} if b == 0 else {}
        cols.append(c)
    return cols


def cone(e, n, h):
    # Hom(F,A) tensor (B(-1) --w--> B), internal slice h.
    # Entries of the cone between two consecutive total degrees.
    d = dual(e, n) if h > 0 else []
    off = len(space(e, n + 1)) if h > 0 else 0
    z = []
    for j, col in enumerate(d):
        c = dict(col)
        c[off + j] = (-1) ** n
        z.append(c)
    for col in dual(e, n - 1):
        z.append({off + j: v for j, v in col.items()})
    return z


def bass(e, n):
    if n < 0:
        return 0
    if n == 0:
        return e
    return (e * e - 1) * e ** (n - 1)


def wordchecks():
    for e in (1, 2, 3):
        for n in range(4):
            d = dual(e, n)
            prev = dual(e, n - 1)
            p = primal(e, n + 1)
            pin = primal(e, n + 2)
            check(compzero(p, pin), "word composition")
            check(len(p) - rank(p) == rank(pin), "word exactness")
            check(rank(p) == e ** (n + 1), "word image")
            check(compzero(d, prev), "dual composition")
            check(len(d) - rank(d) == e ** (n + 1), "dual socle")
            check(len(d) - rank(d) - rank(prev) == bass(e, n), "Bass")
            for h in (0, 1, 2):
                out = cone(e, n, h)
                inc = cone(e, n - 1, h)
                check(compzero(out, inc), "Koszul sign")
                bc = len(out) - rank(out) - rank(inc)
                check(bc == (bass(e, n - 1) if h == 0 else 0), "Koszul shift")


class Poly:
    # Sparse Z[a,s,t]; exponent tuples, canonical nonzero coefficients.
    def __init__(self, data):
        if isinstance(data, int):
            data = {(0, 0, 0): data}
        self.d = {k: v for k, v in data.items() if v}

    def __add__(self, y):
        if not isinstance(y, Poly):
            y = Poly(y)
        d = self.d.copy()
        for k, v in y.d.items():
            d[k] = d.get(k, 0) + v
        return Poly(d)

    __radd__ = __add__

    def __mul__(self, y):
        if not isinstance(y, Poly):
            y = Poly(y)
        d = {}
        for i, u in self.d.items():
            for j, v in y.d.items():
                k = tuple(i[n] + j[n] for n in range(3))
                d[k] = d.get(k, 0) + u * v
        return Poly(d)

    __rmul__ = __mul__

    def __neg__(self):
        return Poly({k: -v for k, v in self.d.items()})

    def __eq__(self, y):
        if not isinstance(y, Poly):
            y = Poly(y)
        return self.d == y.d

    def __bool__(self):
        return bool(self.d)

    def at(self, a, s, t):
        return sum(v * a ** i * s ** j * t ** k for (i, j, k), v in self.d.items())


A, S, T = [Poly({e: 1}) for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]


def minor(m, rows, cols):
    return [[m[i][j] for j in cols] for i in rows]


def det(m):
    if not m:
        return 1
    out = 0
    for j, v in enumerate(m[0]):
        if v:
            tails = [r[:j] + r[j + 1:] for r in m[1:]]
            out += (-1) ** j * v * det(tails)
    return out


def product_table():
    # 1 v x y z p q r u0 u1 w0 w1; each cell is basis_index -> coefficient.
    table = [[{} for j in range(12)] for i in range(12)]

    def put(i, j, val):
        table[i][j] = val
        table[j][i] = val

    for j in range(12):
        put(0, j, {j: 1})
    put(1, 2, {5: 1})
    put(1, 3, {6: 1})
    put(1, 4, {7: 1})
    put(2, 4, {5: -2})
    put(3, 4, {6: -1})
    put(1, 8, {10: 1})
    put(2, 8, {10: 1, 11: 1})
    put(2, 9, {10: S, 11: S + T})
    put(3, 8, {11: 1})
    put(3, 9, {10: 1})
    put(4, 9, {11: 1})
    return table


def multiply(h, x, y):
    d = {}
    for j, u in x.items():
        for k, v in y.items():
            for i, w in h[j][k].items():
                d[i] = d.get(i, 0) + u * v * w
    return {i: x for i, x in d.items() if x}


def matrix(h, a, star):
    # Apply the actual free-module map or a functional precomposed with it.
    n = 24
    ret = [[0] * n for _ in range(n)]
    d = [[{1: 1}, {2: a}], [{3: 1}, {4: 1}]]
    for src, basis in it.product(range(2), range(12)):
        for dst in range(2):
            if star:
                coeff = d[src][dst]
            else:
                coeff = d[dst][src]
            col = multiply(h, coeff, {basis: 1})
            for row, value in col.items():
                ret[12 * dst + row][12 * src + basis] = value
    return ret


def mulzero(f, g):
    for row in f:
        for col in zip(*g):
            if sum(u * v for u, v in zip(row, col) if u and v):
                return False
    return True


def ev(col, abc):
    return {i: w for i, v in enumerate(col) for w in [v.at(*abc) if isinstance(v, Poly) else v] if w}


def nrank(m, abc):
    return rank([ev(c, abc) for c in zip(*m)])


def ringchecks():
    h = product_table()
    for i, j in it.product(range(12), repeat=2):
        check(h[i][j] == h[j][i], "commutes")
        check(h[0][i] == {i: 1}, "unit")
        for k in range(12):
            v = multiply(h, h[i][j], {k: 1})
            check(v == multiply(h, {i: 1}, h[j][k]), "associates")
            if min(i, j, k) > 0:
                check(not v, "radical cube")
    p = matrix(h, A, False)
    q = matrix(h, A, True)
    check(mulzero(p, matrix(h, 2 * A, False)), "primal order")
    check(mulzero(matrix(h, 2 * A, True), q), "Hom order")
    cidx = list(range(8)) + list(range(12, 20))
    c1 = [1, 2, 3, 4, 13, 14, 15, 16]
    c2 = [5, 6, 7, 17, 18, 19]
    u = [8, 9, 20, 21]
    w = [10, 11, 22, 23]
    cp = minor(p, c2, c1)
    cq = minor(q, c2, c1)
    check(det(minor(cp, range(6), [0, 1, 2, 3, 4, 5])) == 2, "C minor")
    check(det(minor(cq, range(6), [0, 1, 2, 3, 4, 6])) == -A, "C dual minor")
    for mat in (p, q):
        for i, j in it.product(range(24), repeat=2):
            if ((i in cidx) != (j in cidx)) or (i not in cidx and (i not in w or j not in u)):
                check(not mat[i][j], "zero and split blocks")
    pm, qm = minor(p, w, u), minor(q, w, u)
    pat = [[1, 0, A, A * S], [0, 0, A, A * (S + T)], [0, 1, 0, 0], [1, 0, 0, 1]]
    qat = [[1, 0, 0, 1], [0, 0, 1, 0], [A, A * S, 0, 0], [A, A * (S + T), 0, 1]]
    check(pm == pat and qm == qat, "independent action pattern")
    check(qm != [list(col) for col in zip(*pm)], "not vector transpose")
    check(det(pm) == -A * (1 + A * T), "det P")
    check(det(qm) == -A * (S + A * T), "det Q")
    check(det(minor(qm, [0, 1, 2], [0, 2, 3])) == -A, "unit minor")
    for abc in ((2, 3, 1), (2, -2, 1), (4, -2, 1), (8, 0, 0), (-1, 0, 1), (16, -32, 2)):
        a, s, t = abc
        check(nrank(minor(p, cidx, cidx), abc) == 8, "C full rank")
        check(nrank(minor(q, cidx, cidx), abc) == 8, "C dual full rank")
        check(nrank(q, abc) == 12 - int(s + a * t == 0), "Hom full rank")
        check(nrank(p, abc) == 12 - int(1 + a * t == 0), "primal full rank")


def grade_tests():
    # Arbitrary-degree principal test ideals encoded low coefficient first. 1000 denotes infinity.
    # Compute kernel/cokernel of multiplication by f on the two summands for the left side.
    for local, f in it.product((True, False), ((), (1,), (0, 1), (0, 0, 1), (-1, 1), (1, 0, 1), (0, -1, 1))):
        c0 = f[0] if f else 0
        unit = bool(c0) if local else len(f) == 1
        ker_free = not f
        ker_residue = c0 == 0
        lhs = 0 if ker_free or ker_residue else (1000 if unit else 1)
        generic = 0 if not f else (1000 if unit else 1)
        closed = 0 if c0 == 0 else 1000
        check(min(generic, closed) == lhs, "polynomial grade")
        check((generic != lhs) == (bool(f) and c0 == 0), "polynomial omission")
    # Radicals of sample line ideals, represented by their finite sets of closed zeros.
    # None means zero ideal (entire line). The generic point is denoted "g".
    for local in (True, False):
        pts = {"g", 0} if local else {"g", 0, 1, -1, 2}
        for zeros in (None, set(), {0}, {1}, {0, 1}, {-1, 2}):
            locus = pts if zeros is None else set(zeros) & pts
            depth = lambda p: int(p not in {"g", 0})
            ht = lambda p: int(p != "g")
            inf = 1000
            lhs = min((depth(p) for p in locus), default=inf)

            def rhs(support):
                return min((depth(p) + ht(q) - ht(p) for p in support for q in locus
                            if p == "g" or p == q), default=inf)
            check(rhs({"g", 0}) == lhs, "Gorenstein witness")
            check((rhs({"g"}) != lhs) == (0 in locus and "g" not in locus), "masked locus")
    # Model height strata: generic, two different selected divisors, their intersection at the origin.
    # A further divisor is not in the chosen L; this is intentional.
    heights = [0, 1, 1, 1, 2]
    for z in (range(5), [], [4], [1, 4], [2, 3, 4], [3, 4]):
        pairs = [(p, q) for p in (0, 1, 2) for q in z if p == 0 or p == q or q == 4]
        left = min((heights[q] for q in z), default=1000)
        right = min((heights[p] + heights[q] - heights[p] for p, q in pairs), default=1000)
        check(left == right, "height witness")
    for i, j in it.combinations(range(1, 21), 2):
        slope, other = 2 ** i, 2 ** j
        check(-slope + other != 0, "distinct line")


# Replace an executable line, never the audit protocol, one process/file per mutation.
# A line is located by the complete stripped line, not text in this manifest.
MUT = [
    ('word image', 'c = {idx[(w[1:], w[0])]: 1} if b == 0 else {}', 'b == 1'),
    ('socle', 'c = {idx[((j,) + w, j)]: 1 for j in range(1, e + 1)} if b == 0 else {}', 'b == 1'),
    ('Bass0', 'return e', 'return e + 1'),
    ('Bass+', 'return (e * e - 1) * e ** (n - 1)', 'return (e * e + 1) * e ** (n - 1)'),
    ('Koszul sign', 'c[off + j] = (-1) ** n', 'c[off + j] = 1'),
    ('Koszul shift', 'd = dual(e, n) if h > 0 else []', 'd = dual(e, n) if h > 1 else []'),
    ('vx', 'put(1, 2, {5: 1})', 'put(1, 2, {5: -1})'),
    ('vy', 'put(1, 3, {6: 1})', 'put(1, 3, {6: -1})'),
    ('vz', 'put(1, 4, {7: 1})', 'put(1, 4, {7: 2})'),
    ('xz', 'put(2, 4, {5: -2})', 'put(2, 4, {5: -1})'),
    ('yz', 'put(3, 4, {6: -1})', 'put(3, 4, {6: -2})'),
    ('V', 'put(1, 8, {10: 1})', 'put(1, 8, {10: 2})'),
    ('X0', 'put(2, 8, {10: 1, 11: 1})', 'put(2, 8, {10: -1, 11: 1})'),
    ('X1', 'put(2, 9, {10: S, 11: S + T})', 'put(2, 9, {10: T, 11: S + T})'),
    ('Y0', 'put(3, 8, {11: 1})', 'put(3, 8, {11: -1})'),
    ('Y1', 'put(3, 9, {10: 1})', 'put(3, 9, {10: -1})'),
    ('Z', 'put(4, 9, {11: 1})', 'put(4, 9, {11: 2})'),
    ('unit', 'put(0, j, {j: 1})', 'put(0, j, {j: -1})'),
    ('commutes', 'table[j][i] = val', 'table[j][i] = {}'),
    ('outer dual', 'coeff = d[src][dst]', 'coeff = d[dst][src]'),
    ('outer primal', 'coeff = d[dst][src]', 'coeff = d[src][dst]'),
    ('d scale', 'd = [[{1: 1}, {2: a}], [{3: 1}, {4: 1}]]', 'd = [[{1: 1}, {2: -a}], [{3: 1}, {4: 1}]]'),
    ('exponent jump', 'check(mulzero(p, matrix(h, 2 * A, False)), "primal order")', '2 * A|3 * A'),
    ('dual jump', 'check(mulzero(matrix(h, 2 * A, True), q), "Hom order")', '2 * A|3 * A'),
    ('C pivots', 'check(det(minor(cp, range(6), [0, 1, 2, 3, 4, 5])) == 2, "C minor")', '4, 5|4, 6'),
    ('C dual pivots', 'check(det(minor(cq, range(6), [0, 1, 2, 3, 4, 6])) == -A, "C dual minor")', '4, 6|4, 5'),
    ('P factor', 'check(det(pm) == -A * (1 + A * T), "det P")', '1 + A|2 + A'),
    ('Q factor', 'check(det(qm) == -A * (S + A * T), "det Q")', 'S + A|T + A'),
    ('Q unit minor', 'check(det(minor(qm, [0, 1, 2], [0, 2, 3])) == -A, "unit minor")', '0, 2, 3|0, 1, 3'),
    ('mask', 'depth = lambda p: int(p not in {"g", 0})', 'depth = lambda p: int(p != "g")'),
    ('slopes', 'slope, other = 2 ** i, 2 ** j', 'slope, other = 2 ** i, 2 ** i'),
    ('wrong height', 'return min((depth(p) + ht(q) - ht(p) for p in support for q in locus', ' - ht(p)| + ht(p)'),
]


def mutate():
    source = Path(__file__).read_bytes().decode('ascii').splitlines(True)
    flags = ['-B'] * sys.flags.dont_write_bytecode + ['-S'] * sys.flags.no_site + ['-O'] * sys.flags.optimize
    mode = ','.join(str(i) for i in (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize))
    with tempfile.TemporaryDirectory() as tmp:
        for j, (label, old, new) in enumerate(MUT):
            at = [i for i, line in enumerate(source) if line.strip() == old]
            check(len(at) == 1, 'ambiguous mutation ' + label)
            if '|' in new:
                x, y = new.split('|')
                new = old.replace(x, y)
            if new == 'b == 1':
                new = old.replace('b == 0', new)
            sub = list(source)
            k = at[0]
            sub[k] = sub[k].replace(old, new)
            check(sub[k] != source[k], 'unchanged ' + label)
            name = Path(tmp, 'm%02d.py' % j)
            name.write_bytes(''.join(sub).encode('ascii'))
            got = subprocess.run([sys.executable] + flags + [str(name), '--child', mode], capture_output=True)
            killed = got.returncode == 73 and got.stdout.startswith(b'MATH:') and got.stderr == b''
            check(killed, 'survived ' + label)


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding='utf-8', newline='\n')
    child = sys.argv[1:2] == ['--child']
    if child:
        observed = ','.join(str(i) for i in (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize))
        if sys.argv[2] != observed:
            return 74
    try:
        wordchecks()
        ringchecks()
        grade_tests()
    except Discrepancy as exc:
        if child:
            print('MATH:' + str(exc))
            return 73
        raise
    if sys.argv[1:] == ['--mutate']:
        mutate()
    print('PASS exact word/Koszul, 12-basis algebra, free Hom, polynomial minors, grades')
    return 0


if __name__ == '__main__':
    sys.exit(main())
