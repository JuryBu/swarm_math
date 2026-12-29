"""Exact certificates for the masking example and the moving-support example."""
import itertools
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Rejected(Exception):
    pass


def check(test, label):
    if not test:
        raise Rejected(label)


def var(j):
    return Poly({tuple(int(i == j) for i in range(3)): 1})


class Poly:
    def __init__(self, coeffs):
        if isinstance(coeffs, int):
            coeffs = {(0, 0, 0): coeffs}
        self.d = {m: c for m, c in coeffs.items() if c}

    def __add__(self, other):
        if not isinstance(other, Poly):
            other = Poly(other)
        d = self.d.copy()
        for m, c in other.d.items():
            d[m] = d.get(m, 0) + c
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -c for m, c in self.d.items()})

    def __sub__(self, other):
        return self + -other

    def __rsub__(self, other):
        return other + -self

    def __mul__(self, other):
        if not isinstance(other, Poly):
            other = Poly(other)
        d = {}
        for m, c in self.d.items():
            for n, e in other.d.items():
                k = tuple(i + j for i, j in zip(m, n))
                d[k] = d.get(k, 0) + c * e
        return Poly(d)

    __rmul__ = __mul__

    def __eq__(self, other):
        if not isinstance(other, Poly):
            other = Poly(other)
        return self.d == other.d

    def __bool__(self):
        return bool(self.d)


def det(h):
    if len(h) == 1:
        return h[0][0]
    return sum((-1) ** j * x * det([r[:j] + r[j + 1:] for r in h[1:]])
               for j, x in enumerate(h[0]) if x)


def sub(h, rows, cols):
    return [[h[r][c] for c in cols] for r in rows]


def zero(m, n):
    return [[0 for _ in range(n)] for _ in range(m)]


def scale(k, h):
    return [[k * x for x in r] for r in h]


def blocks(p, q, r, s):
    return [a + b for a, b in zip(p, q)] + [a + b for a, b in zip(r, s)]


def tr(h):
    return [list(x) for x in zip(*h)]


def rank(h):
    """Fraction-free row elimination with content cancellation."""
    if not h:
        return 0
    b = [r[:] for r in h]
    i = 0
    for j in range(len(b[0])):
        p = next((k for k in range(i, len(b)) if b[k][j]), None)
        if p is None:
            continue
        b[i], b[p] = b[p], b[i]
        for k in range(i + 1, len(b)):
            if b[k][j]:
                r = [b[i][j] * x - b[k][j] * y for x, y in zip(b[k], b[i])]
                g = math.gcd(*r)
                b[k] = [v // (g or 1) for v in r]
        i += 1
        if i == len(b):
            break
    return i


def chainzero(g, h):
    cols = tr(h)
    return all(sum(a * b for a, b in zip(r, c) if a and b) == 0 for r in g for c in cols)


def algebra():
    # Linear-generator multiplications on C in the basis 1,v,x,y,z,vx,vy,vz.
    h = [zero(8, 8) for _ in range(4)]
    for i in range(4):
        h[i][1 + i][0] = 1
    table = [
        (0, 1, 5, 1),  # @01
        (0, 2, 6, 1),  # @02
        (0, 3, 7, 1),  # @03
        (1, 3, 5, -2),  # @04
        (2, 3, 6, -1),  # @05
    ]
    for i, j, k, u in table:
        h[i][k][j + 1] = u
        h[j][k][i + 1] = u  # @06
    return h


def actions(s, t):
    v = [[1, 0], [0, 0]]  # @07
    x = [[1, s], [1, s + t]]  # @08
    y = [[0, 1], [1, 0]]  # @09
    z = [[0, 0], [0, 1]]  # @10
    return [v, x, y, z]


def pencil(h, a, dual):
    v, x, y, z = h
    ax = scale(a, x)  # @11
    if dual:
        return blocks(v, y, ax, z)  # @12
    return blocks(v, ax, y, z)  # @13


def full(c, s, t):
    j = zero(2, 2)
    n = [blocks(j, j, u, j) for u in actions(s, t)]  # @14
    return [blocks(u, zero(8, 4), zero(4, 8), v) for u, v in zip(c, n)]


def moving():
    a, s, t = [var(j) for j in range(3)]
    c = algebra()
    d = pencil(c, a, False)
    e = pencil(c, a, True)
    check(chainzero(d, pencil(c, 2 * a, False)), 'C chain law')
    check(chainzero(pencil(c, 2 * a, True), e), 'C dual chain law')
    top = (0, 8)
    check(det(sub(d, (1, 12), top)) == 1 and det(sub(e, (1, 12), top)) == 1, 'C top sections')
    r = (5, 6, 7, 13, 14, 15)
    cols = (1, 2, 3, 4, 9, 10)
    check(det(sub(d, r, cols)) == 2, 'C primal grade-one minor')
    check(det(sub(e, r, (1, 2, 3, 4, 9, 11))) == -a, 'C dual grade-one minor')
    n = actions(s, t)
    f = pencil(n, a, False)
    g = pencil(n, a, True)
    check(det(f) == -a * (1 + a * t), 'formal primal determinant')
    check(det(g) == -a * (s + a * t), 'formal dual determinant')
    check(det(sub(g, (0, 1, 2), (0, 2, 3))) == -a, 'formal unit minor')
    previous = None
    for i in range(1, 10):
        b = 2 ** i  # @15
        check(b == 2 if previous is None else b == 2 * previous, 'orbit')
        previous = b
        h = full(c, -b, 1)
        fd = pencil(h, b, False)
        fd1 = pencil(h, 2 * b, False)
        gd = pencil(h, b, True)
        gd1 = pencil(h, 2 * b, True)
        check(chainzero(fd, fd1) and rank(fd) + rank(fd1) == 24, 'full primal exact')
        check(chainzero(gd1, gd) and rank(gd) == 11 and rank(gd1) == 12, 'exceptional fiber')
        # The left neighboring defect after residue-field base change is not an extra Ext over B.
        h0 = full(c, 0, 0)
        check(rank(pencil(h0, b, False)) == 12 and rank(pencil(h0, b, True)) == 11, 'closed fiber')
        h1 = full(c, 3, 5)
        check(rank(pencil(h1, b, False)) == 12 and rank(pencil(h1, b, True)) == 12, 'generic control')
    return 9


def rank_words(e, n, dual):
    """Build sparse multiplication columns in the bar resolution over the square-zero algebra."""
    b = e ** (n - 1)
    m = (e + 1) * b
    columns = {}
    for parent in range(b):
        for j in range(e):
            child = parent * e + j  # @16
            source = (e + 1) * child  # @17
            output = (e + 1) * parent + 1 + j  # @18
            if dual:
                source = (e + 1) * parent  # @19
                output = (e + 1) * child + 1 + j  # @20
            columns.setdefault(source, {})[output] = 1
    # Pivot columns have disjoint supports, verified from the actual matrices.
    used = set()
    for col in columns.values():
        check(not used.intersection(col), 'word pivots')
        used.update(col)
    if dual:
        check(max(columns) < m and max(used) < m * e, 'dual word indices')
    else:
        check(max(columns) < m * e and max(used) < m, 'word indices')
    # Check matrix entries, not just ranks: multiply against words for a single radical basis element.
    for parent in range(b):
        for j in range(e):
            child = e * parent + j
            k = parent if dual else child
            target = child if dual else parent
            check(1 + j + (e + 1) * target in columns.get((e + 1) * k, {}), 'word incidence')
    return len(columns)


def betti(e, j):
    return e ** j  # @21


def bass(e, j):
    if j < 0:
        return 0
    if j == 0:
        return e  # @22
    return (e * e - 1) * (e ** (j - 1))  # @23


def idealdepth(ranks, poly):
    # A principal polynomial ideal on Q[w] and the direct sum Q[w] + Q[w]/w.
    # An empty coefficient tuple denotes zero. Heights of the unit ideal are infinite.
    if len(poly) == 1:
        return None, None
    h = int(bool(poly))  # @24
    killed = (not poly) or poly[0] == 0  # @25
    actual = 0 if killed else 1
    hyp = set()
    for free, tors in ranks:
        if free:
            hyp.add('generic')
        elif tors:  # @26
            hyp.add('closed')
    vals = [h] if 'generic' in hyp else []
    if 'closed' in hyp and killed:
        vals.append(0)
    return actual, min(vals) if vals else None


def masking():
    for e in (1, 2, 3):
        ranks = []
        for n in range(5):
            outgoing = rank_words(e, n, False) if n else 1
            incoming = rank_words(e, n + 1, False)
            total = (e + 1) * betti(e, n)  # @27
            check(outgoing + incoming == total, 'bar resolution exact')
            before = rank_words(e, n, True) if n else 0
            after = rank_words(e, n + 1, True)
            h = total - before - after  # @28
            check(h == bass(e, n), 'Bass rank')
            shifted = bass(e, n - 1)  # @29
            ranks.append((h, shifted))
            if e == 2:
                check(h == [2, 3, 6, 12, 24][n], 'free Ext ranks')
                check(shifted == [0, 2, 3, 6, 12][n], 'torsion Ext ranks')
            if e == 1:
                check(h == int(n == 0) and shifted == int(n == 1), 'dual-numbers control')
        check(idealdepth(ranks, (0, 1)) == ((0, 0) if e == 1 else (0, 1)), 'embedded point')
        check(idealdepth(ranks, (-1, 1)) == (1, 1), 'other point')
        check(idealdepth(ranks, ()) == (0, 0), 'zero ideal')
        check(idealdepth(ranks, (1,)) == (None, None), 'unit ideal')


def reduced_cone(e, n, ell):
    """Actual cochain matrix over Q[w]/w^ell: an unshifted bar plus its two-term cone."""
    piv = {}
    total = 0
    for sector in (0, 1, 2):
        j = n - int(sector == 2)
        if j < 0:
            continue
        for parent, coeff, power in itertools.product(range(e ** j), range(e + 1), range(ell)):
            total += 1
            col = {}
            if coeff == 0:
                for k in range(e):
                    dest = e * parent + k
                    col[(sector, dest, k + 1, power)] = 1  # @30
            if sector == 1 and power + 1 < ell:  # @31
                col[(2, parent, coeff, power + 1)] = (-1) ** j  # @32
            # Sparse fraction-free elimination; column rows are sorted tuple keys.
            while col:
                r = min(col)
                if r not in piv:
                    piv[r] = col
                    break
                prev = piv[r]
                x, y = col[r], prev[r]
                keys = set(col) | set(prev)
                col = {k: y * col.get(k, 0) - x * prev.get(k, 0) for k in keys}
                col = {k: v for k, v in col.items() if v}
    return total, len(piv)


def cone_tests():
    for e, ell in itertools.product((1, 2), (1, 2, 3)):
        incoming = 0
        for n in range(4):
            total, after = reduced_cone(e, n, ell)
            got = total - incoming - after
            # UCT adds the w^ell-torsion in the NEXT cohomology, of dimension b_n.
            expected = ell * bass(e, n) + bass(e, n - 1) + bass(e, n)  # @33
            check(got == expected, 'truncated polynomial cone')
            incoming = after


# Replacements alter one physical line of the verifier's working mathematics.
EDITS = [
    ('5, 1)', '6, 1)'), ('6, 1)', '5, 1)'), ('7, 1)', '6, 1)'), ('-2)', '-1)'), ('-1)', '-2)'),
    ('= u', '= -u'), ('[1, 0]', '[0, 1]'), ('s + t', 's - t'), ('[1, 0]', '[0, 0]'),
    ('[0, 1]', '[1, 1]'), ('scale(a, x)', 'scale(-a, x)'), ('v, y, ax, z', 'v, ax, y, z'),
    ('v, ax, y, z', 'v, y, ax, z'), ('j, j, u, j', 'j, j, j, j'), ('2 ** i', '3 ** i'),
    ('+ j', '+ 0'), ('* child', '* parent'), ('1 + j', '0 + j'), ('* parent', '* child'),
    ('1 + j', '1 + 0'), ('e ** j', '(e + 1) ** j'), ('return e', 'return 1'),
    ('e * e - 1', 'e * e + 1'), ('int(bool(poly))', 'int(not poly)'), ('poly[0] == 0', 'poly[0] != 0'),
    ('elif tors:', 'if tors:'), ('(e + 1)', '(e + 2)'), ('- before - after', '- before + after'),
    ('n - 1', 'n + 1'), ('k + 1', '0'), ('power + 1 < ell', 'power + 1 > ell'),
    ('parent, coeff, power + 1', 'parent, 0, power + 1'), ('+ bass(e, n - 1)', '- bass(e, n - 1)'),
]


def mode():
    return (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)


def mutate():
    lines = Path(__file__).read_text(encoding='ascii').splitlines(True)
    flags = (['-B'] if mode()[0] else []) + (['-S'] if mode()[1] else []) + ['-O'] * mode()[2]
    obs = ','.join(str(int(v)) for v in mode())
    with tempfile.TemporaryDirectory() as name:
        p = Path(name).joinpath('variant.py')
        for i, (old, new) in enumerate(EDITS, 1):
            mark = '# @%02d' % i
            hits = [j for j, line in enumerate(lines) if line.rstrip().endswith(mark)]
            check(len(hits) == 1, 'mutation site')
            m = hits[0]
            check(lines[m].count(old) == 1, 'mutation uniqueness')
            with p.open('w', encoding='ascii', newline='\n') as out:
                out.writelines(lines[:m] + [lines[m].replace(old, new)] + lines[m + 1:])
            cmd = [sys.executable] + flags + [str(p), '--child', obs]
            proc = subprocess.run(cmd, capture_output=True, env=os.environ.copy())
            check(proc.returncode == 71 and proc.stdout.startswith(b'CHECK ') and not proc.stderr,
                  'not a mathematical rejection %d: %r %r' % (i, proc.stdout, proc.stderr))


def main():
    if '--child' in sys.argv:
        obs = ','.join(str(int(v)) for v in mode())
        if obs != sys.argv[-1]:
            raise SystemExit(91)
    moving()
    masking()
    cone_tests()
    if '--mutate' in sys.argv:
        mutate()
    print('Exact Z[a,s,t] pencils: -a*(1+a*t), -a*(s+a*t); dual unit minor -a.')
    print('C minors 2,-a; full 24-dimensional primal/dual maps: 9 orbit steps and 3 fibers each.')
    print('Full reduced polynomial cone: 24 integral cohomology ranks at truncation lengths 1,2,3.')
    print('Square-zero ranks e=1,2,3; degrees 0..4; masked depth 0 vs 1; Gorenstein control 0=0.')


if __name__ == '__main__':
    try:
        main()
    except Rejected as exc:
        print('CHECK ' + str(exc))
        sys.exit(71)
