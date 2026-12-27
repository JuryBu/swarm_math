"""Exact finite identities for the cubic cone recognition argument."""
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


class Failed(Exception):
    pass


def check(ok, label):
    if not ok:
        raise Failed(label)


N = 4
O = (0,) * N


class P(dict):
    def __init__(self, a=0):
        if isinstance(a, int):
            a = {O: a}
        super().__init__((m, c) for m, c in a.items() if c)

    def __add__(self, b):
        z = self.copy()
        for m, c in P(b).items():
            z[m] = z.get(m, 0) + c
        return P(z)

    __radd__ = __add__

    def __neg__(self):
        return P({m: -c for m, c in self.items()})

    def __sub__(self, b):
        return self + (-P(b))

    def __rsub__(self, b):
        return P(b) + (-self)

    def __mul__(self, b):
        z = {}
        for i, a in self.items():
            for j, c in P(b).items():
                k = tuple(x + y for x, y in zip(i, j))
                z[k] = z.get(k, 0) + a * c
        return P(z)

    __rmul__ = __mul__

    def __pow__(self, k):
        v = P(1)
        for _ in range(k):
            v = v * self
        return v

    def diff(self, i):
        z = {}
        for m, c in self.items():
            if m[i]:
                k = list(m)
                k[i] -= 1
                z[tuple(k)] = c * m[i]
        return P(z)

    def at(self, *args):
        z = P()
        for m, c in self.items():
            v = P(c)
            for x, power in zip(args, m):
                v = v * P(x) ** power
            z = z + v
        return z


V = [P({tuple(int(i == k) for i in range(N)): 1}) for k in range(N)]
x, y, z, w = V


def df(f):
    return [f.diff(i) for i in range(N)]


def dform(a, i, j):
    return a[j].diff(i) - a[i].diff(j)


def frob(a):
    for i, j, k in combinations(range(N), 3):
        yield a[i] * dform(a, j, k) - a[j] * dform(a, i, k) + a[k] * dform(a, i, j)


def pencil(f, g):
    return [g * a - 3 * f * b for a, b in zip(df(f), df(g))]


def rank(cols):
    table = [[Fraction(v) for v in row] for row in zip(*cols)]
    r = 0
    for j in range(len(cols)):
        p = next((i for i in range(r, len(table)) if table[i][j]), None)
        if p is None:
            continue
        table[r], table[p] = table[p], table[r]
        fac = Fraction(1, table[r][j])
        pivot = [v * fac for v in table[r]]
        for i in range(r + 1, len(table)):
            s = table[i][j]
            table[i] = [a - s * b for a, b in zip(table[i], pivot)]
        r += 1
    return r


def ambient():
    f = x ** 2 * z + y ** 3
    base = pencil(f, z)
    check(base == [2*x*z**2, 3*y**2*z, -2*x**2*z-3*y**3, P()], 'standard cubics')
    check(not sum((t*c for t, c in zip(V, base)), P()), 'Euler')
    check(not any(frob(base)), 'Frobenius')
    check(dform(base, 2, 0) == 8*x*z and dform(base, 2, 1) == 12*y**2, 'dOmega')
    check(all(not b.at(0, 0, z, w) and not b.at(x, 0, 0, w) for b in base), 'fibers')
    for i, j in combinations(range(N), 2):
        d = dform(base, i, j)
        check(not d.at(0, 0, z, w) and not d.at(x, 0, 0, w), 'non-Kupka')
    # A rational pencil with nonzero vertex contraction: its other component is not a ruling.
    alt = pencil(f, w)
    check(alt[3] == -3*f and not any(frob(alt)), 'vertical alternative')
    check(dform(alt, 3, 2).at(1, 0, 0, 0) == P(4), 'Kupka smooth base')
    check(alt[2].at(1, 0, 0, w) == w, 'smooth base not a singular ruling')
    # Move projection by the invertible shear X -> X+W; C and the center both move.
    sh = pencil((x+w)**2*z+y**3, z)
    check(sh[3] == sh[0] and sh[0] == 2*(x+w)*z**2, 'moving center')
    check(not sum((t*c for t, c in zip(V, sh)), P()) and not any(frob(sh)), 'sheared form')
    # A transverse singular ruling with dOmega=dw wedge dx would violate Frobenius.
    lin = [y*y, P(), P(), x]
    check(dform(lin, 3, 0).at(0, 0, 0, 0) == P(-1), 'Cartan sign')
    check(list(frob(lin))[1] == -2*x*y, 'nonintegrable false ruling')


def planar():
    # Variables on the affine plane are x,y. z is also used as a univariate parameter.
    m = [(i, j) for i in range(4) for j in range(4-i)]
    basis = []
    for k in range(2):
        for i, j in m:
            a = [P(), P()]
            a[k] = x**i * y**j
            basis.append(a)

    def constraints(a, b):
        rad = x*a+y*b
        par = 3*z*a.at(z**3, -z**2, 0, 0)-2*b.at(z**3, -z**2, 0, 0)
        return ([rad.get((i, 4-i, 0, 0), 0) for i in range(5)] +
                [par.get((0, 0, i, 0), 0) for i in range(11)])

    check(rank([constraints(a, b) for a, b in basis]) == 15, 'constraint rank')
    fam = [(2*x, 3*y**2), (-2*y, 3*x), (-2*y**2, 3*x*y), (-2*x*y, 3*x**2),
           (x*x+3*y**3, -3*x*y**2)]
    for a, b in fam:
        check(not any(constraints(a, b)), 'basis tangency and Euler')
    check(rank([[c.get((i, j, 0, 0), 0) for c in pair for i, j in m] for pair in fam]) == 5, 'basis rank')
    for lam, a, b, c, e in [(2, 3, 5, 7, 11), (5, -2, 3, -7, -1), (1, 0, 0, 0, 0)]:
        p, q = [sum((s*pair[i] for s, pair in zip((lam, a, b, c, e), fam)), P()) for i in range(2)]
        det = (p.diff(0)*q.diff(1)-q.diff(0)*p.diff(1)).at(0, 0, 0, 0)
        check(det == P(6*a*a), 'determinant')
        check(q.diff(0)-p.diff(1) == 5*a+7*b*y+8*c*x-12*e*y**2, 'exterior coefficient')
        h = a+lam*z-b*z**2+c*z**3-e*z**4
        check(p.at(z**3, -z**2, 0, 0) == 2*z**2*h, 'normalization P')
        check(q.at(z**3, -z**2, 0, 0) == 3*z**3*h, 'normalization Q')

    # x is r, y is u, z is e in this polynomial identity in independent symbols.
    r, u, e = x, y, z
    c, b, lam = 3*e*r, 3*e*r**2, e*r**3
    check(e*u**3-c*u**2+b*u-lam == e*(u-r)**3, 'triple root')
    check(7*b*(-r**2)+8*c*r**3-12*e*r**4 == -9*e*r**4, 'nonzero curl')
    # Exact local lengths: eliminate the smooth equation for v at q.
    check((3*y*x**2).at(x, -3*x**3, 0, 0) == -9*x**5, 'twice substituted flex coefficient')
    v = Fraction(-3, 2)
    check(3*v == Fraction(-9, 2) and 2*v+3 == 0, 'flex elimination')


def baseline():
    ambient()
    planar()
    print('PASS: cubic forms, Frobenius, ruled/curved components, planar rank 15/20, triple-root obstruction.')


def mutations():
    # Each altered program is materialized separately and must fail a mathematical test.
    edits = [
        ('x ** 2 * z + y ** 3', 'x ** 2 * z - y ** 3'),
        ('g * a - 3 * f * b', 'g * a - 2 * f * b'),
        ('2*x*z**2, 3*y**2*z', '2*x*z**2, 2*y**2*z'),
        ('-2*x**2*z-3*y**3', '-2*x**2*z-2*y**3'),
        ('== 8*x*z and', '== 7*x*z and'),
        ('== 12*y**2', '== 12*y**3'),
        ('alt[3] == -3*f', 'alt[3] == -2*f'),
        ('== P(4),', '== P(3),'),
        ('== w,', '== w*w,'),
        ('(x+w)**2*z+y**3', '(x+2*w)**2*z+y**3'),
        ('lin = [y*y,', 'lin = [y*y*y,'),
        ('== P(-1),', '== P(1),'),
        ('== -2*x*y,', '== 2*x*y,'),
        ('x*a+y*b', 'x*a-y*b'),
        ('par = 3*z*a', 'par = 2*z*a'),
        ('-2*b.at(z**3', '-3*b.at(z**3'),
        ('(2*x, 3*y**2)', '(2*x, 3*y**3)'),
        ('(-2*y, 3*x)', '(-2*y, 4*x)'),
        ('(-2*y**2, 3*x*y)', '(-3*y**2, 3*x*y)'),
        ('(-2*x*y, 3*x**2)', '(-2*x*y, 2*x**2)'),
        ('x*x+3*y**3', 'x*x+2*y**3'),
        ('-3*x*y**2)]', '-4*x*y**2)]'),
        ('P(6*a*a)', 'P(5*a*a)'),
        ('5*a+7*b*y', '5*a+6*b*y'),
        ('+8*c*x-12*e*y**2', '+7*c*x-12*e*y**2'),
        ('h = a+lam*z-b*z**2', 'h = a+lam*z+b*z**2'),
        ('2*z**2*h', '2*z**3*h'),
        ('3*z**3*h', '3*z**2*h'),
        ('3*e*r, 3*e*r**2', '2*e*r, 3*e*r**2'),
        ('3*e*r**2, e*r**3', '2*e*r**2, e*r**3'),
        ('== -9*e*r**4', '== -8*e*r**4'),
        ('v = Fraction(-3, 2)', 'v = Fraction(-2, 3)'),
    ]
    src = Path(__file__).read_bytes().decode('ascii')
    pre, post = src.split('def mutations():', 1)
    with TemporaryDirectory() as tmp:
        for j, (old, new) in enumerate(edits):
            check(pre.count(old) == 1, 'ambiguous edit '+old)
            path = Path(tmp, 'variant_%02d.py' % j)
            path.write_bytes((pre.replace(old, new)+'def mutations():'+post).encode('ascii'))
            args = [sys.executable, '-B', '-S'] + (['-O'] if sys.flags.optimize else []) + [str(path)]
            ret = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=20)
            check(ret.returncode == 7 and ret.stdout.startswith(b'REJECT: ') and not ret.stderr, 'survivor '+old)
    print('PASS: %d/%d physical algebraic mutations rejected.' % (len(edits), len(edits)))


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    try:
        if sys.argv[1:] == ['--mutations']:
            mutations()
        elif not sys.argv[1:]:
            baseline()
        else:
            raise Failed('unknown option')
    except Failed as err:
        print('REJECT:', err)
        sys.exit(7)
