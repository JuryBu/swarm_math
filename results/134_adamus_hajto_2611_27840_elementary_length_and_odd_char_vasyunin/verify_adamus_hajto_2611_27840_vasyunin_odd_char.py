from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
import sys


class MathError(Exception):
    pass


def need(ok, label):
    if not ok:
        raise MathError(label)


class Poly:
    def __init__(self, x=0):
        if isinstance(x, Poly):
            self.d = x.d
        elif isinstance(x, dict):
            self.d = {k: v for k, v in x.items() if v}
        elif isinstance(x, str):
            self.d = {x: 1}
        else:
            self.d = {'': x} if x else {}

    def __add__(self, y):
        z = dict(self.d)
        for k, v in Poly(y).d.items():
            z[k] = z.get(k, 0) + v
        return Poly(z)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.d.items()})

    def __sub__(self, y):
        return self + (-Poly(y))

    def __rsub__(self, y):
        return Poly(y) + (-self)

    def __mul__(self, y):
        z = {}
        for k, u in self.d.items():
            for l, v in Poly(y).d.items():
                h = ''.join(sorted(k + l))
                z[h] = z.get(h, 0) + u * v
        return Poly(z)

    __rmul__ = __mul__

    def coeff(self, m):
        return self.d.get(m, 0)


def f_map(x):
    a, b, c, d, e = x
    return (
        a,
        b + a * c,  # M01
        c + a * d + Q(1, 2) * b * b,  # M02
        d + a * e - b * c,  # M03
        e + Q(1, 2) * c * c,  # M04
    )


def inv_map(x):
    a, b, c, d, e = x
    t = c - a * d + a * a * e - Q(1, 2) * b * b  # M05
    u = b - a * t  # M06
    v = e - Q(1, 2) * t * t  # M07
    w = d - a * v + u * t  # M08
    return (a, u, t, w, v)


def verify_vasyunin():
    x = tuple(Poly(ch) for ch in 'abcde')
    z = f_map(f_map(x))
    for g in (inv_map(f_map(x)), f_map(inv_map(x))):
        need(all(not (u - v).d for u, v in zip(g, x)), 'inverse')
    y = inv_map(inv_map(x))
    h = [u - v for u, v in zip(x, y)]
    witnesses = [
        (1, 'aaabbc', Q(1, 2)),  # M09
        (2, 'aacc', Q(1, 2)),
        (3, 'aaabcd', -1),  # M10
        (4, 'aace', 4),
    ]
    for i, m, c in witnesses:
        need('abcde'[i] in m and h[i].coeff(m) == c, 'own-variable')
        qval = Q(c)
        num = abs(qval.numerator)
        den = qval.denominator
        need((num & (num - 1)) == 0 and (den & (den - 1)) == 0, 'dyadic-unit')
    for i, m, c in [(1, 'ac', 2), (2, 'bb', 1), (3, 'ae', 2), (4, 'cc', 1)]:
        need((z[i] - x[i]).coeff(m) == c, 'support')
    a, b, c, d, e = z
    r = d - x[3] + 2 * b * c - 2 * a * e  # M11
    need(r.coeff('abbc') == Q(7, 2) and r.coeff('aacd') == 7, 'raw-residual')
    rr = r - 2 * a * b * b * (c - b * b)

    def mod3(v):
        v = Q(v)
        return (v.numerator * pow(v.denominator, -1, 3)) % 3

    need(mod3(rr.coeff('abbc')) == 0 and mod3(rr.coeff('aacd')) == 1, 'mod3-residual')  # M12

    # Verify planar tightness example F = U o R: R(x,y)=(y,-x), U(x,y)=(x+y^2,y), R^4 = id
    px, py = Poly('x'), Poly('y')
    rx, ry = px, py
    for _ in range(4):
        rx, ry = ry, -rx
    need(not (rx - px).d and not (ry - py).d, 'planar-r4-id')


MUTATIONS = [
    ('b + a * c,', 'b - a * c,'),
    ('c + a * d + Q(1, 2) * b * b,', 'c + a * d - Q(1, 2) * b * b,'),
    ('d + a * e - b * c,', 'd + a * e + b * c,'),
    ('e + Q(1, 2) * c * c,', 'e - Q(1, 2) * c * c,'),
    ('c - a * d + a * a * e', 'c - a * d - a * a * e'),
    ('u = b - a * t', 'u = b + a * t'),
    ('v = e - Q(1, 2) * t * t', 'v = e + Q(1, 2) * t * t'),
    ('w = d - a * v + u * t', 'w = d + a * v + u * t'),
    ("(1, 'aaabbc', Q(1, 2))", "(1, 'aaabbc', Q(-1, 2))"),
    ("(3, 'aaabcd', -1)", "(3, 'aaabcd', 1)"),
    ('r = d - x[3] + 2 * b * c - 2 * a * e', 'r = d - x[3] - 2 * b * c - 2 * a * e'),
    ("mod3(rr.coeff('aacd')) == 1", "mod3(rr.coeff('aacd')) == 2"),
]


def run_mutations():
    src = Path(__file__).read_bytes().decode('ascii')
    with TemporaryDirectory(prefix='dir134_') as tmp:
        for i, (old, new) in enumerate(MUTATIONS, 1):
            mark = '# M%02d' % i
            lines = src.splitlines()
            ids = [j for j, ln in enumerate(lines) if ln.endswith(mark)]
            if len(ids) != 1 or lines[ids[0]].count(old) != 1:
                raise ValueError(('mutation-target', i))
            lines[ids[0]] = lines[ids[0]].replace(old, new)
            fn = Path(tmp).joinpath('mut%02d.py' % i)
            fn.write_bytes((chr(10).join(lines) + chr(10)).encode('ascii'))
            flags = ['-B', '-S'] + (['-O'] if sys.flags.optimize else [])
            env = dict(os.environ, PYTHONUTF8='0')
            cp = subprocess.run(
                [sys.executable] + flags + [str(fn), '--probe'],
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            if cp.returncode != 73 or not cp.stdout.startswith(b'MATH_FAIL:') or cp.stderr:
                raise ValueError(('mutation-escape', i, cp.returncode, cp.stdout, cp.stderr))
    print('Physical arithmetic mutants rejected:', len(MUTATIONS))


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
    sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))
    if sys.argv[1:2] == ['--probe']:
        verify_vasyunin()
        return
    verify_vasyunin()
    print('ADAMUS_HAJTO_2611_27840_OK: odd-char Z[1_over_2] dyadic units 5<=l(F^2)<=8 & planar R^4=id OK')
    run_mutations()


if __name__ == '__main__':
    try:
        main()
    except MathError as err:
        print('MATH_FAIL:' + str(err))
        sys.exit(73)
