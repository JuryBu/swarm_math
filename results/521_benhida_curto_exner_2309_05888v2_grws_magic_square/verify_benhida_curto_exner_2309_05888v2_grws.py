"""Exact finite certificates and physical mutation checks for geometric shifts."""

import ast
import hashlib
import itertools
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path


class Reject(Exception):
    pass


def ck(ok, name):
    if not ok:
        raise Reject(name)


def weight(p, a, b, n):
    return F(p ** n + a, p ** n + b)  # M01


def moments(p, a, b, length):
    g = [F(1)]
    for n in range(length):
        g.append(g[-1] * weight(p, a, b, n))  # M02
    return g


def gap(v):
    return [y - x for x, y in zip(v, v[1:])]  # M03


def backward(v, k, start=0):
    total = F(0)
    for j in range(k + 1):
        total += (-1) ** j * math.comb(k, j) * v[start + j]  # M04
    return total


def iterback(v, k):
    for unused in range(k):
        v = [x - y for x, y in zip(v, v[1:])]
    return v[0]


def logtest(p, a, b, n, k):
    out = F(1)
    for j in range(k + 1):
        exponent = (-1) ** (j + 1) * math.comb(k, j)  # M05
        out *= weight(p, a, b, n + j) ** exponent  # M06
    return out


def det2(v, n=0):
    return v[n] * v[n + 2] - v[n + 1] ** 2  # M07


def det3(v):
    a, b, c, d, e = v[:5]
    return a * c * e + 2 * b * c * d - a * d * d - e * b * b - c ** 3  # M08


def fraction_free_det(rows):
    # Bareiss elimination with row pivoting. The entries may be rational.
    m = [list(row) for row in rows]
    parity, previous = 1, F(1)
    for i in range(len(m) - 1):
        pivot = next((j for j in range(i, len(m)) if m[j][i]), None)
        if pivot is None:
            return F(0)
        if pivot != i:
            m[pivot], m[i] = m[i], m[pivot]
            parity = -parity
        for j in range(i + 1, len(m)):
            for k in range(i + 1, len(m)):
                m[j][k] = F(m[i][i] * m[j][k] - m[j][i] * m[i][k], previous)  # M33
        previous = m[i][i]
    return parity * m[-1][-1]


def hankel(v, order, offset=0):
    if order > 3:
        return fraction_free_det([v[offset + i:offset + i + order] for i in range(order)])
    ans = F(0)
    for perm in itertools.permutations(range(order)):
        inv = sum(x > y for i, x in enumerate(perm) for y in perm[i + 1:])
        ans += (-1) ** inv * math.prod(v[offset + i + j] for i, j in enumerate(perm))  # M09
    return ans


def deficit(a, b, j):
    return (b - a) * (-b) ** (j - 1)  # M10


def logatom(a, b, j):
    return F((-a) ** j - (-b) ** j, j)  # M11


def coeff(p, a, b, j):
    return F(p * (b - p ** (j - 1) * a), p ** j - 1)  # M12


def charges(p, a, b, size):
    c = [F(1)]
    for j in range(1, size + 1):
        c.append(c[-1] * coeff(p, a, b, j))  # M13
    return c


def deltaratio(q, a, b, n):
    return q * F(1 + a * q ** n, 1 + b * q ** (n + 1))  # M14


def sqrt_def(a, b, order):
    h = [F(1)]
    for j in range(1, order + 1):
        middle = sum(h[i] * h[j - i] for i in range(1, j))
        h.append(F(-deficit(a, b, j) - middle, 2))  # M15
    return [-x for x in h[1:]]


def coefficients_power(a, b, theta, order):
    # (1+at)(1+bt)H'(t)=theta(a-b)H(t), with H(0)=1.
    h = [F(1), theta * (a - b)]
    for j in range(1, order):
        term = (theta * (a - b) - j * (a + b)) * h[j]  # M30
        h.append(F(term - (j - 1) * a * b * h[j - 1], j + 1))  # M31
    return [-x for x in h[1:]]


def normalized_d3(p, a, b, n):
    x = p ** n
    common = p ** 2 * x ** 3 * (p - 1) ** 2 * (p ** 2 - 1)
    sign_term = (b - a) ** 2 * (b - p * a)  # M32
    numerator = common * sign_term * (a + x) ** 2 * (a + p * x)
    denom = (b + x) ** 3 * (b + p * x) ** 3 * (b + p ** 2 * x) ** 2 * (b + p ** 3 * x)
    return F(numerator, denom)


def sectors(a, b):
    cuts = [
        ('I', a <= b <= 0),  # M16
        ('II', 0 <= b <= -a),  # M17
        ('III', 0 <= -a <= b),  # M18
        ('IV', 0 <= a <= b),  # M19
        ('V', 0 <= b <= a),  # M20
        ('VI', 0 <= -b <= a),  # M21
        ('VII', 0 <= a <= -b),  # M22
        ('VIII', b <= a <= 0),  # M23
    ]
    return tuple(key for key, ok in cuts if ok)


def properties(p, a, b):
    diagonal = a == b
    ray = False
    if 0 < a < b:
        val = a
        while val < b:
            val *= p  # M24
        ray = val == b
    bf = diagonal or a < b <= 0  # M25
    mid = diagonal or (a < b and a + b <= 0)  # M26
    sn = diagonal or (a < b and (a <= 0 or ray))  # M27
    che = diagonal or (b < a and p * a <= b)  # M28
    raw = diagonal or (a < b and a + 3 * b <= 0)  # M29
    return tuple(int(x) for x in (bf, mid, sn, che, raw))


def sgn(x):
    return int(x > 0) - int(x < 0)


def run_checks():
    samples = [
        (-3, -1, 'I', '11101'), (-3, 0, 'I II', '11101'), (-3, 1, 'II', '01101'),
        (-3, 2, 'II', '01100'), (-2, 2, 'II III', '01100'), (-1, 3, 'III', '00100'),
        (0, 3, 'III IV', '00100'), (1, 3, 'IV', '00000'), (1, 2, 'IV', '00100'),
        (2, 2, 'IV V', '11111'), (3, 1, 'V', '00000'), (3, 0, 'V VI', '00000'),
        (3, -1, 'VI', '00000'), (3, -3, 'VI VII', '00000'), (1, -3, 'VII', '00000'),
        (0, -3, 'VII VIII', '00000'), (-1, -3, 'VIII', '00000'), (-1, -2, 'VIII', '00010'),
        (-2, -3, 'VIII', '00010'), (-2, -2, 'I VIII', '11111'),
        (0, 0, 'I II III IV V VI VII VIII', '11111'), (-4, 1, 'II', '01101'), (-2, 1, 'II', '01100'),
    ]
    ck(fraction_free_det([[0, 1], [1, 0]]) == -1, 'pivot sign')
    ck(fraction_free_det([[1, 2, 3], [4, 5, 6], [7, 8, 10]]) == -3, 'Bareiss witness')
    ck(fraction_free_det([[1, 1], [2, 2]]) == 0, 'singular witness')
    for x, y, regions, flags in samples:
        a, b = F(x, 5), F(y, 5)
        ck(' '.join(sectors(a, b)) == regions, 'closed chart')
        ck(''.join(map(str, properties(2, a, b))) == flags, 'truth table')
    ps = (F(5, 4), F(3, 2), F(2), F(3))
    grid = 0
    for p, x, y in itertools.product(ps, range(-3, 4), range(-3, 4)):
        a, b = F(x, 4), F(y, 4)
        q = F(1, p)
        c = charges(p, a, b, 8)
        g = moments(p, a, b, 8)
        h = gap(g)
        for n in range(5):
            t = q ** n
            w = weight(p, a, b, n)
            ck(w == F(1 + a * t, 1 + b * t), 'rational weights')
            ck(g[n + 1] == g[n] * F(1 + a * t, 1 + b * t), 'moment recurrence')
            ck(h[n] == g[n] * F((a - b) * t, 1 + b * t), 'forward differences')
            ck(h[n + 1] == h[n] * deltaratio(q, a, b, n), 'increment ratio')
            ck(sgn(det2(g, n)) == sgn(b - a), 'hyponormal minor')
            ck(det2(g, n) == hankel(g, 2, n), 'permutation minor')
            if a != b:
                ck(sgn(det2(h, n)) == sgn(q * b - a), 'increment minor')
        for n in (0, 1, 2):
            ck(hankel(g, 3, n) == g[n] ** 3 * normalized_d3(p, a, b, n), 'third order factorization')
        for theta in (F(1, 3), F(1, 2), F(2, 3), F(1)):
            dd = coefficients_power(a, b, theta, 8)
            slope = (1 - theta) * a + (1 + theta) * b
            ck(2 * dd[1] == -theta * (b - a) * slope, 'power threshold')
            if a < b:
                ck((min(dd) >= 0) == (slope <= 0), 'power sign ranges')
            if theta == F(1, 2):
                ck(dd == sqrt_def(a, b, 8), 'independent square-root coefficients')
            if theta == 1:
                ck(dd == [deficit(a, b, j) for j in range(1, 9)], 'power one')
        ck(det3(g) == hankel(g, 3), 'third order minor')
        if a == b:
            ck(g == [1] * len(g) and h == [0] * len(h), 'diagonal')
        for j in range(1, 9):
            ck((1 - q ** j) * c[j] == (q ** (j - 1) * b - a) * c[j - 1], 'charge transport')
            ck(deficit(a, b, j) == (b - a if j == 1 else -b * deficit(a, b, j - 1)), 'deficit atoms')
            ck(j * logatom(a, b, j) == (-1) ** (j + 1) * (b ** j - a ** j), 'log atoms')
        ck(sqrt_def(a, b, 2)[1] == F((a - b) * (a + 3 * b), 8), 'root second atom')
        if a <= b and a + 3 * b <= 0:
            ck(min(sqrt_def(a, b, 9)) >= 0, 'root admissible signs')
        grid += 1
    for p in ps:
        for k in range(1, 6):
            for sign in (-1, 1):
                a, b = sign * F(1, 2 * p ** k), F(sign, 2)
                c = charges(p, a, b, k + 4)
                ck(c[k] != 0 and not any(c[k + 1:]), 'truncation index')
                g = moments(p, a, b, 9)
                for n, val in enumerate(g):
                    obs = sum(c[j] * F(1, p ** (j * n)) for j in range(k + 1))
                    ck(obs == sum(c) * val, 'finite measure moments')
                _, mid, sn, che, _ = properties(p, a, b)
                ck((mid, sn, che) == (0, int(sign > 0), int(sign < 0 and k == 1)), 'two ray signs')
        for k in range(1, 5):
            b = F(1, 2)
            a = F(2 * b, (1 + p) * p ** (k - 1))
            c = charges(p, a, b, k + 1)
            ck(min(c[:k + 1]) > 0 and c[k + 1] < 0, 'first negative charge')
            g = moments(p, a, b, 2 * k + 3)
            for n in (0, 1):
                ck(hankel(g, k + 1, n) > 0 and hankel(g, k + 2, n) < 0, 'sector IV strips')
    a, b = F(-3, 4), F(1, 2)
    v = [1 - weight(2, a, b, n) for n in range(9)]
    ck(backward(v, 4) == F(-7, 561) == iterback(v, 4), 'fourth difference')
    a, b = F(-1, 2), F(1, 8)
    v = [1 - weight(2, a, b, n) for n in range(9)]
    ck(backward(v, 6) == F(-6534920, 13781735253) == iterback(v, 6), 'sixth difference')
    a, b = 0, F(3, 4)
    z = logtest(2, a, b, 0, 5)
    w = [weight(2, a, b, j) for j in range(6)]
    ck(z == F(w[1] ** 5 * w[3] ** 10 * w[5], w[0] * w[2] ** 10 * w[4] ** 5) < 1, 'log fifth')
    ck(logtest(2, F(-1, 8), b, 0, 6) < 1, 'sector III log sixth')
    g = moments(2, F(1, 2), F(2, 3), 5)
    ck(det2(g) == F(27, 800) and det3(g) == F(-19683, 521830400), 'IV explicit')
    g = moments(2, F(-1, 3), F(-3, 4), 6)
    ck(det2(g) == F(-32, 9) and det2(gap(g)) == F(-32, 1053), 'VIII explicit')
    ck(backward(gap(g), 5) == F(-1415893, 419120325), 'increment fifth difference')
    return grid, len(samples), z


MUT = [
    ('+ a,', '- a,'), ('g[-1] *', 'g[-1] +'), ('y - x', 'x - y'), ('(-1) ** j', '1 ** j'),
    ('(j + 1)', 'j'), ('** exponent', '** (-exponent)'), ('- v[n + 1]', '+ v[n + 1]'),
    ('+ 2 *', '+ 3 *'), ('(-1) ** inv', '1 ** inv'), ('(-b) **', 'b **'),
    ('(-a) ** j -', '(-a) ** j +'), ('p ** (j - 1)', 'p ** j'), ('c[-1] *', 'c[-1] +'),
    ('(n + 1)', 'n'), (' - middle', ' + middle'), ('a <= b', 'a < b'), ('0 <= b', '0 < b'),
    ('-a <= b', '-a < b'), ('a <= b', 'a < b'), ('b <= a', 'b < a'), ('-b <= a', '-b < a'),
    ('a <= -b', 'a < -b'), ('b <= a', 'b < a'), ('val *= p', 'val *= p * p'),
    ('b <= 0', 'b < 0'), ('a + b <= 0', 'a + b < 0'), ('a <= 0', 'a < 0'),
    ('p * a <= b', 'p * a < b'), ('3 * b', '2 * b'),
    ('- j *', '+ j *'), ('term -', 'term +'), ('b - p * a', 'b + p * a'),
    (' - m[j][i]', ' + m[j][i]'),
]


def audit_source(raw):
    ck(raw.isascii() and b'\r' not in raw and raw.endswith(b'\n'), 'encoding')
    ck(max(map(len, raw.splitlines())) <= 115, 'line width')
    tree = ast.parse(raw)
    bad_nodes = {'Div', 'Assert'}
    ck(not any(type(node).__name__ in bad_nodes for node in ast.walk(tree)), 'syntax constraints')
    allowed = (int, str, bytes, type(None))
    ck(all(isinstance(n.value, allowed) for n in ast.walk(tree) if isinstance(n, ast.Constant)), 'literals')


def mutate(raw):
    audit_source(raw)
    lines = raw.decode('ascii').splitlines(keepends=True)
    executed = 0
    with tempfile.TemporaryDirectory(prefix='grws-') as td:
        for j, (old, new) in enumerate(MUT, 1):
            marker = '# M%02d' % j
            idxs = [i for i, line in enumerate(lines) if line.rstrip().endswith(marker)]
            ck(len(idxs) == 1 and lines[idxs[0]].count(old) == 1, 'mutation target %d' % j)
            idx = idxs[0]
            changed = lines.copy()
            changed[idx] = lines[idx].replace(old, new, 1)
            ck(sum(x != y for x, y in zip(changed, lines)) == 1, 'physical edit')
            target = os.path.join(td, 'mut-%02d.py' % j)
            with open(target, 'wb') as fobj:
                fobj.write(''.join(changed).encode('ascii'))
            for flags in (['-B', '-S'], ['-B', '-S', '-O']):
                cmd = [sys.executable] + flags + [target, '--check']
                r = subprocess.run(cmd, capture_output=True, timeout=120)
                ck(r.returncode == 3 and not r.stderr and r.stdout.startswith(b'REJECT '), 'mutant %d' % j)
                executed += 1
    return executed


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding='utf-8', errors='strict', newline='\n')
    try:
        grid, rows, z = run_checks()
        if sys.argv[1:] == ['--check']:
            print('PASS semantic checks')
            return 0
        ck(not sys.argv[1:], 'arguments')
        raw = Path(__file__).read_bytes()
        runs = mutate(raw)
        print('PASS geometric shifts: %d grid points; %d labelled rows' % (grid, rows))
        print('p in {5/4,3/2,2,3}; 40 signed resonance rays; 16 open strips, two Hankel offsets')
        print('BF differences: -7/561 and -6534920/13781735253; MID log fifth exp = %s' % z)
        print('Hankel witnesses: 27/800, -19683/521830400, -32/9, -32/1053')
        print('%d physical single-line mutations; %d semantic rejections, empty stderr' % (len(MUT), runs))
        print('source SHA-256:', hashlib.sha256(raw).hexdigest())
        return 0
    except Reject as exc:
        print('REJECT %s' % exc)
        return 3


if __name__ == '__main__':
    sys.exit(main())
