"""Exact checks for the elastic gap chain. Run --mutations for physical source tests."""
import ast
import itertools
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path


def need(flag, tag):
    if not flag:
        raise ValueError(tag)


def quotient(x, y):
    return F(x) * F(1, y)


def prod(values):
    ans = 1
    for value in values:
        ans *= value
    return ans


def positions(g):
    x = [0]
    for s in g:
        x.append(x[-1] + s)
    return tuple(x)


def gaps(x):
    return tuple(b - a for a, b in zip(x, x[1:]))


def gen(g, m, a, b):
    x = positions(g)
    n = len(m)
    rates = {}
    for i in range(n):
        stack = [j for j in range(n) if x[j] == x[i]]
        for step, table, valid in [(-1, a, i == stack[0]), (1, b, i == stack[-1])]:
            if valid:
                y = list(x)
                y[i] += step
                h = gaps(y)
                rate = quotient(sum(m[j] * table[j] for j in stack), m[i])
                if rate:
                    rates[h] = rates.get(h, 0) + rate
    return rates


def oracle(g, m, a, b):
    cuts = [0] + [i + 1 for i, value in enumerate(g) if value] + [len(m)]
    rates = {}
    for l, r in zip(cuts, cuts[1:]):
        for i, s, table in [(l, -1, a), (r - 1, 1, b)]:
            y = list(g)
            if i:
                y[i - 1] += s
            if i < len(g):
                y[i] -= s
            rate = sum(F(m[h], m[i]) * table[h] for h in range(l, r))
            if rate:
                key = tuple(y)
                rates[key] = rates.get(key, 0) + rate
    return rates


def qint(h, t):
    return sum(t ** j for j in range(h))


def weight(g, t):
    n = len(g) + 1
    power = -sum(i * (n - i) * s for i, s in enumerate(g, 1))
    out = t ** power
    run = 1
    for s in g:
        if s == 0:
            run += 1
            out = quotient(out, qint(run, t))
        else:
            run = 1
    return out


def model(n, t, m):
    a = [quotient(t ** i, m[i]) for i in range(n)]
    b = [quotient(t ** (n - 1 - i), m[i]) for i in range(n)]
    return a, b


def loop(path, m, a, b):
    pairs = list(zip(path, path[1:] + path[:1]))
    return tuple(prod(gen(x, m, a, b).get(y, 0) for x, y in side) for side in
                 (pairs, [(y, x) for x, y in pairs]))


def square(n, l, r):
    x = [3 * i if i < l else (3 * l if i <= r else 3 * (i - r + l)) for i in range(n)]
    path = [gaps(x)]
    for i, s in [(l, -1), (r, 1), (l, 1)]:
        x[i] += s
        path.append(gaps(x))
    return path


def bulk(n):
    x = [3 * i for i in range(n)]
    p = []
    for i in range(n):
        p.append(gaps(x))
        x[i] += 1
    return p


def locus(A, B):
    n = len(A)
    eq1 = prod(A) == prod(B)
    eq2 = [A[j] * B[j] == A[j + 1] * B[j + 1] for j in range(n - 1)]
    eq3 = [A[j] * A[j + 2] == A[j + 1] ** 2 for j in range(n - 2)]
    return eq1, eq2, eq3


def witness(n):
    m = list(range(2, n + 2))
    for k in range(n - 1):
        A = [F(1)] * n
        B = [F(2) ** (n - k - 1 if i <= k else -k - 1) for i in range(n)]
        g, h, z = locus(A, B)
        need(g and h == [k != i for i in range(n - 1)] and all(z), 'isolated pair')
        a, b = ([quotient(w, u) for w, u in zip(v, m)] for v in (A, B))
        x, y = loop(square(n, k, k + 1), m, a, b)
        need(x != y, 'pair square')
    for k in range(n - 2):
        d = [max(0, i - k - 1) for i in range(n)]
        A = [F(2) ** (n * v - sum(d)) for v in d]
        B = [F(1, v) for v in A]
        g, h, z = locus(A, B)
        need(g and all(h) and z == [k != i for i in range(n - 2)], 'isolated triple')
        a, b = ([quotient(w, u) for w, u in zip(v, m)] for v in (A, B))
        x, y = loop(square(n, k, k + 2), m, a, b)
        need(x != y, 'triple square')
    A, B = [1] * n, [2] * n
    g, h, z = locus(A, B)
    need(not g and all(h + z), 'isolated bulk')
    a, b = ([quotient(w, u) for w, u in zip(v, m)] for v in (A, B))
    p, q = loop(bulk(n), m, a, b)
    need(p == q * 2 ** n, 'bulk loop')


def symbolic(n):
    # Laurent monomials for A_i=t^i and B_i=t^(n-1-i). Compare both interval convolution multisets.
    for l in range(n):
        for r in range(l + 1, n):
            left = sorted(i + n - 1 - j for i in range(l, r + 1) for j in range(l + 1, r + 1))
            right = sorted(i + n - 1 - j for i in range(l, r) for j in range(l, r + 1))
            need(left == right, 'formal Laurent coefficients')


def box(n, m, t, bound):
    a, b = model(n, t, m)
    need(locus([s * v for s, v in zip(a, m)], [s * v for s, v in zip(b, m)])
         == (True, [True] * (n - 1), [True] * (n - 2)), 'model locus')
    states = list(itertools.product(range(bound + 1), repeat=n - 1))
    rates = {g: gen(g, m, a, b) for g in states}
    count = 0
    for g, row in rates.items():
        need(row == oracle(g, m, a, b), 'oracle')
        for h, rate in row.items():
            if h in rates:
                need(weight(g, t) * rate == weight(h, t) * rates[h].get(g, 0), 'flux')
                count += 1
    return len(states), count


def checks():
    for g in [(0, 0, 0), (0, 1, 0, 2), (3, 0, 1)]:
        need(gaps(positions(g)) == g, 'coordinate round trip')
    need(weight((0, 0), F(2)) == F(1, 21), 'corner')
    need(weight((1, 1), F(2)) == F(1, 16), 'bulk weight')
    need(weight((0, 2, 0), F(2)) == F(1, 2304), 'two pairs')
    need(qint(3, F(2)) == 7 and quotient(5, 3) == F(5, 3), 'arithmetic')
    need(loop([(1, 1), (0, 2), (0, 1)], [1] * 3, [1, 1, 2], [2, 1, 1]) == (4, 6), 'figure')
    need(loop([(1, 1), (2, 1), (1, 2)], [1] * 3, [2, 3, 5], [3, 4, 6]) == (30, 72), 'triangle')
    need(gen((0, 0), [2, 3, 5], [2, 1, 0], [0, 1, 2]) == {(1, 0): F(7, 2), (0, 1): F(13, 5)}, 'mass')
    need(not gen((0, 1), [1] * 3, [0] * 3, [0] * 3), 'frozen')
    need(gen((0,), [1, 2], [1, 2], [2, 3]) == {(1,): 9}, 'two-particle merged directions')
    corner = square(3, 0, 2)
    need(loop(corner, [1] * 3, [1, 2, F(1, 2)], [1, F(1, 2), 2]) == (F(35, 8), F(21, 4)), 'corner loop')
    inactive = gen((0, 3), [1] * 3, [1, 0, 1], [1, 0, 1])
    need(inactive[(1, 2)] > 0 and (0, 3) not in gen((1, 2), [1] * 3, [1, 0, 1], [1, 0, 1]), 'one way')
    for n in (3, 4, 5):
        witness(n)
        symbolic(n)
        for family, m in [('equal', [1] * n), ('unequal', list(range(2, n + 2)))]:
            s, e = box(n, m, F(2), 3)
            need(e == {3: 66, 4: 336, 5: 1632}[n], 'internal edge count')
            print('N=%d %s M=3 states=%d directed=%d' % (n, family, s, e))
    need(box(3, [1, 2, 4], F(1), 2) == (9, 32), 'critical nonsummable')
    need(box(3, [1, 3, 2], F(1, 2), 2) == (9, 32), 'subcritical nonsummable')


def mutation_pairs():
    return [
        ('F(1, y)', 'F(1, y + 1)'),
        ('ans *= value', 'ans += value'),
        ('x[-1] + s', 'x[-1] - s'),
        ('b - a for a, b', 'a - b for a, b'),
        ('x[j] == x[i]', 'j == i'),
        ('i == stack[0]', 'i == stack[-1]'),
        ('i == stack[-1])]:', 'i == stack[0])]:'),
        ('y[i] += step', 'y[i] -= step'),
        ('m[j] * table[j]', 'm[i] * table[j]'),
        ('for j in stack), m[i]', 'for j in stack), m[0]'),
        ('rates.get(h, 0) + rate', 'rate'),
        ('i + 1 for i, value', 'i for i, value'),
        ('(r - 1, 1, b)', '(r - 1, 1, a)'),
        ('y[i - 1] += s', 'y[i - 1] -= s'),
        ('y[i] -= s', 'y[i] += s'),
        ('F(m[h], m[i])', 'F(m[i], m[h])'),
        ('range(h))', 'range(1, h + 1))'),
        ('power = -sum', 'power = sum'),
        ('i * (n - i) * s', 'i * (n + i) * s'),
        ('run += 1', 'run += 2'),
        ('run = 1\n    return out', 'run = 2\n    return out'),
        ('t ** i, m[i]', 't ** (i + 1), m[i]'),
        ('n - 1 - i), m[i]', 'n - 1 + i), m[i]'),
        ('path[1:] + path[:1]', 'path[1:] + path[-1:]'),
        ('eq1 = prod(A) == prod(B)', 'eq1 = prod(A) != prod(B)'),
        ('A[j + 1] * B[j + 1]', 'A[j + 1] * B[j]'),
        ('A[j + 1] ** 2', 'A[j + 1] ** 3'),
        ('for j in range(l + 1, r + 1)', 'for j in range(l, r + 1)'),
    ]


def mutants():
    data = Path(__file__).read_bytes()
    src = data.decode('ascii')
    main, tail = src.split('\ndef mutation_pairs():', 1)
    need(b'\r' not in data and max(map(len, data.splitlines())) <= 115, 'format')
    tree = ast.parse(src, feature_version=(3, 9))
    need(not any(isinstance(x, (ast.Div, ast.Assert)) for x in ast.walk(tree)), 'syntax')
    need(not any(isinstance(x, ast.Constant) and isinstance(x.value, float) for x in ast.walk(tree)), 'numeric')
    rows = mutation_pairs()
    with tempfile.TemporaryDirectory() as work:
        path = Path(work, 'mutant.py')
        for index, (old, new) in enumerate(rows, 1):
            need(main.count(old) == 1, 'target %d' % index)
            content = main.replace(old, new) + '\ndef mutation_pairs():' + tail
            ast.parse(content)
            path.write_bytes(content.encode('ascii'))
            for flags in [[], ['-O']]:
                cmd = [sys.executable, '-B', '-S'] + flags + [os.fspath(path)]
                r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
                end = r.stderr.splitlines()[-1:] or [b'']
                need(r.returncode != 0 and end[0].startswith(b'ValueError: '), 'survivor %d' % index)
            print('mutant %02d killed in both modes' % index)
    print('physical mutants killed: %d/%d' % (len(rows), len(rows)))


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
    sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))
    if sys.argv[1:] == ['--mutations']:
        mutants()
    elif not sys.argv[1:]:
        checks()
    else:
        raise SystemExit('usage: python verify.py [--mutations]')
