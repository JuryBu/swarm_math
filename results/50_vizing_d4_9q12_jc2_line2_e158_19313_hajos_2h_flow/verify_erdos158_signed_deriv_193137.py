#!/usr/bin/env python3
"""Exact rational arithmetic and destructive semantic tests; CPython 3.9."""
import ast
import sys
from fractions import Fraction as Q
from math import comb, isqrt
from pathlib import Path


class CheckError(RuntimeError):
    pass


# BEGIN MATH
def up(y, scale):
    root = isqrt(y.numerator * scale * scale // y.denominator)
    return Q(root + 1, scale)


def multi(radii, u):
    k = Q(3, 2)
    v = Q(0)
    for i, r in enumerate(radii):
        for s in radii[i + 1:]:
            a, b = Q(1), Q(r * r, s * s)
            for _ in range(4):
                a, b = (a + b) * Q(1, 2), up(a * b, 10 ** 10)
            k += Q(r, s) * Q(1, a)
            v += Q(r * s, r * r + s * s)
    return k * u * u - Q(15, 2) * u - 12 * v


def shift(p, left, step):
    n = len(p) - 1
    return [sum(p[i] * comb(i, j) * left ** (i - j) * step ** j for i in range(j, n + 1)) for j in range(n + 1)]


def bern(p, lo, hi):
    c = shift(p, lo, hi - lo)
    n = len(c) - 1
    return [sum(Q(comb(i, j), comb(n, j)) * c[j] for j in range(i + 1)) for i in range(n + 1)]


def wall(u):
    p = [sum(comb(2, i) * comb(4, k - i) * 2 ** (2 - i) * 4 ** (4 - k + i)
             for i in range(max(0, k - 4), min(2, k) + 1)) for k in range(7)]
    p[3] -= 32 * u ** 4
    return tuple(min(bern(p, k, k + 1)) for k in (2, 3)) + (min(shift(p, 4, 1)),)


def phase(v):
    q = len(v)
    conv = [sum(v[r] * v[(s - r) % q] for r in range(q)) for s in range(q)]
    return q * sum(x * x for x in conv) - sum(v) ** 4


def fiber(q, h):
    whole = macro = energy = Q(0)
    for s in range(q):
        row = [h[r, (s - r) % q] for r in range(q)]
        whole += Q(2 * sum((x + y) ** 2 for x in row for y in row), q ** 3)
        macro += Q(4 * sum(row) ** 2, q ** 3)
        energy += Q(4 * sum(x ** 2 for x in row), q ** 2)
    return whole, macro, energy


def slots(a, x, y):
    cells = {}
    for i in a:
        for j in a:
            cells.setdefault(i + j, []).append(x[i] * y[j] + y[i] * x[j])
    loose = variation = total = 0
    for row in cells.values():
        loose += (4 - len(row)) * sum(t * t for t in row)
        variation += sum((v - w) ** 2 for i, v in enumerate(row) for w in row[i + 1:])
        total += sum(row) ** 2
    return loose, variation, total

def agmbox(r, scale):
    lowa = uppa = scale
    n = r.numerator * r.numerator * scale
    d = r.denominator * r.denominator
    lowb, uppb = n // d, (n + d - 1) // d
    for _ in range(5):
        lowa, lowb = (lowa + lowb) // 2, isqrt(lowa * lowb)
        uppa, uppb = (uppa + uppb + 1) // 2, isqrt(uppa * uppb) + 1
    return Q(lowb, scale), Q(uppa, scale)


def wallbracket():
    lower = Q(288535, 100000)
    point = Q(17, 48)
    upper = agmbox(point, 10 ** 12)[1] * (Q(1, point) + Q(4, 1 + point * point))
    todo = [(Q(1, 32), Q(1), 0)]
    leaves, depth, cover = 0, 0, Q(0)
    while todo:
        l, r, d = todo.pop()
        test = agmbox(l, 10 ** 12)[0] * (Q(1, r) + Q(4, 1 + r * r))
        if test >= lower:
            leaves += 1
            depth = max(d, depth)
            cover += r - l
        elif d < 20:
            mid = (l + r) * Q(1, 2)
            todo.extend(((l, mid, d + 1), (mid, r, d + 1)))
        else:
            return 0, 0, cover, upper
    return leaves, depth, cover, upper


def affine(k):
    v = Q(3, 16) - k * Q(1, 2) + k * k
    j = Q(1, 16) - k * Q(1, 4) + k * k * Q(1, 2)
    return v, j


def poly(u):
    return u ** 3 - 4 * u ** 2 + 40 * u - 108

# END MATH


def need(ok, label):
    if not ok:
        raise CheckError(label)


def suite(m):
    need(m['up'](Q(2), 10) == Q(3, 2) and m['up'](Q(2, 3), 10) == Q(9, 10), 'upper radical')
    radii = (10, 19, 36)
    u = Q(2963, 1000)
    expected = Q(650848962541102511562694643493459482232292025687, 2173151285817674091568191789125071447165433882000000)
    need(m['multi'](radii, u) == expected and expected > 0, 'three-radius gap')
    need(Q(6, 5) * (8 * Q(36, 25) - 6) > 5 and Q(36, 25) < u * Q(1, 2) < Q(3, 2) < Q(25, 16), 'box derivative')
    need(m['shift']([2, -3, 5], 3, -2) == [38, -54, 20], 'power translation')
    need(m['bern']([2, -3, 5], 3, 5) == [38, 65, 112], 'Bernstein conversion')
    need(m['wall'](Q(72, 25)) == (Q(228254041, 390625), Q(463928206, 1171875), 1), 'positive wall')
    for k in (Q(0), Q(1, 4), Q(3, 7)):
        v, j = m['affine'](k)
        need(v == Q(1, 8) + (k - Q(1, 4)) ** 2 and j == Q(1, 32) + (k - Q(1, 4)) ** 2 * Q(1, 2), 'affine integrals')
        need(Q(1, 2) - 2 * k + 2 * k * k == 2 * (k - Q(1, 2)) ** 2, 'weight derivative')
        need(Q(1, 8) - k + 2 * k * k == 2 * (k - Q(1, 4)) ** 2, 'slot derivative')
    for h in (Q(2), Q(3), Q(5, 2), Q(293, 100)):
        need(m['poly'](h) == h * (h - 2) ** 2 + 36 * h - 108, 'cubic elimination')
    lo, hi = Q(292966, 100000), Q(292967, 100000)
    need(m['poly'](lo) < 0 < m['poly'](hi) and m['poly'](Q(293, 100)) == Q(14157, 10 ** 6), 'cubic interval')
    need(Q(11, 80) * (1 + 9 * Q(6, 5) * Q(4, 3)) > Q(10, 16) and 9 * Q(6, 5) ** 2 + Q(3, 4) ** 2 > Q(27, 2), 'monotone gap')
    base = m['agmbox'](Q(1, 2), 10 ** 12)
    need(Q(560, 1000) < base[0] <= base[1] < Q(562, 1000), 'AGM enclosure')
    leaves, depth, cover, upper = m['wallbracket']()
    need((leaves, depth, cover) == (3526, 19, Q(31, 32)) and Q(288535, 100000) < upper < Q(288537, 100000), 'global wall enclosure')
    for q in (2, 3, 4, 5, 8):
        v = list(range(q))
        p = sum(v)
        corr = [sum(v[i] * v[(i + k) % q] for i in range(q)) for k in range(q)]
        target = q * sum(c * c for c in corr) - p ** 4
        need(m['phase'](v) == target and target > 0 and m['phase']([3] * q) == 0, 'finite Parseval')
        for d in (0, 1, 3):
            h = {(i, j): (d + i) * (d + j) - int(i == j) for i in range(q) for j in range(q)}
            raw, ma, en = m['fiber'](q, h)
            target_en = Q(4 * sum(w * w for w in h.values()), q * q)
            target_ma = Q(4 * sum(sum(h[i, j] for i, j in h if (i + j) % q == s) ** 2 for s in range(q)), q ** 3)
            need((raw, ma, en) == (target_ma + target_en, target_ma, target_en), 'two-pair accounting')
    cases = nonflat = 0
    x, y = [i + 2 for i in range(8)], [3 - i * i for i in range(8)]
    for mask in range(1, 256):
        a = [i for i in range(8) if mask & (1 << i)]
        rep = {s: [(i, j) for i in a for j in a if i + j == s] for s in range(15)}
        if max(map(len, rep.values())) > 4:
            continue
        lo, va, ta = m['slots'](a, x, y)
        eng = sum((x[i] * y[j] + x[j] * y[i]) ** 2 for i in a for j in a)
        sums = [sum(x[i] * y[j] + x[j] * y[i] for i, j in pairs) for pairs in rep.values()]
        need(min(lo, va) >= 0 and lo + va + ta == 4 * eng and ta == sum(s * s for s in sums), 'integer slots')
        cases += 1
        nonflat += int(va > 0)
    need(cases > 100 and nonflat > 40, 'integer-family coverage')
    return cases, nonflat


def destructive(core):
    changes = {
        'agmbox': [('isqrt(lowa * lowb)', 'isqrt(lowa * lowb) // 2'), ('uppa + uppb + 1', 'uppa + 2 * uppb + 1')],
        'wallbracket': [('Q(17, 48)', 'Q(17, 40)'), ('todo.extend(((l, mid, d + 1), (mid, r, d + 1)))', 'todo.extend(((l, mid, d + 1),))')],
        'affine': [('Q(3, 16) - k', 'Q(1, 16) - k'), ('k * Q(1, 4) + k', 'k * Q(1, 3) + k')],
        'poly': [('40 * u - 108', '39 * u - 108'), ('4 * u ** 2', '3 * u ** 2')],
        'up': [('root + 1', 'root + 0'), ('scale * scale //', 'scale * 1 //')],
        'multi': [('range(4)', 'range(2)'), ('12 * v', '11 * v')],
        'shift': [('step ** j', 'step ** 0'), ('comb(i, j) * left', '1 * left')],
        'bern': [('hi - lo', 'hi + lo'), ('Q(comb(i, j), comb(n, j))', 'Q(1, comb(n, j))')],
        'wall': [('p[3] -=', 'p[2] -='), ('32 * u ** 4', '31 * u ** 4')],
        'phase': [('sum(v) ** 4', 'sum(v) ** 2'), ('x * x for x in conv', 'x + x for x in conv')],
        'fiber': [('(x + y) ** 2', '(x - y) ** 2'), ('4 * sum(row) ** 2', '3 * sum(row) ** 2')],
        'slots': [('4 - len(row)', '3 - len(row)'), ('for w in row[i + 1:]', 'for w in row[i + 2:]')],
    }
    parsed = ast.parse(core)
    functions = {f.name: ast.get_source_segment(core, f) for f in parsed.body if isinstance(f, ast.FunctionDef)}
    need(set(functions) == set(changes), 'production coverage')
    kills = 0
    for name, pairs in changes.items():
        need(len(pairs) >= 2, 'two mutants')
        for old, new in pairs:
            need(core.count(old) == 1 and functions[name].count(old) == 1, 'unique source anchor')
            scope = dict(Q=Q, isqrt=isqrt, comb=comb)
            exec(compile(core.replace(old, new), '<mutant>', 'exec'), scope)
            try:
                suite(scope)
            except CheckError:
                kills += 1
            else:
                raise CheckError('survived: ' + name + ' ' + old)
    return kills


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    raw = Path(__file__).read_bytes()
    need(not raw.startswith(b'\xef\xbb\xbf') and b'\r' not in raw and raw.endswith(b'\n') and max(map(len, raw.splitlines())) <= 240, 'encoding')
    source = raw.decode('utf-8')
    tree = ast.parse(source)
    for node in ast.walk(tree):
        need(not isinstance(node, (ast.Div, ast.Assert)) and type(node).__name__ != 'Match', 'forbidden AST')
        need(not isinstance(node, ast.Constant) or not isinstance(node.value, float), 'no floating constants')
        need(not isinstance(node, ast.Attribute) or node.attr != 'bit_count', '3.9 portability')
        need(not isinstance(node, ast.BinOp) or not isinstance(node.op, ast.Pow) or not isinstance(node.right, ast.UnaryOp), 'no negative powers')
    core = source.split('# BEGIN MATH\n', 1)[1].split('# END MATH\n', 1)[0]
    ca, nf = suite(globals())
    kills = destructive(core)
    print('Erdos 158 stage | rational checks PASS')
    print('u <= cubic root in (2.92966,2.92967) | three radii u < 2963/1000 | positive-mixture wall 72/25 | quadratic Gaussian-slot wall 2')
    print('residue moduli 2,3,4,5,8 | integer families %d; nonzero within-slot variance %d' % (ca, nf))
    print('positive-mixture critical gap [2.88535,2.88537) | certified leaves 3526')
    print('production kernels 12/12 | semantic mutants %d/24 | no native-OS inference' % kills)


if __name__ == '__main__':
    main()
