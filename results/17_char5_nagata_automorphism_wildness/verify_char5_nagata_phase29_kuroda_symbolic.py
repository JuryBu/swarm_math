import ast
import json
import sys
from collections import Counter
from itertools import permutations, product
from math import comb
from pathlib import Path


class CheckError(RuntimeError):
    pass


def cofactor(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) +
            a[1] * (b[2] * c[0] - b[0] * c[2]) +
            a[2] * (b[0] * c[1] - b[1] * c[0])) % 5


def polyproduct(a, b):
    data = Counter()
    for (i, j), u in a.items():
        for (k, h), v in b.items():
            data[i + k, j + h] += u * v
    return {e: c % 5 for e, c in data.items() if c % 5}


def edge(q, packet, blocks):
    data = Counter(packet)
    for digit, cells in blocks:
        for n, value in cells.items():
            data[q * n + digit] += value
    return data[q - 1] % 5


def meeting(x, y, z, a, b):
    yy = (y + a * z ** 2) % 5
    xx = (x + (yy - a * z ** 2) * z + b * yy ** 2) % 5
    zz = (z + (xx - b * yy ** 2) * yy) % 5
    return xx, yy, zz


def schedules(word):
    return (all(a != b for a, b in zip(word, word[1:])) and
            set('xy') <= set(word[:3]) and word[0] in word[1:] and word[3] in word[:3] and
            (word[0] != word[3] or word[0] == 'z' or word[0] in word[1:3]))


def slicejet(x, y, da, db, dc):
    # Inverse image of (x,y,0); propagate the ordinary derivation through the original Nagata formula.
    original_x = x + 2 * y ** 3
    delta = y ** 2
    dd = original_x * dc + 2 * y * db
    return ((da - 2 * db * delta - 2 * y * dd - dc * delta ** 2) % 5, (db + dc * delta) % 5)


def contact_scores(d, k, tickets):
    return tuple(m * k + (n - 6 * m) * d for n, m in tickets)


def partials(cells, axis):
    data = Counter()
    for i, j, c in cells:
        exp = (i, j)[axis]
        if exp:
            data[(i - (axis == 0), j - (axis == 1))] += exp * c
    return {u: c % 5 for u, c in data.items() if c % 5}


MUTATE = {
    'cofactor': [('b[1] * c[2] - b[2] * c[1]', 'b[1] * c[2] + b[2] * c[1]'),
                 ('b[2] * c[0] - b[0] * c[2]', 'b[0] * c[0] - b[0] * c[2]')],
    'polyproduct': [('i + k, j + h', 'i + h, j + k'), ('u * v', 'u + v')],
    'edge': [('q * n + digit', 'n + digit'), ('data[q - 1]', 'data[q]')],
    'meeting': [('yy - a * z ** 2', 'yy + a * z ** 2'), ('xx - b * yy ** 2', 'xx + b * yy ** 2')],
    'schedules': [('set(word[:3])', 'set(word[:2])'), ("word[0] == 'z'", "word[0] == 'x'")],
    'slicejet': [('original_x * dc', 'original_x * da'), ('2 * db * delta', '3 * db * delta')],
    'contact_scores': [('m * k', 'm * d'), ('6 * m', '5 * m')],
    'partials': [('exp * c', '(exp + 1) * c'), ('i - (axis == 0)', 'i + (axis == 0)')],
}


def checks(env):
    det, mul, trace, meet, allowed, jets, scores, diff = (env[k] for k in MUTATE)
    counts = [0] * 8
    perms = tuple(permutations(range(3)))
    for cells in product(range(2), repeat=9):
        f, g, h = cells[:3], cells[3:6], cells[6:]
        oracle = sum((-1 if (sum(i > j for n, i in enumerate(p) for j in p[n + 1:]) % 2) else 1) *
                     f[p[0]] * g[p[1]] * h[p[2]] for p in perms) % 5
        if det(f, g, h) != oracle:
            raise CheckError('cofactor orientation')
        for u, v in ((0, 1), (1, 0), (3, 2)):
            repl = tuple((z - u * x - v * y) % 5 for x, y, z in zip(f, g, h))
            if det(repl, f, h) != v * oracle % 5:
                raise CheckError('replacement')
            counts[0] += 1
    for m in (1, 4, 5, 6, 10, 25):
        for k in (1, 2, 3):
            # f=x^2, g=x^3+k*y, C=g^2-f^3. Lower row X*C^m competes in virtual weight.
            cusp = {(3, 1): 2 * k, (0, 2): k * k}
            powc = {(0, 0): 1}
            for _ in range(m):
                powc = mul(powc, cusp)
            whole = mul(powc, {(3, 0): 1, (0, 1): k, (2, 0): 1})
            want = Counter()
            for j in range(m + 1):
                for i, h, c in ((3, 0, 1), (0, 1, k), (2, 0, 1)):
                    want[3 * (m - j) + i, m + j + h] += comb(m, j) * (2 * k) ** (m - j) * (k * k) ** j * c
            check = {e: v % 5 for e, v in want.items() if v % 5}
            if whole != check or max(sum(t) for t in whole) != 4 * m + 3:
                raise CheckError('mixed source degree')
            counts[1] += 1
    for m in (5, 6, 9, 10, 25):
        for q in (25, 125):
            n, r = divmod(q - 1, m)
            for unit in range(1, 5):
                # shift(r) times (x^m*(unit+x))^n.
                packet = {r + m * n + j: comb(n, j) * unit ** (n - j) for j in range(n + 1)}
                blocks = [(s, {0: s + 1, 1: 2, q - 1 - s: 1}) for s in range(q - 1)]
                if trace(q, packet, blocks) != pow(unit, n, 5):
                    raise CheckError('off-digit edge')
                if trace(q, packet, blocks + [(q - 1, {0: -pow(unit, n, 5)})]) != 0:
                    raise CheckError('colliding digit')
                counts[2] += 1
    for x, y, z, a, b in product(range(5), repeat=5):
        # Original order: x <- x+yz; y <- y+a*z^2; z <- z+x*y; x <- x+b*y^2.
        u, v = x + y * z, y + a * z ** 2
        want = (u + b * v ** 2) % 5, v % 5, (z + u * v) % 5
        if meet(x, y, z, a, b) != want:
            raise CheckError('opposed braids')
        counts[3] += 1
    recorded = 'xyxy yxyx zxyz zyxz'.split()
    actual = [''.join(s) for s in product('xyz', repeat=4) if allowed(s)]
    if actual != recorded:
        raise CheckError('schedule conditions')
    counts[4] = len(actual)
    for x, y, a, b, c in product(range(5), repeat=5):
        ux, uy = jets(x, y, a, b, c)
        if (ux, uy) != ((a - b * y * y - 2 * c * x * y) % 5, (b + c * y * y) % 5):
            raise CheckError('slice derivative')
        if jets(b, 0, a, b, c)[0] != jets(b, -2 * c, a, b, c)[0]:
            raise CheckError('equal passive jet')
        counts[5] += 1
    # Actual polynomial examples with distinct contact orders: (Y*C^m), X^h*C^j, C=g^2-f^3 and f=x^2, g=x^3+y.
    for m, j, h in product((5, 6, 10), (0, 2, 5), (1, 3, 8)):
        c = {(3, 1): 2, (0, 2): 1}
        powers = [{(0, 0): 1}]
        for n in range(max(m, j)):
            powers.append(mul(powers[-1], c))
        top = mul(powers[m], {(3, 0): 1, (0, 1): 1})
        tail = mul(powers[j], {(2 * h, 0): 1})
        grades = scores(1, 4, ((3 + 6 * m, m), (2 * h + 6 * j, j)))
        if grades != (max(map(sum, top)), max(map(sum, tail))):
            raise CheckError('contact scores')
        total = Counter(top)
        total.update(tail)
        if len(set(grades)) == 2 and max(sum(e) for e, v in total.items() if v % 5) != max(grades):
            raise CheckError('mixed rank')
        counts[6] += 1
    for b, salt, axis in product((2, 3), range(11), range(2)):
        cells = [(b, 0, 2), (0, 5, 3)]
        for i, j in product(range(4), range(8)):
            if 5 * i + b * j < 5 * b:
                cells.extend(((i, j, 2 * salt + i - j), (i, j, salt - i * j)))
        result = diff(cells, axis)
        # Coefficient of T in the translated source, retaining X and Y.
        want = Counter()
        for i, j, c in cells:
            for k in range((i, j)[axis] + 1):
                if k == 1:
                    want[i - k * (axis == 0), j - k * (axis == 1)] += c * comb((i, j)[axis], k)
        if result != {e: v % 5 for e, v in want.items() if v % 5}:
            raise CheckError('translated source')
        if axis == 0 and max(5 * i + b * j for i, j in result) != 5 * (b - 1):
            raise CheckError('horizontal boundary')
        if axis == 1 and (0, 4) in result:
            raise CheckError('inseparable boundary')
        counts[7] += 1
    return counts


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    source = Path(__file__).read_text(encoding='utf-8')
    nodes = {node.name: node for node in ast.parse(source).body if isinstance(node, ast.FunctionDef)}
    counts = checks(globals())
    killed = 0
    for name, pairs in MUTATE.items():
        body = ast.get_source_segment(source, nodes[name])
        for old, new in pairs:
            if body.count(old) != 1:
                raise CheckError('mutation anchor')
            env = dict(globals())
            exec(compile(body.replace(old, new), '<altered>', 'exec'), env)
            try:
                checks(env)
            except CheckError:
                killed += 1
            else:
                raise CheckError('mutation survived: ' + name)
    print(json.dumps(dict(zip(('determinants', 'mixed', 'edges', 'windows', 'schedules', 'jets', 'scores', 'gradients'), counts)),
                     sort_keys=True)[:-1] + ', "functions": ' + str(len(MUTATE)) + ', "mutants": ' + str(killed) + '}')


if __name__ == '__main__':
    main()
