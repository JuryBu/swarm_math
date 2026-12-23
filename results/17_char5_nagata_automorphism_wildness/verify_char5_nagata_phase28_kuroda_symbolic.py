import ast
import json
import sys
from itertools import permutations, product
from math import comb
from pathlib import Path


class CheckError(RuntimeError):
    pass


def exit_at(values):
    best = len(values) - 1
    for i in reversed(range(best)):
        if values[i] > values[best]:
            best = i
    return best, values[best]


def contact(row, lam):
    data = list(row)
    for order in range(len(row)):
        value = 0
        carry = []
        for c in reversed(data):
            value = (c + lam * value) % 5
            carry.append(value)
        if value:
            return order, value
        data = list(reversed(carry[:-1]))
    return None


def triangular_word(x, y, z, scale, c, d):
    # x <- x+y^2+z; y <- scale*y+c*z^2; x <- d*x+y*z.
    yy = (scale * y + c * z * z) % 5
    before_y = (yy - c * z * z) * pow(scale, 3, 5) % 5
    xx = (d * x + d * (before_y * before_y + z) + yy * z) % 5
    return xx, yy, z


def typed_word(frame, order, a, b, q, c):
    i, j, k = order
    p = list(frame)
    p[i] = (p[i] + a * p[k]) % 5
    p[j] = (p[j] + q * p[k] ** 2 + b * p[k]) % 5
    p[k] = (c * p[k] + p[i] * p[j] ** 2) % 5
    return tuple(p)


MUTATE = {
    'exit_at': [('values[i] > values[best]', 'values[i] >= values[best]'),
                ('reversed(range(best))', 'reversed(range(1, best))')],
    'contact': [('c + lam * value', 'c - lam * value'), ('carry[:-1]', 'carry[1:]')],
    'triangular_word': [('yy - c * z * z', 'yy + c * z * z'), ('pow(scale, 3, 5)', 'pow(scale, 2, 5)')],
    'typed_word': [('q * p[k] ** 2', 'q * p[k]'), ('p[i] * p[j] ** 2', 'p[i] ** 2 * p[j]')],
}


def checks(env):
    peak, contact_order, triangle, typed = [env[n] for n in MUTATE]
    counts = [0, 0, 0, 0]
    for n in range(1, 8):
        for values in product((3, 9, 10, 11), repeat=n):
            p, m = peak(values)
            top = max(values)
            if m != top or p != max(i for i, h in enumerate(values) if h == top):
                raise CheckError('last maximum')
            counts[0] += 1
    samples = list(product(range(5), repeat=4))
    for m in (5, 6, 10):
        samples.extend(tuple(comb(m, k) * ((-a) ** (m - k)) % 5 for k in range(m + 1)) for a in range(1, 5))
    for row in samples:
        for lam in range(1, 5):
            expanded = [sum(comb(k, j) * row[k] * pow(lam, k - j, 5) for k in range(j, len(row))) % 5
                        for j in range(len(row))]
            expected = next(((j, c) for j, c in enumerate(expanded) if c), None)
            if contact_order(row, lam) != expected:
                raise CheckError('exact order')
            counts[1] += 1
    for x, y, z in product(range(5), repeat=3):
        for scale, c, d in product(range(1, 5), range(5), range(1, 5)):
            old = x + y * y + z
            mid = scale * y + c * z * z
            if triangle(x, y, z, scale, c, d) != ((d * old + mid * z) % 5, mid % 5, z):
                raise CheckError('conjugate')
            counts[2] += 1
        frame = (x, y, z)
        for axes in permutations(range(3)):
            i, j, k = axes
            u, v, w = (frame[h] for h in axes)
            for a, b, q, c in ((0, 2, 0, 1), (1, 0, 0, 1), (3, 4, 2, 2)):
                aa, bb = (u + a * w) % 5, (v + q * w * w + b * w) % 5
                out = dict(zip(axes, (aa, bb, (c * w + aa * bb * bb) % 5)))
                if typed(frame, axes, a, b, q, c) != tuple(out[h] for h in range(3)):
                    raise CheckError('typed preparation')
                counts[3] += 1
    return counts


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    source = Path(__file__).read_text(encoding='utf-8')
    nodes = {n.name: n for n in ast.parse(source).body if isinstance(n, ast.FunctionDef)}
    counts = checks(globals())
    killed = 0
    for name, changes in MUTATE.items():
        body = ast.get_source_segment(source, nodes[name])
        for before, after in changes:
            if body.count(before) != 1:
                raise CheckError('source anchor')
            env = dict(globals())
            exec(compile(body.replace(before, after), '<mutant>', 'exec'), env)
            try:
                checks(env)
            except CheckError:
                killed += 1
            else:
                raise CheckError('survivor')
    print(json.dumps(dict(functions=len(MUTATE), mutants=killed, paths=counts[0], rows=counts[1],
                          conjugations=counts[2], typed=counts[3]), sort_keys=True))


if __name__ == '__main__':
    main()
