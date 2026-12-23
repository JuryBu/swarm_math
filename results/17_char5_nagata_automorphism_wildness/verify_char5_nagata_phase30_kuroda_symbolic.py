import ast
import json
import sys
from itertools import product
from math import comb
from pathlib import Path


class CheckError(RuntimeError):
    pass


def blend(p, q, a=1, b=1):
    keys = p.keys() | q.keys()
    raw = {k: (a * p.get(k, 0) + b * q.get(k, 0)) % 5 for k in keys}
    return {k: v for k, v in raw.items() if v}


def multiply(p, q):
    acc = {}
    for (i, j), a in p.items():
        for (u, v), b in q.items():
            key = i + u, j + v
            acc[key] = (acc.get(key, 0) + a * b) % 5
    return {k: v for k, v in acc.items() if v}


def power(f, n):
    acc = {(0, 0): 1}
    for step in range(n):
        acc = multiply(acc, f)
    return acc


def packet(f, z, terms):
    p = {}
    for i, j, c in terms:
        m = multiply(power(f, i), power(z, j))
        p = blend(p, m, 1, c)
    return p


def nagata(x, y, z):
    h = blend(multiply(x, z), multiply(y, y))
    ny = blend(y, multiply(z, h))
    nx = blend(blend(x, multiply(y, h), 1, -2), multiply(z, power(h, 2)), 1, -1)
    return nx, ny


def bucket(q, blocks, cell):
    i, j = cell
    k, r = divmod(i, q)
    return sum(p.get((k, j), 0) for digit, p in blocks if digit == r) % 5


MUTATE = {
    'blend': [('a * p.get', 'b * p.get'), ('+ b * q.get', '- b * q.get')],
    'multiply': [('i + u, j + v', 'i + v, j + u'), ('+ a * b', '+ a + b')],
    'power': [('range(n)', 'range(n + 1)'), ('{(0, 0): 1}', '{(0, 0): 2}')],
    'packet': [('power(z, j)', 'power(z, i)'), ('blend(p, m, 1, c)', 'blend(p, m, c, 1)')],
    'nagata': [('multiply(y, y)', 'multiply(x, y)'), ('1, -2', '1, -1')],
    'bucket': [('divmod(i, q)', 'divmod(i + 1, q)'), ('if digit == r', 'if digit != r')],
}


def checks(env):
    add, mul, pw, pol, nag, group = [env[n] for n in MUTATE]
    X, Y = {(1, 0): 1}, {(0, 1): 1}
    if add(X, Y, 3, 2) != {(1, 0): 3, (0, 1): 2}:
        raise CheckError('sum')
    if mul({(1, 2): 3}, {(3, 4): 2}) != {(4, 6): 1}:
        raise CheckError('product')
    for n in range(12):
        if pw(add(X, Y), n) != {(i, n-i): comb(n, i) % 5 for i in range(n+1) if comb(n, i) % 5}:
            raise CheckError('power')
    terms = [(0, 1, 2), (1, 1, 3), (0, 1, 4), (3, 0, 1)]
    if pol(X, Y, terms) != {(0, 1): 1, (1, 1): 3, (3, 0): 1}:
        raise CheckError('source')
    slices = 0
    for a, b, c in product(range(5), repeat=3):
        if not (a or b or c):
            continue
        x = add({}, X, 1, a)
        y = add(Y if c else {}, X, 1, b)
        z = add({} if c else Y, X, 1, c)
        f, g = nag(x, y, z)
        for t, s in ((1, 2), (3, 1), (4, 4), (0, 1)):
            A, B, C = a*t, b*t+(s if c else 0), c*t+(0 if c else s)
            H = A*C+B*B
            got = [sum(v*t**i*s**j for (i, j), v in row.items()) % 5 for row in (f, g)]
            if got != [(A-2*B*H-C*H*H) % 5, (B+C*H) % 5]:
                raise CheckError('polynomial slice evaluation')
        if c:
            heads = [max(row, key=lambda e: (e[0]+3*e[1], e)) for row in (f, g)]
            want = [(1, 4), (1, 2)]
        else:
            heads = [max(row) for row in (f, g)]
            want = [(4, 1), (2, 1)] if b else [(2, 3), (1, 2)]
        if heads != want:
            raise CheckError('plane heads')
        slices += 1
    reverse = 0
    for a, b in ((1, 0), (0, 1), (2, 3)):
        pair = nag(add({}, X, 1, a), add({}, X, 1, b), Y)
        cases = [[], [(1, 0, 2)], [(1, 1, 4)], [(2, 0, 2), (1, 1, 3)], [(0, 4, 2), (1, 0, 4)]]
        for f, g in (pair, pair[::-1]):
            for first, second in product(cases, repeat=2):
                middle = add(g, pol(f, Y, first))
                before = add(f, pol(middle, Y, second))
                if not any(i and j for i, j in before):
                    raise CheckError('reverse mixed incidence')
                reverse += 1
    # Two different contacts (orders m and m+5) have equal score in f=x^2, g=x^3+y.
    cusp = {(3, 1): 2, (0, 2): 1}
    collisions = 0
    for m, q in product((1, 5, 6, 10), (5, 25)):
        rows = [mul({(20, 0): 1}, pw(cusp, m)), pw(cusp, m+5)]
        if [max(sum(k) for k in row) for row in rows] != [4*m+20]*2:
            raise CheckError('equal scores')
        for sign in (1, 4):
            # Coincident rows can cancel completely, not just a selected residue.
            rows3 = rows + [add({}, rows[0], 1, sign)]
            blocks = []
            for p in rows3:
                for digit in range(q):
                    blocks.append((digit, {(i//q, j): v for (i,j),v in p.items() if i%q == digit}))
            merged = add(add(rows3[0], rows3[1]), rows3[2])
            cells = set().union(*(r.keys() for r in rows3))
            for cell in cells:
                if group(q, blocks, cell) != merged.get(cell, 0):
                    raise CheckError('collision coefficient')
            first, second = (3*m+20, m), (3*m+15, m+5)
            if sign == 4 and (group(q, blocks, first) or not group(q, blocks, second)):
                raise CheckError('shift after cancellation')
            collisions += len(cells)
    return dict(slices=slices, reverse=reverse, collision_columns=collisions)


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    source = Path(__file__).read_text(encoding='utf-8')
    nodes = {n.name: n for n in ast.parse(source).body if isinstance(n, ast.FunctionDef)}
    if set(nodes) != set(MUTATE) | {'checks', 'main'}:
        raise CheckError('production inventory')
    counts = checks(globals())
    kills = 0
    for name, pairs in MUTATE.items():
        body = ast.get_source_segment(source, nodes[name])
        for old, new in pairs:
            if body.count(old) != 1:
                raise CheckError('source anchor')
            env = dict(globals())
            exec(compile(body.replace(old, new), '<source-control>', 'exec'), env)
            try:
                checks(env)
            except CheckError:
                kills += 1
            else:
                raise CheckError('surviving edit ' + name)
    print(json.dumps(dict(counts, functions=len(MUTATE), mutations=kills), sort_keys=True))


if __name__ == '__main__':
    main()
