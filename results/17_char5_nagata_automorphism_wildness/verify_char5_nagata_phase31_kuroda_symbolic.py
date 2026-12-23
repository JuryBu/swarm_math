import ast
import json
import sys
import tempfile
from itertools import product
from pathlib import Path


class CheckError(RuntimeError):
    pass


def scan(w):
    a, b, c, d, e = w
    mid = (b, c, d)
    return 2 not in mid or (a != 2 and a not in mid) or (e != 2 and e not in mid) or 0 not in w[:4] or 1 not in w[:4]


def triangle(r, p, z):
    u, v, terms, q = r
    x, y = p
    f = sum(c * y**i * z**j for i, j, c in terms)
    return (u*x + f) % 5, (v*y + q) % 5


def pivot(u, v, m, l, q):
    if not m:
        return [(v, u, [(0, 0, q)], l)]
    k = v * pow(m, 3, 5) % 5
    return [(m, 1, [(1, 0, u), (0, 0, l)], 0), (-k*u % 5, 1, [(1, 0, k), (0, 0, q-k*l)], 0)]


def moved(w, p, z, u, c):
    w0 = tuple((axis, k, j, coef, off) for axis, k, j, coef, off in w)
    zz = pow(u, 3, 5) * (z-c) % 5
    x, y = p
    for axis, k, j, coef, off in w0:
        if axis:
            y = (k*y + coef*x**2 * zz**j + off) % 5
        else:
            x = (k*x + coef*y**2 * zz**j + off) % 5
    return x, y


MUTATIONS = {
    'scan': [('2 not in mid', '2 in mid'), ('e not in mid', 'e in mid')],
    'triangle': [('u*x + f', 'u*y + f'), ('c * y**i', 'c * x**i')],
    'pivot': [('pow(m, 3, 5)', 'pow(m, 2, 5)'), ('q-k*l', 'q+k*l')],
    'moved': [('(z-c)', '(z+c)'), ('coef*x**2', 'coef*y**2')],
}


def checks(env):
    mark, tri, cut, move = [env[n] for n in MUTATIONS]
    accepted = []
    excluded = []
    for w in product(range(3), repeat=5):
        if any(i == j for i, j in zip(w, w[1:])):
            continue
        mid = set(w[1:-1])
        named = w[0] in {0, 1} - mid or w[-1] in {0, 1} - mid
        blocked = mid.issubset({0, 1}) or named or not {0, 1}.issubset(w[:4])
        if mark(w) != blocked:
            raise CheckError('shape classification')
        (excluded if blocked else accepted).append(w)
    count = 0
    for u, v, m, l, q in product(range(1, 5), range(1, 5), range(5), range(5), range(5)):
        shorter = cut(u, v, m, l, q)
        if len(shorter) != (2 if m else 1) or any(not (b[0] and b[1]) for b in shorter):
            raise CheckError('pivot units and length')
        for x, y in product(range(5), repeat=2):
            got = tri(shorter[0], (x, y), 0)
            if m:
                got = tri(shorter[1], got[::-1], 0)
            if got != ((v*x+q) % 5, (u*y+m*x+l) % 5):
                raise CheckError('two-swap contraction')
            count += 1
    sample = (2, 3, [(2, 1, 4), (1, 3, 2), (0, 2, 3)], 1)
    for x, y, z in product(range(5), repeat=3):
        if tri(sample, (x, y), z) != ((2*x+4*y*y*z+2*y*z*z*z+3*z*z) % 5, (3*y+1) % 5):
            raise CheckError('triangular polynomial')
    braid = 0
    for length in (0, 1, 2, 3, 5, 12, 31):
        word = tuple((i % 2, i % 4 + 1, (i+1) % 4, (2*i+1) % 5, i % 3) for i in range(length))
        for x, y, z, u, c in product(range(5), range(5), range(5), range(1, 5), range(5)):
            rows = [x, y]
            for axis, k, j, coef, off in word:
                rows[axis] = (k*rows[axis]+coef*rows[1-axis]**2*z**j+off) % 5
            if tuple(rows) != move(word, (x, y), (u*z+c) % 5, u, c):
                raise CheckError('transporting a constant correction')
            braid += 1
    return {'excluded': len(excluded), 'open': len(accepted), 'pivot_points': count, 'braid_points': braid}


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    source = Path(__file__).read_text(encoding='utf-8')
    nodes = {n.name: n for n in ast.parse(source).body if isinstance(n, ast.FunctionDef)}
    if set(nodes) != set(MUTATIONS) | {'checks', 'main'}:
        raise CheckError('inventory')
    rows = checks(globals())
    kills = 0
    with tempfile.TemporaryDirectory() as temp:
        probe = Path(temp, 'candidate.py')
        for key, anchors in MUTATIONS.items():
            body = ast.get_source_segment(source, nodes[key])
            for before, after in anchors:
                if body.count(before) != 1:
                    raise CheckError('ambiguous anchor')
                probe.write_bytes(body.replace(before, after).encode('ascii'))
                env = dict(globals())
                exec(compile(probe.read_bytes(), str(probe), 'exec'), env)
                try:
                    checks(env)
                except CheckError:
                    kills += 1
                else:
                    raise CheckError('surviving mutation in ' + key)
    rows.update(functions=len(MUTATIONS), mutations=kills)
    print(json.dumps(rows, sort_keys=True))


if __name__ == '__main__':
    main()
