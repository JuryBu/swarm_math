"""Exact certificates for two cyclic Nakayama counterexamples. Python 3.9+, standard library."""
import ast
import itertools
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def check(value, label):
    if not value:
        raise ValueError(label)


def shifts(n, x, y):
    a, r = x
    b, s = y
    return tuple(j for j in range(max(0, s - r), s) if (b + j) % n == a)


def equations(n, x, y):
    """All vertexwise intertwiner entries, and all arrow equations, via equality classes."""
    a, r = x
    b, s = y
    vs = {(i, j) for i in range(r) for j in range(s) if (a + i - b - j) % n == 0}
    zero = (-1, -1)
    parent = {v: v for v in vs | {zero}}

    def root(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v

    for i in range(r):
        for j in range(s):
            if (b + j - a - i - 1) % n == 0:
                u = (i + 1, j) if i + 1 < r else zero
                v = (i, j - 1) if j > 0 else zero
                parent[root(u)] = root(v)
    return len({root(v) for v in vs} - {root(zero)})


def pair(n, cap, x, y):
    if y[1] == cap:
        return True
    translated = ((y[0] + 1) % n, y[1])
    return not shifts(n, x, translated)


def onto(n, cap, x, y):
    """AIR test for source y and test object x: multiplication by the length-l relation path."""
    if y[1] == cap:
        return True
    a, r = x
    b, s = y
    target = {i for i in range(r) if (a + i - b - s) % n == 0}
    image = {i + s for i in range(r) if (a + i - b) % n == 0 and i + s < r}
    return target == image


def six(q):
    return [(4, 6 * q + 3), (0, 1), (5, 2), (5, 3), (4, 4), (4, 5)]


def ten(n):
    proj = [(i, 7) for i in list(range(4)) + list(range(10, n))]
    short = [(6, 1), (5, 2), (5, 3), (4, 4), (4, 5), (3, 6)]
    return proj + short


def inspect(n, cap, seq, cold):
    check(len(set(seq)) == len(seq) == n, 'size')
    for x, y in itertools.product(seq, repeat=2):
        check(pair(n, cap, x, y) and onto(n, cap, x, y), 'rigidity')
        if cold:
            check(equations(n, x, y) == len(shifts(n, x, y)), 'ordinary Hom')
            if y[1] < cap:
                check(not equations(n, x, ((y[0] + 1) % n, y[1])), 'cold rigidity')
    return sum(len(shifts(n, x, y)) for x, y in itertools.product(seq, repeat=2))


def basis(n, seq):
    return {(i, j, d) for i, x in enumerate(seq) for j, y in enumerate(seq) for d in shifts(n, x, y)}


def product(seq, f, g):
    i, j, d = f
    k, t, h = g
    if j != k or d + h >= seq[t][1]:
        return None
    return i, t, d + h


def irreducibles(seq, bs):
    rad = {f for f in bs if f[0] != f[1] or f[2] != 0}
    square = {product(seq, f, g) for f, g in itertools.product(rad, repeat=2)} - {None}
    check(square <= rad, 'radical square closed')
    return rad - square


def six_paths(seq, bs):
    labels = dict(x=(0, 0, 6), a=(0, 5, 0), b=(1, 2, 1), c=(2, 0, 13),
                  d=(3, 2, 0), f=(3, 4, 1), g=(4, 0, 12), h=(5, 4, 0))
    check(set(labels.values()) == irreducibles(seq, bs), 'Gabriel arrows')
    seen = {(i, i, 0): [''] for i in range(len(seq))}
    todo = [(k, '') for k in seen]
    dead = set()
    while todo:
        u, word = todo.pop()
        check(len(word) < 20, 'nilpotency')
        for label, v in labels.items():
            if u[1] != v[0]:
                continue
            w = product(seq, u, v)
            p = word + label
            if w is None:
                dead.add(p)
            else:
                seen.setdefault(w, []).append(p)
                todo.append((w, p))
    alive = {p for lst in seen.values() for p in lst}
    minimal = {p for p in dead if p[1:] in alive}
    bins = {tuple(sorted(row)) for row in seen.values() if len(row) > 1}
    check(minimal == {'xa', 'cx', 'ca', 'gx', 'ga', 'xxx'}, 'zero antichain')
    check(bins == {('ahg', 'xx'), ('dc', 'fg')}, 'parallel paths')
    check(set(seen) == bs, 'path basis')


def rank(rows):
    a = [row[:] for row in rows]
    pivot = 0
    for col in range(len(a[0])):
        k = next((i for i in range(pivot, len(a)) if a[i][col]), None)
        if k is None:
            continue
        a[pivot], a[k] = a[k], a[pivot]
        z = a[pivot][col]
        for i in range(pivot + 1, len(a)):
            w = a[i][col]
            if w:
                div = math.gcd(z, w)
                a[i] = [(z // div) * u - (w // div) * v for u, v in zip(a[i], a[pivot])]
        pivot += 1
    return pivot


def family_hom(loop, lam, mu):
    size = 3 if loop else 2
    src = [(1, 0), (0, 1), (1, 1), (1, lam)]
    dst = [(1, 0), (0, 1), (1, 1), (1, mu)]
    if loop:
        src, dst = src[1:], dst[1:]
    total = size * size + len(src)
    eq = []
    for j, (v, w) in enumerate(zip(src, dst)):
        for i in range(size):
            row = [0] * total
            for k in range(2):
                row[i * size + k] = v[k]
            row[size * size + j] = -(w[i] if i < 2 else 0)
            eq.append(row)
    if loop:
        for i, j in itertools.product(range(3), repeat=2):
            row = [0] * total
            if j == 2:
                row[i * size] += 1
            if i == 0:
                row[2 * size + j] -= 1
            eq.append(row)
    return total - rank(eq)


def exact_stars(n, cap):
    """Normalise the sink-projective top to 0. All distinct 4-leaf sets, no graph shortcuts."""
    p = (0, cap)
    candidates = [(b, s) for b in range(n) for s in range(1, cap + 1)]
    leaves = [x for x in candidates if len(shifts(n, x, p)) == 1 and not shifts(n, p, x)
              and pair(n, cap, p, x) and pair(n, cap, x, x)]
    ok = {(x, y) for x in leaves for y in leaves if x != y and not shifts(n, x, y) and pair(n, cap, x, y)}
    return sum(all((x, y) in ok for x, y in itertools.permutations(w, 2))
               for w in itertools.combinations(leaves, 4))


def run():
    ntest = 0
    for q in (2, 3, 4, 5):
        t = six(q)
        length = 6 * q + 3
        check(inspect(6, length, t, True) == q + 17, 'six dimension')
        u = [t[i] for i in (0, 1, 3, 5)]
        bs = basis(6, u)
        check(len(bs) == q + 8, 'six corner size')
        ar = irreducibles(u, bs)
        want = {(0, 0, 6), (0, 3, 0)} | {(i, 0, length - i) for i in (1, 2, 3)}
        check(ar == want, 'six corner cotangent space')
        if q == 2:
            six_paths(t, basis(6, t))
        ntest += 1
    for n in (10, 11, 12, 15):
        t = ten(n)
        dim = inspect(n, 7, t, True)
        if n == 10:
            check(dim == 34, 'ten dimension')
        u = [(0, 7), (3, 7), (4, 5), (5, 3), (6, 1)]
        bs = basis(n, u)
        edges = {(i, 0, 2 + i) for i in range(1, 5)}
        check(bs == edges | {(i, i, 0) for i in range(5)}, 'entire star basis')
        check(all(product(u, f, g) is None for f in edges for g in edges), 'no arm products')
        ntest += 1
    count = 0
    for a, b in itertools.product((-3, -1, 2, 3, 7), repeat=2):
        check(family_hom(False, a, b) == int(a == b), 'star parameters')
        check(family_hom(True, a, b) == 2 + int(a == b), 'loop parameters')
        count += 2
    window = [(n, l, exact_stars(n, l)) for n in range(2, 11) for l in range(2, n + 1)]
    hits = [(n, l, k) for n, l, k in window if k]
    check(hits == [(10, 7, 1)], 'exhaustive star window: ' + repr(hits))
    print('six: dim A=90, dim End=19, dim corner=10, dim loop quotient=8')
    print('ten: dim A=70, dim End=34, dim four-arm hereditary corner=9')
    print('parameter pairs/modes=%d; explicit instances=%d; star window=%d; hits=%s' %
          (count, ntest, len(window), hits))


# Mutation catalogue: targets executable prefix only, never expected output constants.
MUTANTS = [
    ('max(0, s - r)', 'max(0, s - r + 1)'),
    ('(b + j) % n == a', '(b - j) % n == a'),
    ('range(max(0, s - r), s)', 'range(max(0, s - r), s - 1)'),
    ('if (b + j - a - i - 1)', 'if i > 0 and (b + j - a - i - 1)'),
    ('parent[root(u)] = root(v)', 'parent[root(u)] = root(u)'),
    ('- {root(zero)}', '| {root(zero)}'),
    ('((y[0] + 1) % n, y[1])', '((y[0] - 1) % n, y[1])'),
    ('return not shifts(n, x, translated)', 'return not shifts(n, translated, x)'),
    ('if (a + i - b - s) % n', 'if (a + i - b + s) % n'),
    ('and i + s < r}', 'and i + s < r - 1}'),
    ('image = {i + s', 'image = {i - s'),
    ('(4, 6 * q + 3)', '(3, 6 * q + 3)'),
    ('(0, 1), (5, 2)', '(1, 1), (5, 2)'),
    ('(5, 3), (4, 4), (4, 5)]', '(5, 3), (4, 3), (4, 5)]'),
    ('list(range(4))', 'list(range(3))'),
    ('(6, 1), (5, 2)', '(6, 2), (5, 2)'),
    ('list(range(10, n))', 'list(range(11, n))'),
    ('j != k or d + h >= seq[t][1]', 'j != k or d + h + 1 >= seq[t][1]'),
    ('return i, t, d + h', 'return i, t, d - h'),
    ('f[0] != f[1] or f[2] != 0', 'f[0] != f[1] and f[2] != 0'),
    ('return rad - square', 'return square'),
    ('x=(0, 0, 6)', 'x=(0, 0, 12)'),
    ('c=(2, 0, 13)', 'c=(2, 0, 12)'),
    ('h=(5, 4, 0)', 'h=(5, 4, 1)'),
    ('if u[1] != v[0]:', 'if u[0] != v[0]:'),
    ('if p[1:] in alive', 'if p[:-1] not in alive'),
    ('len(row) > 1}', 'len(row) > 2}'),
    ('(1, lam)]', '(lam, 1)]'),
    ('(1, mu)]', '(1, 1)]'),
    ('if j == 2:', 'if j == 1:'),
    ('row[2 * size + j] -= 1', 'row[2 * size + j] -= 0'),
    ('return total - rank(eq)', 'return rank(eq)'),
    ('(w // div) * v', '(-w // div) * v'),
    ('if a[i][col]), None)', 'if not a[i][col]), None)'),
    ('range(1, cap + 1)', 'range(1, cap)'),
    ('(x, y) in ok for x, y', '(x, y) not in ok for x, y'),
    ('itertools.combinations(leaves, 4)', 'itertools.combinations(leaves, 3)'),
    ('t[i] for i in (0, 1, 3, 5)', 't[i] for i in (0, 1, 2, 5)'),
]


def lint(src):
    raw = src.encode('ascii')
    check(not raw.startswith(b'#!') and b'\r' not in raw and raw.endswith(b'\n'), 'file encoding')
    check(max(map(len, raw.splitlines())) <= 115, 'line width')
    tree = ast.parse(src)
    check(not any(isinstance(v, (ast.Assert, ast.Div)) for v in ast.walk(tree)), 'prohibited syntax')
    check(not any(isinstance(v, ast.Constant) and isinstance(v.value, float) for v in ast.walk(tree)), 'float')


def mutate():
    src = Path(__file__).read_bytes().decode('ascii')
    pre, sep, tail = src.partition('# Mutation catalogue:')
    check(bool(sep), 'catalogue delimiter')
    survivors = []
    with tempfile.TemporaryDirectory() as d:
        for num, (old, new) in enumerate(MUTANTS, 1):
            check(old in pre, 'target absent: ' + old)
            test = pre.replace(old, new, 1) + sep + tail
            p = Path(d, 'mutant_%02d.py' % num)
            p.write_bytes(test.encode('ascii'))
            cmd = [sys.executable, '-B', '-S']
            if sys.flags.optimize:
                cmd.append('-O')
            proc = subprocess.run(cmd + [str(p), '--child'], capture_output=True, timeout=15,
                                  env=dict(os.environ, PYTHONIOENCODING='utf-8'))
            if proc.returncode != 21 or not proc.stderr.startswith(b'CHECK_FAIL:'):
                survivors.append(num)
    check(not survivors, 'mutants survived or abnormal: ' + repr(survivors))
    print('physical_mutants=%d survivors=0' % len(MUTANTS))


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding='utf-8', errors='strict', newline='\n')
    flags = sys.argv[1:]
    check(flags in ([], ['--mutate'], ['--child']), 'usage: [--mutate]')
    if flags != ['--child']:
        lint(Path(__file__).read_bytes().decode('ascii'))
    run()
    if flags == ['--mutate']:
        mutate()


if __name__ == '__main__':
    try:
        main()
    except ValueError as exc:
        sys.stderr.write('CHECK_FAIL: %s\n' % exc)
        sys.exit(21)
