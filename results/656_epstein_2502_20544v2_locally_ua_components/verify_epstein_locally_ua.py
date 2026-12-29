"""Offline finite witnesses. No finite calculation establishes the universal open-neighborhood claims."""
import ast
import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def need(ok, tag):
    if not ok:
        raise ValueError(tag)


def outer(s, z, p):
    return tuple(a * b % p for a in s for b in z)


def det(m, p):
    return (m[0] * m[3] - m[1] * m[2]) % p


def scale(s, z, h, p):
    return tuple(a * h % p for a in s), tuple(b * pow(h, -1, p) % p for b in z)


def form(s, z, p):
    return (s[0] * z[1] ** 2 - s[1] * z[0] ** 2) % p


def rank_chart(p):
    vec = list(itertools.product(range(p), repeat=2))
    fibers = {}
    slices = {}
    count = 0
    for s, z in itertools.product(vec, repeat=2):
        m = outer(s, z, p)
        need(det(m, p) == 0, 'cone determinant')
        fibers[m] = fibers.get(m, 0) + 1
        f = form(s, z, p)
        if f:
            count += 1
            u, w = scale(s, z, f, p)
            need(form(u, w, p) == 1 and outer(u, w, p) == m, 'slice normalization')
            need(slices.setdefault(m, (u, w)) == (u, w), 'unique representative')
        for h in range(1, p):
            u, w = scale(s, z, h, p)
            need(outer(u, w, p) == m and (h * form(u, w, p) - f) % p == 0, 'weight')
    all_m = {m for m in itertools.product(range(p), repeat=4) if det(m, p) == 0}
    need(set(fibers) == all_m, 'all rank one or zero')
    zero = (0,) * 4
    need(fibers.pop(zero) == 2 * p ** 2 - 1, 'vertex fiber')
    need(set(fibers.values()) == {p - 1}, 'torsor fiber')
    need(len(slices) == (p + 1) * p * (p - 1), 'graph complement')
    need(count == len(slices) * (p - 1), 'chart orbit count')
    return len(all_m), len(slices)


def weight(m):
    return m[0] + m[1] - m[2] - m[3]


def pair_counts(m):
    rows = [0] * m[0] + [1] * m[1]
    cols = [0] * m[2] + [1] * m[3]
    return tuple(list(zip(rows, cols)).count((i, j)) for i in range(2) for j in range(2))


def invert_counts(c):
    return c[0] + c[1], c[2] + c[3], c[0] + c[2], c[1] + c[3]


def invariants():
    mons = list(itertools.product(range(4), repeat=4))
    zeros = [m for m in mons if weight(m) == 0]
    need(len(zeros) == 44, 'weight multiplicity')
    for m in mons:
        c = pair_counts(m)
        need((invert_counts(c) == m) == (m in zeros), 'monomial descent')
    pairs = [(m, n) for m in zeros for n in zeros]
    need(len(pairs) == 1936 and all((weight(m), weight(n)) == (0, 0) for m, n in pairs), 'two blocks')
    for i in range(-6, 7):
        group = [m for m in mons if weight(m) == i]
        need(bool(group) and (all(any(m) for m in group) == (i != 0)), 'vertex strata')
    return len(pairs)


def line_value(t, missing, kept, p):
    return ((t - missing) * pow(kept - missing, -1, p)) % p


def graph_checks(p):
    for missing, kept in ((0, 1), (1, 0)):
        vals = [line_value(t, missing, kept, p) for t in range(p)]
        need(vals[missing] == 0 and vals[kept] == 1 and set(vals) == set(range(p)), 'line normalization')
    for a, b in itertools.product(range(1, p), repeat=2):
        order = p - 1
        need(pow(a, order, p) == pow(b, order, p) == 1, 'finite node matching')
    for n in range(2, 11):
        for excluded in itertools.product((0, 1), repeat=n):
            if not any(excluded):
                continue
            i = excluded.index(1)
            for t in range(p):
                vals = [(1 - t) % p if i == j else 1 for j in range(n)]
                if t == 0:
                    need(set(vals) == {1}, 'glue at the star')
                if t == 1:
                    need(all(vals[j] == 1 for j in range(n) if not excluded[j]), 'glue at the end')
                need(vals.count(0) == int(t == 1), 'unit away from omitted end')
                need((vals[i] - 1) % p == -t % p, 'nonnilpotent difference')


RAYS = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1), (-1, -1, 0), (0, -1, -1), (-1, 0, -1))
CONES = ('123', '127', '136', '167', '235', '257', '356', '456', '457', '467')
WALLS = (((2, 6), (1, 7)), ((3, 7), (2, 5)), ((1, 5), (3, 6)))


def determinant(u, v, w):
    return sum(u[i] * (v[(i + 1) % 3] * w[(i + 2) % 3] - v[(i + 2) % 3] * w[(i + 1) % 3]) for i in range(3))


def fan():
    cs = [tuple(map(int, c)) for c in CONES]
    need(len(set(cs)) == 10, 'maximal cones')
    faces = {}
    for c in cs:
        need(abs(determinant(*(RAYS[i - 1] for i in c))) == 1, 'smooth cone')
        for a, b in itertools.combinations(c, 2):
            faces.setdefault((a, b), []).append(next(i for i in c if i not in (a, b)))
    need(len(faces) == 15 and all(len(x) == 2 for x in faces.values()), 'closed triangulation')
    for (a, b), (i, j) in faces.items():
        dets = [determinant(RAYS[a - 1], RAYS[b - 1], RAYS[k - 1]) for k in (i, j)]
        need(dets[0] * dets[1] == -1, 'opposite sides')
    total = [0] * 7
    for plus, minus in WALLS:
        need(set(plus) == set(faces[minus]), 'wall neighbors')
        row = [int(i in plus) - int(i in minus) for i in range(1, 8)]
        for j in range(3):
            need(sum(r[j] * n for r, n in zip(RAYS, row)) == 0, 'primitive wall dependence')
        total = [x + y for x, y in zip(total, row)]
    need(total == [0] * 7, 'strict inequalities cancel')
    return len(faces)


def poly_mul(a, b, p):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] = (out[i + j] + x * y) % p
    while len(out) > 1 and not out[-1]:
        out.pop()
    return tuple(out)


def ring_checks(p):
    polys = [(a, b) if b else (a,) for a, b in itertools.product(range(p), repeat=2)]
    invert = {a for a in polys if any(poly_mul(a, b, p) == (1,) for b in polys)}
    need(invert == {(i,) for i in range(1, p)}, 'polynomial units degree one')
    for a, b in itertools.product(polys, repeat=2):
        if a != (0,) and b != (0,):
            need(len(poly_mul(a, b, p)) == len(a) + len(b) - 1, 'degree of product')
    # Equal constants are forced on a pair of lines attached at 0 and 1.
    match = [(a, b) for a in invert for b in invert if a[0] == b[0]]
    need(len(match) == p - 1, 'two-node affine control')


def checks():
    counts = [rank_chart(p) for p in (2, 3, 5, 7)]
    need(counts == [(10, 6), (33, 24), (145, 120), (385, 336)], 'finite cardinalities')
    for p in (2, 3, 5, 7):
        ring_checks(p)
        graph_checks(p)
    need(invariants() == 1936 and fan() == 15, 'combined tests')


def mutations():
    # Each change targets exactly one physical line in this very file.
    return (
        ('a * b % p for a in s for b in z', 'a + b % p for a in s for b in z'),
        ('m[0] * m[3] - m[1] * m[2]', 'm[0] * m[3] + m[1] * m[2]'),
        ('b * pow(h, -1, p) % p', 'b * h % p'),
        ('s[0] * z[1] ** 2 - s[1] * z[0] ** 2', 's[0] * z[1] ** 3 - s[1] * z[0] ** 2'),
        ('2 * p ** 2 - 1', '2 * p ** 2 + 1'),
        ('(p + 1) * p * (p - 1)', 'p * p * (p - 1)'),
        ('m[0] + m[1] - m[2] - m[3]', 'm[0] - m[1] - m[2] - m[3]'),
        ('c[0] + c[1], c[2] + c[3]', 'c[0] + c[2], c[2] + c[3]'),
        ('len(zeros) == 44', 'len(zeros) == 43'),
        ('pow(kept - missing, -1, p)', 'pow(missing - kept, -1, p)'),
        ('order = p - 1', 'order = p'),
        ('(1 - t) % p if i == j', '(1 + t) % p if i == j'),
        ("'127', '136', '167'", "'126', '136', '167'"),
        ('(-1, -1, 0), (0, -1, -1)', '(-1, 1, 0), (0, -1, -1)'),
        ('((2, 6), (1, 7))', '((3, 6), (1, 7))'),
        ('int(i in plus) - int(i in minus)', 'int(i in plus) + int(i in minus)'),
        ('r[j] * n for r, n in zip(RAYS, row)', 'r[j] + n for r, n in zip(RAYS, row)'),
        ('out[i + j] + x * y', 'out[i + j] + x + y'),
        ('if a[0] == b[0]', 'if a[0] != b[0]'),
        ('len(a) + len(b) - 1,', 'len(a) + len(b),'),
    )


def mode():
    return str((sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize))


def mutate():
    source = Path(__file__).read_bytes().decode('ascii')
    start, end = source.split('def mutations():', 1)
    flags = ['-B'] * sys.flags.dont_write_bytecode + ['-S'] * sys.flags.no_site + ['-O'] * sys.flags.optimize
    env = dict(os.environ, WITNESS_FLAGS=mode())
    with tempfile.TemporaryDirectory() as td:
        for i, (before, after) in enumerate(mutations()):
            need(start.count(before) == 1, 'source occurrence ' + str(i))
            changed = start.replace(before, after) + 'def mutations():' + end
            need(sum(x != y for x, y in zip(changed.splitlines(), source.splitlines())) == 1, 'one line')
            compile(changed, '<mutant>', 'exec')
            path = Path(td).joinpath('mutant_%02d.py' % i)
            path.write_bytes(changed.encode('ascii'))
            r = subprocess.run([sys.executable] + flags + [str(path), '--child'], capture_output=True, env=env)
            need(r.returncode == 41 and r.stdout == b'MATH-REJECT\n' and not r.stderr, 'survivor ' + str(i))
    return len(mutations())


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding='utf-8', newline='\n')
    if sys.argv[1:] == ['--child']:
        need(os.environ['WITNESS_FLAGS'] == mode(), 'child flags')
        try:
            checks()
        except ValueError:
            print('MATH-REJECT')
            return 41
        return 0
    need(sys.argv[1:] in ([], ['--mutate']), 'arguments')
    raw = Path(__file__).read_bytes()
    need(raw.isascii() and b'\r' not in raw and raw.endswith(b'\n'), 'ascii LF')
    need(not raw.startswith(b'#!') and max(map(len, raw.splitlines())) <= 115, 'source layout')
    tree = ast.parse(raw)
    need(not any(isinstance(n, (ast.Assert, ast.Div)) for n in ast.walk(tree)), 'forbidden syntax')
    need(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree)), 'float')
    checks()
    print('PASS ranks/slices F2:10/6 F3:33/24 F5:145/120 F7:385/336')
    print('PASS two-block invariant monomials 1936; ten smooth cones; fifteen walls; star and line gluing')
    if sys.argv[1:]:
        print('PASS physical single-line mathematical mutants: %d/%d' % (mutate(), len(mutations())))
    return 0


if __name__ == '__main__':
    sys.exit(main())
