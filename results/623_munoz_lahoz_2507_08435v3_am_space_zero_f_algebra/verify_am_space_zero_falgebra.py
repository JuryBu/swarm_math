"""Exact finite checks for the local ideal criterion; no third-party dependencies."""
import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from fractions import Fraction as Q


class Mismatch(Exception):
    pass


def need(condition, label):
    if not condition:
        raise Mismatch(label)


def div(a, b):
    return Q(a, b)


def dot(a, b):
    return sum((x * y for x, y in zip(a, b)), Q(0))


def had(a, b):
    return tuple(x * y for x, y in zip(a, b))


def neg(a):
    return tuple(-x for x in a)


def mod(a):
    return tuple(abs(x) for x in a)


def meet(a, b):
    return tuple(min(x, y) for x, y in zip(a, b))


def join(a, b):
    return tuple(max(x, y) for x, y in zip(a, b))


def plus(a):
    return tuple(max(x, Q(0)) for x in a)


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def norm(a):
    return max(map(abs, a), default=Q(0))


def scale(c, a):
    return tuple(c * x for x in a)


def ortho(a, b):
    return not any(meet(mod(a), mod(b)))


def canon(a):
    return scale(div(1, norm(a)), a)


def axis(n, k):
    return tuple(Q(i == k) for i in range(n))


def echelon(rows, n):
    mat = [list(map(Q, r)) for r in rows if any(r)]
    piv = []
    for j in range(n):
        i = len(piv)
        k = next((k for k in range(i, len(mat)) if mat[k][j]), None)
        if k is None:
            continue
        mat[i], mat[k] = mat[k], mat[i]
        row = scale(div(1, mat[i][j]), mat[i])
        mat[i] = list(row)
        for k in range(len(mat)):
            if k != i:
                mat[k] = list(sub(mat[k], scale(mat[k][j], row)))
        piv.append(j)
    return mat[:len(piv)], piv


def kernel(rows, n):
    matrix, pivots = echelon(rows, n)
    result = []
    for j in range(n):
        if j not in pivots:
            v = list(axis(n, j))
            for i, p in enumerate(pivots):
                v[p] = -matrix[i][j]
            result.append(tuple(v))
    return result


def rank(rows, n):
    return len(echelon(rows, n)[1])


def image(a, lab, size):
    return tuple(a[k] * t for k, t in zip(lab, size))


def relations(lab, size):
    n = len(lab)
    rows = []
    for i, k in enumerate(lab):
        j = lab.index(k)
        if i != j:
            r = list(scale(size[j], axis(n, i)))
            r[j] = -size[i]
            rows.append(tuple(r))
    return rows


def preserves(rows, v):
    return all(dot(r, v) == 0 for r in rows)


def center_rows(rel, basis):
    return [had(r, a) for r in rel for a in basis]


def weight_rows(rel, basis):
    return [had(r, had(a, b)) for r in rel for a in basis for b in basis]


def ext(z, radius):
    return div(z, radius)


def hat(a, ray):
    return dot(a, ray)


def cutoff(h, delta):
    return max(h - delta, Q(0))


def lift(v, u):
    return div(v, u * u) if u else Q(0)


def overflow(x, u):
    return plus(sub(mod(x), u))


def product(w, a, b):
    return had(w, had(a, b))


def local_bound(p, u):
    return dot(u, p) >= norm(p)


def bound_ideal(a, u):
    return all(x <= y for x, y in zip(mod(a), u))


def center_candidate(vals, lab):
    return tuple(vals[k] for k in lab)


def weight_candidate(vals, lab, size):
    return tuple(div(vals[k], t) for k, t in zip(lab, size))


def fracrows():
    a, b = (Q(-2), Q(3)), (Q(1), Q(-5))
    need(div(2, 3) == Q(2, 3), 'quotient')
    need(dot(a, b) == -17 and had(a, b) == (-2, -15), 'polarization')
    need(neg(a) == (2, -3) and mod(a) == (2, 3), 'modulus')
    need(meet(a, b) == (-2, -5) and join(a, b) == (1, 3), 'lattice')
    need(plus(a) == (0, 3) and sub(a, b) == (-3, 8), 'excess')
    need(norm(a) == 3 and norm((-7, 2)) == 7, 'absolute maximum')
    need(scale(2, a) == (-4, 6) and canon(a) == (Q(-2, 3), 1), 'normalization')
    need(ortho((0, 1), (1, 0)) and not ortho(a, b), 'disjointness')
    need(axis(3, 1) == (0, 1, 0), 'coordinate ray')
    rows = [(2, 1, 3), (0, 1, -1)]
    need(echelon(rows, 3) == ([[1, 0, 2], [0, 1, -1]], [0, 1]), 'pivot form')
    need(kernel(rows, 3) == [(-2, 1, 1)] and rank(rows, 3) == 2, 'nullspace')
    need(image((2, 3), (1, 0, 1), (3, 4, 5)) == (9, 8, 15), 'scaled ray samples')
    need(relations((0, 0), (2, 3)) == [(-3, 2)], 'gluing equation')
    need(preserves(rows, (-2, 1, 1)) and not preserves(rows, (0, 1, 1)), 'annihilator')
    need(center_rows([(1, -2)], [(2, 1)]) == [(2, -2)], 'centralizer')
    need(weight_rows([(1, -2)], [(2, 1)]) == [(4, -2)], 'products')
    need(center_candidate((2, 3), (1, 0)) == (3, 2), 'center values')
    need(weight_candidate((2, 3), (1, 0), (3, 4)) == (1, Q(1, 2)), 'weight values')
    need(ext(2, Q(1, 3)) == 6 and hat((3, 5), (1, 0)) == 3, 'ray extension')
    need(cutoff(3, 2) == 1 and cutoff(1, 2) == 0, 'localized support')
    need(lift(3, 2) == Q(3, 4) and lift(0, 0) == 0, 'reciprocal chart')
    need(overflow((-2, 4), (4, 1)) == (0, 3), 'overrun')
    need(product((2, 3), a, b) == (-4, -45), 'weighted multiplication')
    need(local_bound((Q(1, 3), 0), (1, 0)) and not local_bound((1, 0), (Q(1, 2), 0)), 'norm ratio')
    need(bound_ideal((-2, 3), (2, 3)) and not bound_ideal((-3, 2), (2, 3)), 'ambient interval')


def finite(lab, size):
    n, d = len(lab), len(set(lab))
    rel = relations(lab, size)
    basis = kernel(rel, n)
    atoms = [image(axis(d, j), lab, size) for j in range(d)]
    need(len(basis) == d and all(preserves(rel, v) for v in atoms), 'ray dimension')
    need(rank(atoms, n) == d, 'spanning family')
    rows_z, rows_w = center_rows(rel, basis), weight_rows(rel, basis)
    need(len(kernel(rows_z, n)) == len(kernel(rows_w, n)) == d, 'independent dimensions')
    for j in range(d):
        z = center_candidate(axis(d, j), lab)
        w = weight_candidate(axis(d, j), lab, size)
        need(preserves(rows_z, z) and preserves(rows_w, w), 'cones')
        u = canon(atoms[j])
        for b in atoms:
            for c in atoms:
                xy = product(w, b, c)
                need(xy == (atoms[j] if b == c == atoms[j] else (0,) * n), 'atomic multiplication')
            need(ortho(overflow(canon(b), u), u), 'bounded ideal component')
        for y in atoms:
            need(ortho(y, u) or bound_ideal(canon(y), u), 'ideal order test')


def split_obstruction(widths):
    # Each input acts as a scalar on each indicated abstract central block.
    # Symmetry on basis pairs is necessary; diagonal products attain the surviving dimension.
    n, m = sum(widths), len(widths)
    owner = tuple(j for j, width in enumerate(widths) for _ in range(width))
    rows = []
    for a, b, k in itertools.product(range(n), repeat=3):
        r = [Q(0)] * (m * n)
        if b == k:
            r[a * m + owner[k]] += 1
        if a == k:
            r[b * m + owner[k]] -= 1
        rows.append(r)
    dimension = len(kernel(rows, m * n))
    need(dimension == widths.count(1), 'scalar block obstruction')
    return dimension


def examples():
    # Mixed average is not a lattice relation. Positive proportional gluing is.
    a = (0, 1, -1)
    average = [(2, -1, -1)]
    need(preserves(average, a) and not preserves(average, mod(a)), 'not a lattice')
    need(not kernel([(1, -2), (-3, 1)], 2), 'incompatible ratio cycle is zero')
    need(kernel([(1, -2)], 2) == [(2, 1)], 'proportional endpoints')
    need(split_obstruction((3,)) == split_obstruction((2, 4)) == 0, 'two zero blocks')
    need(split_obstruction((2, 1, 3, 1)) == 2, 'mixed direct sum')
    count = 0
    for n in range(1, 5):
        for lab in itertools.product(range(n), repeat=n):
            if lab[0] or any(k > 1 + max(lab[:i], default=-1) for i, k in enumerate(lab)):
                continue
            for size in itertools.product((Q(1), Q(3, 2)), repeat=n):
                finite(lab, size)
                count += 1
    return count


def charts():
    # Coordinate charts on two independent atomic rays; also sample fresh-coordinate obstruction.
    count = 0
    u = (Q(2), Q(0))
    v = (Q(1), Q(0))
    for j in range(2):
        for t in (Q(1), Q(2, 3), Q(1, 7)):
            p = scale(t, axis(2, j))
            w = lift(hat(v, p), hat(u, p))
            need(w == ext(Q(1, 4) * (j == 0), t), 'homogeneous lift')
            if w:
                need(local_bound(p, u), 'bounded patch')
            for a, b in itertools.product(((2, -3), (-1, 4)), repeat=2):
                h = w * hat(u, p)
                need(h == Q(j == 0, 2), 'central homogeneity')
                c = cutoff(h, Q(1, 4)) * hat(u, p)
                need(c == (Q(1, 2) * t if j == 0 else 0), 'support cut')
                res = w * hat(a, p) * hat(b, p)
                need(res == hat(product((Q(1, 4), 0), a, b), p), 'induced product')
                count += 1
    for n in (1, 2, 3, 4):
        p = (Q(1, 8),) * n + (Q(1),)
        u = (Q(1),) + (Q(0),) * n
        v = (Q(2),) + (Q(0),) * n
        need(hat(v, p) > 0 and not local_bound(p, u), 'fresh coordinate')
    return count


def checks():
    fracrows()
    a = examples()
    b = charts()
    return 'PASS: %d finite gluing models; %d chart pairs; scalar-block and mixed-relation checks.' % (a, b)


# Each replacement is applied to exactly one distinct production line, not to an expected value.
MUTATIONS = [
    ('return Q(a, b)', 'return Q(a + b, b)'),
    ('x * y for x, y in zip(a, b)), Q(0)', 'x + y for x, y in zip(a, b)), Q(0)'),
    ('return tuple(x * y for', 'return tuple(x + y for'),
    ('tuple(-x for x in a)', 'tuple(x for x in a)'),
    ('tuple(abs(x) for x in a)', 'tuple(x for x in a)'),
    ('tuple(min(x, y) for', 'tuple(max(x, y) for'),
    ('tuple(max(x, y) for', 'tuple(min(x, y) for'),
    ('tuple(max(x, Q(0)) for', 'tuple(min(x, Q(0)) for'),
    ('tuple(x - y for', 'tuple(x + y for'),
    ('max(map(abs, a), default=Q(0))', 'max(a, default=Q(0))'),
    ('tuple(c * x for', 'tuple(c + x for'),
    ('return not any(meet', 'return any(meet'),
    ('return scale(div(1, norm(a)), a)', 'return scale(norm(a), a)'),
    ('Q(i == k) for', 'Q(i != k) for'),
    ('v[p] = -matrix[i][j]', 'v[p] = matrix[i][j]'),
    ('return len(echelon(rows, n)[1])', 'return n - len(echelon(rows, n)[1])'),
    ('a[k] * t for k, t', 'a[k] + t for k, t'),
    ('r[j] = -size[i]', 'r[j] = size[i]'),
    ('all(dot(r, v) == 0 for', 'all(dot(r, v) != 0 for'),
    ('[had(r, a) for r in rel', '[sub(r, a) for r in rel'),
    ('[had(r, had(a, b)) for', '[had(r, sub(a, b)) for'),
    ('return div(z, radius)', 'return z * radius'),
    ('return dot(a, ray)', 'return -dot(a, ray)'),
    ('return max(h - delta, Q(0))', 'return max(h + delta, Q(0))'),
    ('div(v, u * u) if', 'div(v, u) if'),
    ('return plus(sub(mod(x), u))', 'return plus(sub(u, mod(x)))'),
    ('return had(w, had(a, b))', 'return had(w, sub(a, b))'),
    ('dot(u, p) >= norm(p)', 'dot(u, p) > norm(p)'),
    ('all(x <= y for', 'all(x < y for'),
    ('tuple(vals[k] for k in lab)', 'tuple(-vals[k] for k in lab)'),
    ('div(vals[k], t) for k, t', 'vals[k] * t for k, t'),
    ('r[a * m + owner[k]] += 1', 'r[a * m + owner[k]] -= 1'),
]


def mutate():
    data = Path(__file__).read_bytes().decode('ascii')
    body, tail = data.split('\nMUTATIONS = [', 1)
    before = body.splitlines(True)
    used = set()
    flags = []
    if sys.flags.dont_write_bytecode:
        flags += ['-B']
    if sys.flags.no_site:
        flags += ['-S']
    if sys.flags.optimize:
        flags += ['-' + 'O' * sys.flags.optimize]
    mode = '%d,%d,%d' % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(MUTATIONS):
            hits = [j for j, s in enumerate(before) if old in s]
            if len(hits) != 1 or hits[0] in used:
                raise RuntimeError('ambiguous mutation: ' + old)
            j = hits[0]
            used.add(j)
            ls = before.copy()
            ls[j] = ls[j].replace(old, new)
            script = Path(tmp, 'case_%02d.py' % i)
            script.write_bytes((''.join(ls) + '\nMUTATIONS = [' + tail).encode('ascii'))
            env = dict(os.environ, CHILD_EXPECTED_MODE=mode)
            run = subprocess.run([sys.executable] + flags + [str(script), '--child'], env=env,
                                 stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=30)
            if not (run.returncode == 7 and run.stdout.startswith(b'MATH: ') and run.stderr == b''):
                raise RuntimeError('mutant not mathematically killed: %d %r %r' % (i, run.stdout, run.stderr))
    return 'PASS: %d/%d distinct one-line physical mathematical mutations rejected.' % (len(used), len(MUTATIONS))


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding='utf-8', newline='\n')
    if sys.argv[1:] == ['--child']:
        mode = '%d,%d,%d' % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if os.environ.get('CHILD_EXPECTED_MODE') != mode:
            raise RuntimeError('wrong child flags')
    if sys.argv[1:] not in ([], ['--child'], ['--mutate']):
        raise ValueError('usage: [--mutate]')
    try:
        print(checks())
    except Mismatch as exc:
        print('MATH: ' + str(exc))
        return 7
    if sys.argv[1:] == ['--mutate']:
        print(mutate())
    return 0


if __name__ == '__main__':
    sys.exit(main())
