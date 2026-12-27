"""Exact finite checks, not a proof for arbitrary vector lattices. Python 3.9+, standard library."""
import ast
import itertools
import os
from fractions import Fraction as Q
from pathlib import Path
import subprocess
import sys
import tempfile


class Mismatch(Exception):
    pass


def eq(a, b, label):
    if a != b:
        raise Mismatch(label)


# The calculation kernel is deliberately separate from the independent specifications.
def lexcap(x, u):
    return x if u is None else min(x, u)


def plus(x, y):
    return tuple(a + b for a, b in zip(x, y))


def minus(x, y):
    return tuple(a - b for a, b in zip(x, y))


def scale(k, x):
    return tuple(k * a for a in x)


def lead(x):
    return next((i for i, a in enumerate(x) if a), len(x))


def rank(u, dim):
    return 0 if u is None else min(lead(u) + 1, dim)


def proj(x, u):
    return x[:rank(u, len(x))]


def inf(x, u):
    return not any(proj(x, u))


def defect(x, u, n):
    nx = scale(n, x)
    return minus(nx, lexcap(nx, u))


def val(x, c, e):
    return tuple(t + c * a for t, a in zip(x, e))


def mod(v):
    return tuple(abs(t) for t in v)


def env(v):
    return max(v)


def pos(t):
    return max(t, 0)


def smallest(x, c, e):
    return max(abs(c), env(mod(val(x, c, e))))


def largest(x, c, e):
    b = abs(c)
    z = mod(val(x, c, e))
    return b + env(tuple(pos(t - b * a) for t, a in zip(z, e)))


def ball(x, e):
    return all(t <= a for t, a in zip(x, e))


def clip(x, e):
    return tuple(min(t, a) for t, a in zip(x, e))


def joined(x, e):
    return tuple(max(t, a) for t, a in zip(x, e))


def shiftback(y, e):
    return tuple(t - a for t, a in zip(y, e))


def weight(t):
    return Q(1) if t <= 0 else Q(1, 1 + t)


def tent(t):
    return pos(1 - abs(t - 2))


def lex_tests():
    for d in (2, 3):
        zero = (0,) * d
        xs = [v for v in itertools.product((-1, 0, 1), repeat=d) if v >= zero]
        caps = [None, zero] + [tuple(int(j == i) for j in range(d)) for i in range(d)]
        for u in caps:
            for x in xs:
                for y in xs:
                    eq(min(lexcap(x, u), y), min(x, lexcap(y, u)), 'exchange')
                h = lexcap(x, u)
                eq(h <= x and lexcap(h, u) == h, True, 'clip-order')
                # Direct lex oracle: the first differing magnitude decides.
                if u is None:
                    oracle, keep = True, 0
                elif not any(u):
                    oracle, keep = not any(x), d
                else:
                    keep = u.index(1) + 1
                    oracle = x[:keep] == (0,) * keep
                eq(inf(x, u), oracle, 'infinitesimal-significance')
                eq(proj(x, u), x[:keep], 'quotient-prefix')
                expected_cap = None if u is None else u[:keep]
                eq(proj(h, u), lexcap(x[:keep], expected_cap), 'quotient-map')
                eq(lexcap(x, u) == zero, x == zero if u != zero else True, 'weak-or-zero')
                for n in (1, 2, 4):
                    nx = tuple(n * a for a in x)
                    twice = tuple(2 * a for a in nx)
                    tcap = twice if u is None or twice <= u else u
                    residual = tuple(i - j for i, j in zip(twice, tcap))
                    eq(defect(x, u, 2 * n), residual, 'double-residual')
                    if lexcap(residual, u) == residual:
                        eq(nx <= tcap and lexcap(nx, u) == nx, True, 'half-step')
                if u is not None and keep:
                    for k in (1, 2):
                        eq(inf(scale(k, x), u), oracle, 'ideal-scaling')
    u, x = (1, 0), (1, 1)
    eq(inf(defect(x, u, 1), u), True, 'one-scale-false-positive')
    eq(inf(defect(x, u, 2), u), False, 'two-scale-detection')
    # The quotient by the cap (0,1) is unchanged; the ordered space is non-Archimedean.
    for n in (1, 2, 9, 100000):
        eq(scale(n, (0, 1)) < (1, 0), True, 'ambient-infinitesimal')
    # Non-total product, one identity and one genuinely weak non-Archimedean coordinate.
    a, b = ((1, 0), (0, 0)), ((0, 0), (1, 0))
    eq(all(x <= y for x, y in zip(a, b)) or all(y <= x for x, y in zip(a, b)), False, 'incomparable')
    for v in itertools.product(((0, 0), (0, 1), (1, 0), (1, 1)), repeat=2):
        caps = (None, (1, 0))
        eq(tuple(proj(x, u) for x, u in zip(v, caps)), ((), v[1][:1]), 'product-quotient')
        eq(all(inf(x, u) for x, u in zip(v, caps)), v[1][0] == 0, 'product-kernel')
    eq(plus((1, -3), (0, 4)), (1, 1), 'lex-add')


def norm_tests():
    unit = (Q(1), Q(1))
    for a, b in itertools.product((Q(1, 4), Q(1, 2), Q(1)), repeat=2):
        e = (a, b)
        # These two distinguished coordinates have an infinite constant unit-weight tail.
        # Smallest: a single supported probe realizes each coordinate, including a tail coordinate.
        for x in itertools.product((-2, -1, 0, 1, 2), repeat=2):
            for c in (-2, -1, 0, 1, 2):
                av, bv = abs(x[0] + c * a), abs(x[1] + c * b)
                s_ref = max(abs(c), av, bv)
                l_ref = max(0, av - abs(c) * a, bv - abs(c) * b) + abs(c)
                eq(smallest(x, c, e), s_ref, 'coordinate-probes')
                eq(largest(x, c, e), l_ref, 'norm-excess')
                eq(s_ref <= l_ref, True, 'order-of-norms')
                if e == unit:
                    eq(l_ref, s_ref, 'all-signs-at-unit')
        for x in itertools.product((Q(0), Q(1, 4), Q(1, 2), Q(1)), repeat=2):
            y = joined(x, e)
            z = shiftback(y, e)
            eq(y, (max(x[0], a), max(x[1], b)), 'join-probe')
            eq(z, (max(0, x[0] - a), max(0, x[1] - b)), 'join-offset')
            eq(smallest(z, 1, e), 1, 'unit-ball-smallest')
            gap = largest(z, 1, e) - 1
            eq(gap, max(0, x[0] - a, x[1] - b), 'sharp-gap')
            eq(ball(x, e), gap == 0, 'ball-detector')
            eq(clip(x, e), (min(x[0], a), min(x[1], b)), 'coordinate-clip')
            eq(env(minus(x, clip(x, e))), gap, 'defect-equals-gap')
        eq(clip(unit, e) == unit, a == 1 and b == 1, 'both-coordinates')
    for a in (Q(1, 3), Q(1, 2), Q(1)):
        e = (a, 1)
        atom, psi_offset = (1, 0), (-a, 0)
        atom_val, psi_val = val(atom, 0, e), val(psi_offset, 1, e)
        eq(tuple(min(i, j) for i, j in zip(atom_val, psi_val)), (0, 0), 'disjoint-atom-complement')
        joint = shiftback(tuple(max(i, j) for i, j in zip(atom_val, psi_val)), e)
        eq((largest(atom, 0, e), largest(psi_offset, 1, e)), (1, 1), 'disjoint-unit-norms')
        eq((smallest(joint, 1, e), largest(joint, 1, e)), (1, 2 - a), 'disjoint-max-failure')
    # Original continuous example. On [1,2] differences for the sum equal
    # (v-u)*(1 - 1/((1+u)*(1+v))); on [2,3] both summands decrease.
    grid = tuple(Q(k, 6) for k in range(-12, 31))
    vals = [weight(t) + tent(t) for t in grid]
    eq(max(vals), Q(4, 3), 'continuous-maximum')
    eq(grid[vals.index(max(vals))], 2, 'continuous-location')
    eq(weight(-1), 1, 'left-tail')
    eq(weight(1), Q(1, 2), 'right-weight')
    eq(tent(1), 0, 'left-edge')
    eq(tent(2), 1, 'peak')
    eq(tent(3), 0, 'right-edge')
    eq(1 + max(tent(t) for t in grid), 2, 'continuous-largest')
    for t, v in zip(grid, grid[1:]):
        if 1 <= t < v <= 2:
            expected = (v - t) * (1 - Q(1, (1 + t) * (1 + v)))
            eq(weight(v) + tent(v) - weight(t) - tent(t), expected, 'increasing-segment')


def worker():
    try:
        lex_tests()
        norm_tests()
    except Mismatch as exc:
        print('CHECK:' + str(exc))
        return 17
    print('WITNESSES_PASS')
    return 0


# Mutations change the computation, not the expected answers. Apply only before this table.
MUT = [
    ('else min(x, u)', 'else max(x, u)'),
    ('x if u is None', 'tuple(0 for _ in x) if u is None'),
    ('tuple(a + b for', 'tuple(a - b for'),
    ('tuple(a - b for', 'tuple(a + b for'),
    ('tuple(k * a for', 'tuple((k + 1) * a for'),
    ('if a), len(x)', 'if a >= 0), len(x)'),
    ('return 0 if u is None', 'return dim if u is None'),
    ('lead(u) + 1, dim', 'lead(u), dim'),
    ('x[:rank(u, len(x))]', 'x[rank(u, len(x)):]'),
    ('not any(proj(x, u))', 'bool(any(proj(x, u)))'),
    ('nx = scale(n, x)', 'nx = scale(1, x)'),
    ('minus(nx, lexcap(nx, u))', 'minus(lexcap(nx, u), nx)'),
    ('t + c * a for', 't - c * a for'),
    ('tuple(abs(t) for', 'tuple(t for'),
    ('return max(v)', 'return min(v)'),
    ('return max(t, 0)', 'return min(t, 0)'),
    ('max(abs(c), env(mod', 'max(0, env(mod'),
    ('b = abs(c)', 'b = c'),
    ('b + env(tuple(pos', 'env(tuple(pos'),
    ('pos(t - b * a)', 'pos(t - b)'),
    ('all(t <= a for', 'all(t < a for'),
    ('tuple(min(t, a) for', 'tuple(max(t, a) for'),
    ('tuple(max(t, a) for', 'tuple(min(t, a) for'),
    ('tuple(t - a for', 'tuple(a - t for'),
    ('Q(1) if t <= 0', 'Q(0) if t <= 0'),
    ('Q(1, 1 + t)', 'Q(1, 2 + t)'),
    ('pos(1 - abs(t - 2))', 'pos(1 - abs(t - 1))'),
    ('abs(t - 2)', 'abs(t - 3)'),
]


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
    sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))
    if sys.argv[1:] == ['--worker']:
        return worker()
    path = Path(__file__)
    data = path.read_bytes()
    src = data.decode('ascii')
    eq(b'\r' in data, False, 'LF')
    eq(max(map(len, src.splitlines())) <= 115, True, 'width')
    tree = ast.parse(src, feature_version=(3, 9))
    eq(any(isinstance(n, (ast.Assert, ast.Div)) for n in ast.walk(tree)), False, 'language-profile')
    eq(any(isinstance(n, ast.Constant) and type(n.value) is float for n in ast.walk(tree)), False, 'no-floats')
    def run(p):
        flags = ['-O'] if sys.flags.optimize else []
        return subprocess.run([sys.executable, '-B', '-S'] + flags + [str(p), '--worker'],
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False, timeout=30)
    base = run(path.resolve())
    eq((base.returncode, base.stdout, base.stderr), (0, b'WITNESSES_PASS\n', b''), 'baseline')
    front, sep, back = src.partition('# Mutations change')
    eq(bool(sep), True, 'source-boundary')
    with tempfile.TemporaryDirectory() as folder:
        for i, (old, new) in enumerate(MUT):
            eq(front.count(old), 1, 'unique-mutation-' + str(i))
            target = Path(os.path.join(folder, 'physical_mutant_%02d.py' % i))
            mutated = (front.replace(old, new, 1) + sep + back).encode('ascii')
            target.write_bytes(mutated)
            eq(target.read_bytes(), mutated, 'physical-write')
            trial = run(target)
            eq((trial.returncode, trial.stderr, trial.stdout.startswith(b'CHECK:')), (17, b'', True),
               'unrejected-mutant-' + str(i))
    print('LEX_PRODUCT_AND_NORM_BOUNDARIES_PASS')
    print('MUTATIONS_KILLED=%d/%d' % (len(MUT), len(MUT)))
    return 0


if __name__ == '__main__':
    sys.exit(main())
