"""Exact low-degree tests of an abelian twist and the nonsplit quadratic sequence."""
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding='utf-8', newline='\n')
sys.stderr.reconfigure(encoding='utf-8', newline='\n')


class Mismatch(Exception):
    pass


def check(b, label):
    if not b:
        raise Mismatch(label)


def put(p, k, v):
    v += p.get(k, 0)
    if v:
        p[k] = v
    else:
        p.pop(k, None)


def plus(a, b, c=1):
    d = a.copy()
    for k, v in b.items():
        put(d, k, c * v)
    return d


def merged(u, v):
    return tuple(sorted(u + v))


def mono(*entries):
    return {tuple(sorted(entries)): 1}


def gen(i, j):
    return 3 * i + j  # @entry


def shift(z, d):
    i, j = divmod(z, 3)
    if d == 0 and i == 0:  # @lx
        return gen(2, j)
    if d == 1 and i == 1:  # @ly
        return gen(2, j)
    if d == 2 and j == 2:  # @rx
        return gen(i, 0)
    if d == 3 and j == 2:  # @ry
        return gen(i, 1)
    return None


@lru_cache(None)
def diff(word, d):
    ans = {}
    for k, z in enumerate(word):
        w = shift(z, d)
        if w is not None:
            put(ans, merged(word[:k] + word[k + 1:], (w,)), 1)  # @deriv
    return tuple(ans.items())


def operator(t):
    ans = {}
    ops = ((0, 1, 1), (1, 0, -1), (2, 3, -1), (3, 2, 1))  # @wedge
    for (u, v), c in t.items():
        for d, e, s in ops:
            for x, cx in diff(u, d):
                for y, cy in diff(v, e):
                    put(ans, (x, y), c * s * cx * cy)  # @weights
    return ans


@lru_cache(None)
def starwords(u, v):
    part = {(u, v): 1}
    out = {}
    k = 0
    while part:
        for (p, q), c in part.items():
            put(out, merged(p, q), Fraction(c, math.factorial(k)))  # @exp
        part = operator(part)
        k += 1
    return tuple(out.items())


def mul(a, b, star=True):
    out = {}
    for p, c in a.items():
        for q, e in b.items():
            terms = starwords(p, q) if star else ((merged(p, q), 1),)
            for r, s in terms:
                put(out, r, c * e * s)
    return out


def comm(a, b):
    return plus(mul(a, b), mul(b, a), -1)  # @bracket


def parity(p):
    inv = sum(x > y for i, x in enumerate(p) for y in p[i + 1:])
    return (-1) ** inv  # @parity


def det(rows, cols, star):
    out = {}
    for p in itertools.permutations(range(len(cols))):
        term = mono()
        for i, q in enumerate(p):
            term = mul(term, mono(gen(rows[i], cols[q])), star)  # @minor
        out = plus(out, term, parity(p))
    return out


def adj(i, j):
    rows = tuple(a for a in range(3) if a != j)  # @adjrow
    cols = tuple(a for a in range(3) if a != i)  # @adjcol
    return plus({}, det(rows, cols, True), (-1) ** (i + j))  # @adjsign


def delta(p):
    out = {}
    for word, c in p.items():
        for mids in itertools.product(range(3), repeat=len(word)):
            left = tuple(sorted(gen(z // 3, a) for z, a in zip(word, mids)))  # @dleft
            right = tuple(sorted(gen(a, z % 3) for z, a in zip(word, mids)))  # @dright
            put(out, (left, right), c)
    return out


def tprod(p, q):
    out = {}
    for (u, v), c in p.items():
        for (x, y), e in q.items():
            for a, h in starwords(u, x):
                for b, j in starwords(v, y):
                    put(out, (a, b), c * e * h * j)  # @tensor
    return out


def expected(i, j, k, l):
    sign = int((i, k) == (0, 1)) - int((i, k) == (1, 0))  # @rows
    a = plus({}, mono(6 + j, 6 + l), 2 * sign)  # @cross
    if j == 2 and l == 2:  # @both
        a = plus(a, mono(3 * i, 3 * k + 1), -2)  # @first
        a = plus(a, mono(3 * i + 1, 3 * k), 2)  # @second
    return a


def shear():
    # Expand the square twice, once in tensor words, once in commutative monomials.
    monomial, tensor = {}, {}
    images = ((0, 'a'), (1, 'b'), (2, ''))
    for i, a in images:
        for j, b in images:
            w = a + b  # @freeword
            put(monomial, (tuple(sorted((i, j))), w), 1)
            if (i, j) == (0, 1):
                put(tensor, w, 1)
    section = {}
    for (indices, w), coeff in monomial.items():
        if indices == (0, 1):
            put(section, w, Fraction(coeff, 2))  # @lift
    return plus(tensor, section, -1)


def conjugate(a, b, c, d):
    # Entries of (1+r)(T tensor T)(1-r); r has just one nonzero column.
    def f(i, k, j, l):
        return mono(3 * i + j, 3 * k + l)

    def rt(i, k, j, l):
        v = f(i, k, j, l)
        left = int((i, k) == (0, 1)) - int((i, k) == (1, 0))
        return plus(v, f(2, 2, j, l), left)  # @graphleft

    v = rt(a, b, c, d)
    if (c, d) == (2, 2):
        v = plus(v, rt(a, b, 0, 1), -1)  # @graphright
        v = plus(v, rt(a, b, 1, 0))
    return v


def tests():
    check(shear() == {'ab': Fraction(1, 2), 'ba': Fraction(-1, 2)}, 'ordered free-word defect')
    check(gen(2, 1) == 7, 'coordinate orientation')
    n = range(3)
    v = [mono(a) for a in range(9)]
    for i, j, k, l in itertools.product(n, repeat=4):
        a, b = v[gen(i, j)], v[gen(k, l)]
        check(mul(a, b) == conjugate(i, k, j, l), 'twisted tensor square conjugation')
        check(comm(a, b) == expected(i, j, k, l), 'coordinate bracket')
    # Exercise exponential denominators and repeated product differentiation.
    for m in range(1, 5):
        for n2 in range(1, 5):
            lhs = mul(mono(*([0] * m)), mono(*([4] * n2)))
            rhs = {}
            for r in range(min(m, n2) + 1):
                w = tuple(sorted([0] * (m - r) + [4] * (n2 - r) + [6, 7] * r))
                rhs[w] = math.comb(m, r) * math.comb(n2, r) * math.factorial(r)  # @binom
            check(lhs == rhs, 'higher divided powers')
    matrix = tuple(range(3))
    determinant = det(matrix, matrix, False)
    check(det(matrix, matrix, True) == determinant and len(determinant) == 6, 'row determinant')
    check(determinant[(0, 4, 8)] == 1 and determinant[(1, 3, 8)] == -1, 'alternating signs')
    for a in v:
        check(comm(a, determinant) == {}, 'central determinant')
    for i, j in itertools.product(n, repeat=2):
        left, right = {}, {}
        for k in range(3):
            left = plus(left, mul(adj(i, k), v[gen(k, j)]))
            right = plus(right, mul(v[gen(i, k)], adj(k, j)))
        required = determinant if i == j else {}
        check(left == right == required, 'two-sided adjugate')
    # Coalgebra cross-check includes absolute delta indices, not only multiplicativity.
    sample = {((0,), (2,)): 1, ((1,), (5,)): 1, ((2,), (8,)): 1}
    check(delta(v[2]) == sample, 'matrix coalgebra')
    for a, b in itertools.product(v, repeat=2):
        check(delta(mul(a, b)) == tprod(delta(a), delta(b)), 'bialgebra compatibility')
    for i, k, j, l in itertools.product(n, repeat=4):
        a, b = v[gen(i, j)], v[gen(k, l)]
        c, d = v[gen(k, j)], v[gen(i, l)]
        if i == k:
            check(not comm(a, b), 'row relation')
        else:
            check(not plus(comm(a, b), comm(c, d)), 'commuting coaction')
    for a, b, c in itertools.product(v, repeat=3):
        check(mul(mul(a, b), c) == mul(a, mul(b, c)), 'associativity')


# Each substitution changes exactly one executable source line, on disk in a fresh copy.
CHANGES = (
    ('entry', '3 * i + j', '3 * j + i'),
    ('lx', 'i == 0', 'i == 1'),
    ('ly', 'i == 1', 'i == 2'),
    ('rx', 'j == 2', 'j == 1'),
    ('ry', 'j == 2', 'j == 0'),
    ('deriv', '(w,)), 1)', '(w,)), 2)'),
    ('wedge', '(0, 1, 1)', '(0, 1, -1)'),
    ('wedge', '(1, 0, -1)', '(1, 0, 1)'),
    ('wedge', '(2, 3, -1)', '(2, 3, 1)'),
    ('wedge', '(3, 2, 1)', '(3, 2, -1)'),
    ('weights', 'c * s * cx * cy', 'c * s'),
    ('exp', 'math.factorial(k)', '1'),
    ('exp', 'math.factorial(k)', 'math.factorial(k + 1)'),
    ('bracket', 'mul(b, a), -1', 'mul(b, a), 1'),
    ('parity', '(-1) ** inv', '1'),
    ('minor', 'cols[q]', 'cols[i]'),
    ('adjrow', 'a != j', 'a != i'),
    ('adjcol', 'a != i', 'a != j'),
    ('adjsign', '(-1) ** (i + j)', '1'),
    ('dleft', 'z // 3, a', 'a, z // 3'),
    ('dright', 'a, z % 3', 'z % 3, a'),
    ('tensor', 'c * e * h * j', 'c * e * h'),
    ('rows', '- int((i, k)', '+ int((i, k)'),
    ('cross', '2 * sign', 'sign'),
    ('both', 'and l == 2', 'or l == 2'),
    ('first', ', -2)', ', 2)'),
    ('second', ', 2)', ', -2)'),
    ('binom', ' * math.factorial(r)', ''),
    ('freeword', 'a + b', 'b + a'),
    ('lift', 'Fraction(coeff, 2)', 'Fraction(coeff, 3)'),
    ('graphleft', ', left)', ', -left)'),
    ('graphright', '0, 1), -1', '0, 1), 1'),
)


def mutation_suite():
    lines = Path(__file__).read_bytes().decode('ascii').splitlines(keepends=True)
    flags = ['-B', '-S'] + ['-O'] * sys.flags.optimize
    expected_flags = str(sys.flags.optimize)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp, 'changed.py')
        for tag, old, new in CHANGES:
            pos = [i for i, ln in enumerate(lines) if ln.rstrip().endswith('# @' + tag)]
            check(len(pos) == 1 and lines[pos[0]].count(old) == 1, 'mutation location ' + tag)
            candidate = lines.copy()
            candidate[pos[0]] = candidate[pos[0]].replace(old, new)
            check(candidate[pos[0]] != lines[pos[0]], 'physical substitution')
            path.write_bytes(''.join(candidate).encode('ascii'))
            cmd = [sys.executable] + flags + [str(path), '--child', expected_flags]
            run = subprocess.run(cmd, capture_output=True, timeout=60)
            check(run.returncode == 71 and run.stdout.startswith(b'MISMATCH ') and not run.stderr,
                  'not mathematically killed: ' + tag + ':' + old)


def main():
    if len(sys.argv) > 1:
        if sys.argv[1:] != ['--child', str(sys.flags.optimize)]:
            return 72
        if not sys.flags.no_site or not sys.dont_write_bytecode:
            return 72
    try:
        tests()
    except Mismatch as exc:
        print('MISMATCH ' + str(exc))
        return 71
    if len(sys.argv) == 1:
        mutation_suite()
        print('Free-word splitting defect: (ab-ba)/2.')
        print('Brackets 81; divided-power pairs 16; adjugate identities 18; coproduct pairs 81.')
        print('Tensor-square conjugation entries 81.')
        print('Coordinate triples 729 associative; polynomial coaction relations 81.')
        print('Physical single-line mathematical mutants killed: %d/%d.' % (len(CHANGES), len(CHANGES)))
    return 0


if __name__ == '__main__':
    sys.exit(main())
