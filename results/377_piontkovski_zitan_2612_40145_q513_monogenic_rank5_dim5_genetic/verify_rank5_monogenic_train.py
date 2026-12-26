"""Exact coefficient and linear-algebra certificates for the accompanying paper."""
import argparse
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def add(*polys):
    ans = {}
    for p in polys:
        for m, v in p.items():
            ans[m] = ans.get(m, 0) + v
    return {m: c for m, c in ans.items() if c}


def times(p, c):
    return {m: v*c for m, v in p.items() if v*c}


def mul(p, q):
    ans = {}
    for i, a in p.items():
        for j, b in q.items():
            m = tuple(sorted(i+j))
            ans[m] = ans.get(m, 0) + a*b
    return {m: c for m, c in ans.items() if c}


def plus(*vs):
    return [add(*a) for a in zip(*vs)]


def scale(v, c):
    return [times(p, c) for p in v]


def generic(n):
    return [{(i,): 1} for i in range(n)]


def unit(n, i):
    return [{(): 1} if j == i else {} for j in range(n)]


def prod(A, x, y):
    p = [{} for _ in x]
    for i, j, k, c in A:
        v = mul(x[i], y[j])
        if i != j:
            v = add(v, mul(x[j], y[i]))
        p[k] = add(p[k], times(v, c))
    return p


def image(E, x):
    return [add(*(times(z, a) for z, a in zip(x, row))) for row in E]


def word(A, E, u, ops, x):
    for op in ops[::-1]:
        x = image(E, x) if op == 'E' else prod(A, u, x)
    return x


# Coefficient of degree four in the normalized cubic defect identity.
# u^4=0 in the two tables below; q2 and the constant -I term disappear.
def quartic(A, E, u):
    v = prod(A, u, u)
    return plus(scale(word(A, E, u, 'LLLE', u), 2),
                *(word(A, E, u, a, v) for a in ('ELL', 'LEL', 'LLE')))


def homogeneous_rows(A, n):
    u = generic(n)
    zero = [[0]*n for _ in u]
    check(not any(word(A, zero, u, 'LLL', u)), 'u fourth power')
    rows = {}
    for col in range(n*n):
        E = [r[:] for r in zero]
        i, j = divmod(col, n)
        E[i][j] = 1
        for k, f in enumerate(quartic(A, E, u)):
            for mon, coeff in f.items():
                rows.setdefault((k, mon), [0]*(n*n))[col] = coeff
    return [row for _, row in sorted(rows.items())]


def gauss(rows):
    """Return RREF, pivots, and original indices of independent rows."""
    a = [list(map(Fraction, row)) for row in rows]
    piv, idx = [], list(range(len(a)))
    for j in range(len(a[0])):
        i = len(piv)
        t = next((k for k in range(i, len(a)) if a[k][j]), None)
        if t is None:
            continue
        idx[i], idx[t] = idx[t], idx[i]
        a[i], a[t] = a[t], a[i]
        factor = Fraction(1, a[i][j])
        a[i] = [x*factor for x in a[i]]
        for k in range(len(a)):
            if k != i and a[k][j]:
                v = a[k][j]
                a[k] = [y-v*x for x, y in zip(a[i], a[k])]
        piv.append(j)
    return a[:len(piv)], piv, idx[:len(piv)]


def determinant(rows):
    a = [list(map(Fraction, r)) for r in rows]
    d = Fraction(1)
    for i in range(len(a)):
        k = next((j for j in range(i, len(a)) if a[j][i]), None)
        if k is None:
            return 0
        if k != i:
            a[k], a[i] = a[i], a[k]
            d = -d
        v = a[i][i]
        d *= v
        for j in range(i+1, len(a)):
            c = a[j][i]*Fraction(1, v)
            a[j] = [x-c*y for x, y in zip(a[j], a[i])]
    return d


def cert(A, n, forms):
    rows = homogeneous_rows(A, n)
    red, piv, inds = gauss(rows)
    expected = [[f.get(j, 0) for j in range(n*n)] for f in forms]
    check(red == expected, 'entire quartic row space')
    # The minor witnesses rank in every odd characteristic. The unit
    # leading minors of the displayed RREF present the upper bound integrally.
    m = abs(determinant([[rows[i][j] for j in piv] for i in inds]))
    check(m.denominator == 1 and m > 0, 'minor')
    v = m.numerator
    check(not (v & (v-1)), 'odd characteristic rank')
    print('dimension', n, 'rank', len(piv), 'nullity', n*n-len(piv),
          'minor', v, 'sparse rows', len(rows))


S = [(0, 3, 2, 1), (0, 4, 3, -1), (1, 2, 3, 1), (1, 3, 4, 1)]
D = [(0, 0, 1, 1), (0, 1, 2, 1), (1, 1, 3, 1)]
# e,n,v,w,z.  Weight-one square has two outputs.
G = [(0, 0, 0, 1), (0, 0, 1, 1), (1, 1, 2, 1),
     (0, 2, 3, 1), (1, 2, 4, 1)]


def homogeneous_train(A, n, coeff):
    x = generic(n)
    p = x
    z = [{} for _ in x]
    for k, a in enumerate(coeff, 1):
        weight = {(0,)*(len(coeff)-k): a}
        z = plus(z, [mul(weight, c) for c in p])
        p = prod(A, x, p)
    return not any(z)


def rankcols(vs):
    return len(gauss([[p.get((), 0) for p in v] for v in vs])[1])


def principal(A, x, k):
    p = x
    out = [p]
    for _ in range(k-1):
        p = prod(A, x, p)
        out.append(p)
    return out


def run():
    # All slot multisets, not five-factor polarization divided by 5!.
    check(homogeneous_train(G, 5, [0, 0, 0, -1, 1]), 'positive identity')
    e, n, v, w, z = [unit(5, i) for i in range(5)]
    g = plus(prod(G, e, e), scale(e, -1))
    h = prod(G, g, g)
    basis = [e, g, h, prod(G, e, h), prod(G, g, h)]
    check(abs(determinant([[p.get((), 0) for p in a] for a in basis])) == 1,
          'one generator unimodular basis')
    pw = principal(G, plus(e, scale(n, -1)), 4)
    check(rankcols(pw) == 4, 'rank not below five')
    # Also over every field of odd characteristic, a 4-minor is a unit at odd primes.
    mat = [[p.get((), 0) for p in v0] for v0 in pw]
    minors = [int(determinant([[r[i] for i in c] for r in mat]))
              for c in itertools.combinations(range(5), 4)]
    check(math.gcd(*minors) == 8, 'rank witness minors')
    # Suttles and Abraham, dimension six. (X-1)^4 X.
    ab = [(0, i, i, 1) for i in range(6)] + [
        (i+1, j+1, k+1, h0) for i, j, k, h0 in S]
    check(homogeneous_train(ab, 6, [1, -4, 6, -4, 1]), 'unital identity')
    s, t, p = [unit(6, i) for i in (1, 2, 3)]
    check(prod(ab, s, prod(ab, t, p)) == p, 'non-genetic eigenspace')
    check(rankcols(principal(ab, plus(unit(6, 0), s, t, p), 4)) == 4,
          'Abraham lower bound')
    sf = [{0: 1, 6: -1}] + [{k: 1} for k in (1, 2, 3, 4, 5, 7, 8, 9)] + [
        {12: 1, 24: -1}, {13: 1, 19: 1}, {14: 1}, {17: 1, 23: -1}, {22: 1}]
    cert(S, 5, sf)
    cert(D, 4, [{1: 1, 6: 1}, {2: 1}, {3: 1}, {7: 1}])
    # Symbolic cubic coefficient along b in the sole exceptional law.
    # E_ab=-h, E_bc=h, E_cd=k. Other entries are independent indeterminates.
    b = unit(4, 1)
    E = [[{(4*i+j,): 1} for j in range(4)] for i in range(4)]
    for i, j in ((0, 2), (0, 3), (1, 3)):
        E[i][j] = {}
    E[0][1] = times(E[1][2], -1)
    def action(x):
        return [add(*(mul(f, g0) for f, g0 in zip(r, x))) for r in E]
    def L(x):
        return prod(D, b, x)
    def W(ops, x):
        for op in ops[::-1]:
            x = action(x) if op == 'E' else L(x)
        return x
    # Q has arbitrary quadratic coefficient: its degree-three contribution
    # vanishes; the linear coefficient and constant defect terms vanish too.
    b2 = L(b)
    lin = plus(scale(action(b), 2), scale(b, -1))
    check(not any(plus(W('LL', lin), W('EL', b2), W('LE', b2))),
          'quadratic-coefficient independence')
    check(not any(L(b2)), 'linear-coefficient independence')
    check(all(not any(W('LLL', unit(4, j))) for j in range(4)),
          'constant defect independence')
    cubic = plus(*(W(s0, lin) for s0 in ('ELL', 'LEL', 'LLE')),
                 *(W(s0, b2) for s0 in ('EEL', 'ELE', 'LEE')))
    check(cubic == [{}, {}, {}, {(6, 6): -2, (6, 11): 1}], 'cubic obstruction')
    tr = add(*(W('EEL', unit(4, j))[j] for j in range(4)))
    check(tr == {(6, 6): -1, (6, 11): 1}, 'isospectral trace')
    print('PASS: exact divided coefficients; one generator; non-genetic control; exceptional obstruction')


MUTATIONS = [
    ('(0, 4, 3, -1)', '(0, 4, 3, 1)'),
    ('(1, 1, 3, 1)]', '(1, 1, 2, 1)]'),
    ('(1, 2, 4, 1)]', '(1, 2, 3, 1)]'),
    ('[0, 0, 0, -1, 1]', '[0, 0, 0, 1, 1]'),
    ('[1, -4, 6, -4, 1]', '[1, -4, 5, -4, 1]'),
    ('{0: 1, 6: -1}', '{0: 1, 6: 1}'),
    ('{13: 1, 19: 1}', '{13: 1, 19: -1}'),
    ('{1: 1, 6: 1}', '{1: 1, 6: -1}'),
    ('prod(ab, s, prod(ab, t, p))', 'prod(ab, t, prod(ab, s, p))'),
    ('(6, 6): -2', '(6, 6): -1'),
    ('(6, 6): -1, (6, 11): 1}, \'isospectral trace\'', '(6, 6): 1, (6, 11): 1}, \'isospectral trace\''),
    ('== 8, \'rank witness minors\'', '== 7, \'rank witness minors\''),
]


def mutate():
    src = Path(__file__).read_bytes().decode('ascii')
    prefix, sep, suffix = src.partition('\nMUTATIONS = ')
    check(bool(sep), 'mutation boundary')
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp).joinpath('variant.py')
        for old, new in MUTATIONS:
            check(prefix.count(old) == 1, 'ambiguous mutation: '+old)
            path.write_bytes((prefix.replace(old, new)+sep+suffix).encode('ascii'))
            for flags in (['-B', '-S'], ['-B', '-S', '-O']):
                p = subprocess.run([sys.executable]+flags+[str(path)],
                                   capture_output=True, timeout=60)
                check(p.returncode != 0 and b'ValueError:' in p.stderr,
                      'surviving or inconclusive mutation: '+old)
    print('physical source mutants killed in both modes:', len(MUTATIONS))


if __name__ == '__main__':
    cli = argparse.ArgumentParser()
    cli.add_argument('--mutate', action='store_true')
    opts = cli.parse_args()
    run()
    if opts.mutate:
        mutate()
