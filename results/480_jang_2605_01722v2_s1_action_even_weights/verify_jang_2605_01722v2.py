"""Exact fixed-point arithmetic; run with --mutations for physical source mutation tests."""
import ast
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd, prod
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Bad(Exception):
    pass


def check(test, name):
    if not test:
        raise Bad(name)


PARAM = {
    'A': ((0, 1), (0, 1, 4), (0, 1, 0), 1),
    'B': ((0, 4), (0, 1, 2), (0, -1, 1), 1),
    'C': ((0, 1), (0, 1, 2, 3), (0, 0, 0, 1), 1),
    'D': ((0, 1, 4), (0, 1, 3), (0, 0, 1), -1),
}
SIX = (('A10', 'B00'), ('A12', 'B02'))
THIRD = ('A00', 'B01')
EIGHT = (('C00', 'C03'), ('C01', 'C02'), ('C10', 'D01'), ('C13', 'D02'))
ORACLE = (
    (1, 1, 4), (1, -1, 3), (1, -4, -3), (-1, 2, 4), (-1, -2, 2), (-1, -4, -2),
    (4, 1, 2), (4, -1, 1), (4, -2, -1), (-4, -3, 6), (-4, 3, 9), (-4, -6, -9),
)


def points(name):
    base, const, twist, ori = PARAM[name]
    data = {}
    for i, x in enumerate(base):
        fibre = tuple(a + m * x for a, m in zip(const, twist))
        check(len(set(fibre)) == len(fibre), 'nonisolated')
        for j, y in enumerate(fibre):
            h = tuple(z - x for k, z in enumerate(base) if k != i)
            v = tuple(z - y for k, z in enumerate(fibre) if k != j)
            data[name + str(i) + str(j)] = (ori, h + v)
    return data


def wts(row):
    return tuple(sorted(abs(v) for v in row[1]))


def sign(row):
    return row[0] * (-1) ** sum(v < 0 for v in row[1])


def glue(data, pairs):
    left = data.copy()
    for a, b in pairs:
        check(a in left and b in left and a != b, 'point reuse')
        p, q = left.pop(a), left.pop(b)
        check(wts(p) == wts(q) and sign(p) == -sign(q), 'unoriented or unmatched neck')
    return left


def profile(data):
    return Counter(v for p in data.values() for v in wts(p))


def majority(data, w):
    return sorted((wts(p).count(w), k) for k, p in data.items() if w in wts(p))


def pairing(c):
    n = sum(c)
    if n % 2 or max(c, default=0) * 2 > n:
        return None
    v = [i for i, k in enumerate(c) for _ in range(k)]
    h = n // 2
    return list(zip(v[:h], v[h:]))


def mul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r


def factor(k, s):
    return [1] + [0] * (k - 1) + [s]


def signature(data, sig):
    cap = Counter()
    for p in data.values():
        cap |= Counter(wts(p))
    den = [1]
    for k, c in cap.items():
        for _ in range(c):
            den = mul(den, factor(k, -1))
    diff = [-sig * x for x in den]
    for p in data.values():
        ww = wts(p)
        poly = [sign(p)]
        for k, c in cap.items():
            t = ww.count(k)
            for _ in range(t):
                poly = mul(poly, factor(k, 1))
            for _ in range(c - t):
                poly = mul(poly, factor(k, -1))
        check(len(poly) == len(diff), 'polynomial degrees')
        for i, a in enumerate(poly):
            diff[i] += a
    check(not any(diff), 'G-signature')


def abbv(data):
    out = [Fraction(0) for _ in range(4)]
    for p in data.values():
        x = wts(p)
        e = prod(x) * sign(p)
        p1 = sum(z * z for z in x)
        p2 = sum(a * a * b * b for a, b in combinations(x, 2))
        for i, num in enumerate((1, p1, p1 * p1, p2)):
            out[i] += Fraction(num, e)
    check(out[:2] == [0, 0], 'ABBV in negative degrees')
    return out[2:]


def intertwiners(A, B):
    for a, b, perm in [('A10', 'B00', (3, -1, 2)),
                       ('A12', 'B02', (-2, 3, 1)),
                       ('A00', 'B01', (3, -1, 2))]:
        src, dst = A[a][1], B[b][1]
        check(sorted(map(abs, perm)) == [1, 2, 3], 'permutation')
        out = tuple(src[abs(v) - 1] * (1 if v > 0 else -1) for v in perm)
        check(out == dst and sum(v < 0 for v in perm) % 2 == 1, 'real intertwiner')


def census():
    def balanced(rows):
        for k in set().union(*map(set, rows)):
            c = [r.count(k) for r in rows]
            check(sum(c) % 2 == 0 and max(c) <= sum(c) - max(c), 'family census')

    ct = Counter()
    for n in (2, 3, 4):
        for seq in combinations(range(1, 9), n):
            t = (0,) + seq
            balanced([tuple(abs(x - y) for y in t if x != y) for x in t])
            ct['CP'] += 1
            if n == 3:
                balanced([tuple(abs(x - y) for x in block for y in t if y not in block)
                          for block in combinations(t, 2)])
                ct['Gr24'] += 1
            if n == 2:
                balanced([tuple(y - x for x, y in combinations(t, 2))] * 6)
                ct['flag3'] += 1
    for n in (1, 2):
        for t in combinations(range(7), n + 1):
            balanced([tuple(z for y in t if y != x for z in (abs(x - y), x + y)) for x in t])
            ct['HP'] += 1
    for a, b in product(range(1, 7), repeat=2):
        balanced([(a, b, a + b, 2 * a + b, 3 * a + b, 3 * a + 2 * b)] * 12)
        ct['G2flag'] += 1
    check(ct == {'CP': 154, 'Gr24': 56, 'flag3': 28, 'HP': 56, 'G2flag': 36}, 'census size')


def verify():
    A, B, C, D = (points(s) for s in 'ABCD')
    check(tuple(p[1] for p in (A | B).values()) == ORACLE, 'signed chart table')
    check(mul([1, 2], [3, 4]) == [3, 10, 8], 'convolution')
    check(factor(3, -1) == [1, 0, 0, -1], 'denominator factor')
    intertwiners(A, B)
    census()
    M = glue(A | B, SIX)
    N = glue(M, [THIRD])
    E = glue(C | D, EIGHT)
    check(sorted(M) == ['A00', 'A01', 'A02', 'A11', 'B01', 'B10', 'B11', 'B12'], 'eight survivors')
    check(sorted(N) == ['A01', 'A02', 'A11', 'B10', 'B11', 'B12'], 'six survivors')
    check(sorted(E) == ['C11', 'C12', 'D00', 'D10', 'D11', 'D12', 'D20', 'D21', 'D22'], 'nine survivors')
    check(majority(M, 2) == majority(N, 2) == [(2, 'A11')], 'sixfold majority')
    check(majority(E, 2) == [(2, 'C12')], 'eightfold majority')
    check(wts(E['C12']) == (1, 1, 2, 2), 'eightfold chart')
    res = {k: tuple(z // 2 for z in wts(M[k]) if z % 2 == 0) for k in ('A11', 'B10', 'B12')}
    check(res == {'A11': (1, 1), 'B10': (2, 3), 'B12': (2, 3)}, 'residual weights')
    check(gcd(*wts(M['A11'])) == gcd(*wts(E['C12'])) == 1, 'faithfulness')
    for T, sig in [(A, 0), (B, 0), (M, 0), (N, 0), (C, 0), (D, -1), (E, -1)]:
        check(sum(sign(p) for p in T.values()) == sig, 'sign at zero')
        check(all(not (k % 2) for k in profile(T).values()), 'global parity')
        signature(T, sig)
        s, t = abbv(T)
        if len(next(iter(T.values()))[1]) == 4:
            check(7 * t - s == 45 * sig, 'Hirzebruch')
    check(abbv(E) == [Fraction(-25), Fraction(-10)], 'eightfold numbers')
    n = 0
    for c in product(range(4), repeat=5):
        pairs = pairing(c)
        good = sum(c) % 2 == 0 and all(x <= sum(c) - x for x in c)
        check((pairs is not None) == good, 'pairing domain')
        if pairs is not None:
            check(all(x != y for x, y in pairs), 'loops')
            counts = Counter(i for pair in pairs for i in pair)
            check([counts[j] for j in range(5)] == list(c), 'occurrences')
        n += 1
    check(n == 1024, 'pairing census')
    print('PASS 330 bounded homogeneous actions: CP 154, Gr(2,4) 56, flags 28+36, HP 56.')
    print('PASS real dimensions 6,8; fixed points 8,6,9; sole double weight 2 in each.')
    print('PASS explicit gluing maps, signs, residual action, parity; 1024 multiplicity profiles.')
    print('PASS seven polynomial G-signature identities and ABBV(unit,p1); fourfold L-genus checked.')


# Mutation catalogue follows.
EDITS = [
    ("'A': ((0, 1)", "'A': ((0, 2)"),
    ("(0, 1, 4), (0, 1, 0), 1", "(0, 1, 5), (0, 1, 0), 1"),
    ("(0, 1, 4), (0, 1, 0), 1", "(0, 1, 4), (0, 2, 0), 1"),
    ("(0, 1, 4), (0, 1, 0), 1", "(0, 1, 4), (0, 1, 0), -1"),
    ("'B': ((0, 4)", "'B': ((0, 3)"),
    ("(0, 1, 2), (0, -1, 1)", "(0, 1, 3), (0, -1, 1)"),
    ("(0, -1, 1), 1", "(0, 1, 1), 1"),
    ("(0, -1, 1), 1", "(0, -1, -1), 1"),
    ("(0, -1, 1), 1", "(0, -1, 1), -1"),
    ("'C': ((0, 1)", "'C': ((0, 2)"),
    ("(0, 1, 2, 3), (0, 0", "(0, 1, 2, 5), (0, 0"),
    ("(0, 0, 0, 1), 1", "(0, 0, 1, 1), 1"),
    ("(0, 0, 0, 1), 1", "(0, 0, 0, 1), -1"),
    ("'D': ((0, 1, 4)", "'D': ((0, 1, 5)"),
    ("(0, 1, 3), (0, 0, 1)", "(0, 2, 3), (0, 0, 1)"),
    ("(0, 0, 1), -1", "(0, 0, -1), -1"),
    ("(0, 0, 1), -1", "(0, 0, 1), 1"),
    ("SIX = (('A10', 'B00')", "SIX = (('A11', 'B00')"),
    ("('A12', 'B02'))", "('A12', 'B01'))"),
    ("THIRD = ('A00', 'B01')", "THIRD = ('A01', 'B01')"),
    ("('C00', 'C03')", "('C00', 'C01')"),
    ("('C01', 'C02')", "('C00', 'C02')"),
    ("('C10', 'D01')", "('C10', 'D02')"),
    ("('C13', 'D02')", "('C13', 'D12')"),
    ("a + m * x for", "a - m * x for"),
    ("tuple(z - x for", "tuple(x - z for"),
    ("tuple(z - y for", "tuple(y - z for"),
    ("h + v)", "v + h)"),
    ("abs(v) for v in row[1]", "v for v in row[1]"),
    ("row[0] * (-1)", "abs(row[0]) * (-1)"),
    ("(3, -1, 2)),\n                       ('A12'", "(3, 1, 2)),\n                       ('A12'"),
    ("(-2, 3, 1)),", "(2, 3, 1)),"),
    ("('A00', 'B01', (3, -1, 2))", "('A00', 'B01', (2, -1, 3))"),
    ("v > 0 else -1", "v > 0 else 1"),
    ("max(c, default=0) * 2 > n", "max(c, default=0) * 2 >= n"),
    ("if n % 2 or max", "if n % 3 or max"),
    ("h = n // 2", "h = n // 3"),
    ("v[:h], v[h:]", "v[:h], v[:h]"),
    ("r[i + j] += a * b", "r[i + j] -= a * b"),
    ("[0] * (k - 1) + [s]", "[0] * (k - 1) + [-s]"),
    ("poly = [sign(p)]", "poly = [1]"),
    ("range(c - t)", "range(c)"),
    ("[-sig * x for x in den]", "[sig * x for x in den]"),
    ("prod(x) * sign(p)", "prod(x)"),
    ("sum(z * z for z in x)", "sum(z for z in x)"),
    ("a * a * b * b for", "a * b for"),
    ("if z % 2 == 0)", "if z % 2 != 0)"),
    ("z // 2 for z in wts", "z for z in wts"),
]


def mutations():
    source = Path(__file__).read_bytes().decode("ascii")
    core, sep, tail = source.partition("# Mutation catalogue follows.")
    check(sep and len(EDITS) >= 35, 'mutation catalogue')
    flags = ['-B', '-S'] + (['-O'] if sys.flags.optimize else [])
    killed = 0
    with TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(EDITS):
            check(core.count(old) == 1 and old != new, 'ambiguous mutation ' + str(i + 1))
            path = Path(tmp).joinpath('mut_' + str(i + 1) + '.py')
            change = core.replace(old, new) + sep + tail
            ast.parse(change)
            path.write_bytes(change.encode("ascii"))
            test = subprocess.run([sys.executable] + flags + [str(path)], capture_output=True)
            check(test.returncode == 17 and test.stdout.startswith(b'REJECT ') and not test.stderr,
                  'survived or crashed ' + str(i + 1))
            killed += 1
    print('PASS %d/%d physical source mutations rejected by mathematical checks; no crashes.'
          % (killed, len(EDITS)))


if __name__ == '__main__':
    try:
        if sys.argv[1:] == ['--mutations']:
            mutations()
        elif not sys.argv[1:]:
            verify()
        else:
            raise Bad('arguments')
    except Bad as err:
        print('REJECT ' + str(err))
        sys.exit(17)
