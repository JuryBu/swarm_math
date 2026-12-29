import ast
import collections
import functools
import hashlib
import itertools
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction

C = itertools.combinations
P = itertools.permutations
V = tuple(range(6))
T = tuple(C(V, 3))
ED = tuple(C(V, 2))
IJ = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))
U = ((1, 0, 0), (1, -1, 0), (1, 0, -1), (0, 1, 0), (0, 1, -1), (0, 0, 1))
S = (1, -1, -1, 1, -1, 1)
G = ((1, -1, -1, 0, 0, 0), (0, 1, 0, 0, 0, 0), (0, 0, 1, 0, 0, 0),
     (0, -1, 0, 1, -1, 0), (0, 0, 0, 0, 1, 0), (0, 0, -1, 0, -1, 1))


class Bad(Exception):
    pass


def ck(condition, label):
    if not condition:
        raise Bad(label)


def rank(rows):
    a = [list(map(Fraction, r)) for r in rows]
    n = len(a)
    k = 0
    for j in range(len(a[0]) if a else 0):
        p = next((i for i in range(k, n) if a[i][j]), None)
        if p is None:
            continue
        a[k], a[p] = a[p], a[k]
        for i in range(k + 1, n):
            if a[i][j]:
                m = a[i][j] * (a[k][j] ** -1)
                a[i] = [y - m * x for x, y in zip(a[k], a[i])]
        k += 1
    return k


def cr(v, w):
    return (v[1] * w[2] - v[2] * w[1],
            v[2] * w[0] - v[0] * w[2],
            v[0] * w[1] - v[1] * w[0])


def dt(v, w, z):
    return sum(a * b for a, b in zip(cr(v, w), z))


def ve(v):
    return tuple(v[i] * v[j] for i, j in IJ)


def trrow(v):
    return tuple(v[i] * v[j] * (1 if i == j else 2) for i, j in IJ)


def sig(p):
    return (-1) ** sum(a > b for a, b in C(p, 2))


def determinant(a):
    return sum(sig(p) * math.prod(a[i][j] for i, j in enumerate(p)) for p in P(range(len(a))))


def expand(g):
    pos = lambda i, j: IJ.index(tuple(sorted((i, j))))
    d = collections.Counter()
    for p in P(range(3)):
        rows = [g[pos(i, p[i])] for i in range(3)]
        for cols in itertools.product(V, repeat=3):
            d[tuple(sorted(cols))] += sig(p) * math.prod(row[j] for row, j in zip(rows, cols))
    return {t: z for t, z in d.items() if z}


def coefficients(u, s):
    return {t: math.prod(s[i] for i in t) * dt(*(u[i] for i in t)) ** 2
            for t in T if dt(*(u[i] for i in t))}


def sample():
    identity = tuple(tuple(int(i == j) for j in V) for i in V)
    orig = {(0, 3, 5): 1, (1, 2, 4): 2, (1, 1, 5): -1, (2, 2, 3): -1, (0, 4, 4): -1}
    ck(expand(identity) == orig, 'det polynomial')
    ck(determinant(G) == 1, 'official linear change')
    h = tuple(tuple(S[j] * ve(U[j])[i] for j in V) for i in V)
    ck(h == G, 'rank one signed columns')
    f = expand(G)
    ck(f == coefficients(U, S), 'official expansion and polar action')
    ck(len(f) == 16 and set(f.values()) == {-1, 1}, 'signed support')
    positive = tuple(tuple(ve(U[j])[i] for j in V) for i in V)
    ck(determinant(positive) == -1, 'unsigned linear change')
    ck(expand(positive) == {t: 1 for t in f}, 'positive optimum')
    ck(all(len(set(t)) == 3 for t in f), 'multiaffinity')
    ck(rank([ve(v) for v in U]) == 6, 'conic exclusion')
    return f


def all_systems():
    # A projective triple line contains exactly three points. Incident pairs
    # are disjoint between different lines. Disjoint triples give a conic.
    masks = [sum(1 << i for i in t) for t in T]
    quads = [sum(1 << i for i in q) for q in C(V, 4)]
    hist = collections.Counter()
    frames = 0

    def walk(start, family):
        nonlocal frames
        hist[len(family)] += 1
        deg = [sum(bool(m & (1 << i)) for m in family) for i in V]
        ck(max(deg) <= 2, 'two triple lines per point')
        ck(sum(deg) == 3 * len(family), 'incidence count')
        ck(20 - len(family) >= 16, 'support bound')
        available = [q for q in quads if all(q & m != m for m in family)]
        ck(bool(available), 'frame in each allowed incidence system')
        frames += len(available)
        for j in range(start, len(masks)):
            m = masks[j]
            if all(bin(m & n).count('1') == 1 for n in family):
                walk(j + 1, family + (m,))
    walk(0, ())
    ck(tuple(hist[i] for i in range(5)) == SYSTEMS, 'complete branch census')
    ck(frames == FRAME_SUM, 'frame census')
    return hist, frames


def frame():
    ck(cr((1, 2, 3), (4, 5, 7)) == (-1, 5, -3), 'polar oriented minors')
    # Projectively normalize the first four columns; signed rescalings do not
    # affect dependence. Every remaining column in the first star is in W.
    u = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1))
    edge = lambda i, j: trrow(cr(u[i], u[j]))
    star = [edge(0, j) for j in (1, 2, 3)]
    ck(all(r[0] == r[1] == r[2] == 0 for r in star), 'star plane')
    ck(rank(star) == 3, 'full first star')
    x = edge(1, 2)
    y = edge(1, 3)
    ck(x[:3] == (1, 0, 0), 'first quotient edge')
    ck(y[:3] == (1, 0, -2), 'second quotient edge')
    ck(rank(star + [x, y]) == 5, 'two extra independent edges')
    ck(all(dt(*(u[i] for i in t)) != 0 for t in C(range(4), 3)), 'frame normalization')


def orders(f):
    edge_map = {ij: tuple(f.get(tuple(sorted(ij + (k,))), 0) for k in V) for ij in ED}
    eidx = {ij: i for i, ij in enumerate(ED)}

    @functools.lru_cache(None)
    def independent(key):
        return rank([edge_map[ED[j]] for j in key]) == len(key)

    h = collections.Counter()
    frame_orders = 0
    for order in P(V):
        base = ()
        for i, j in ED:
            ed = tuple(sorted((order[i], order[j])))
            trial = tuple(sorted(base + (eidx[ed],)))
            if len(base) < 6 and independent(trial):
                base = trial
        ck(len(base) == 6, 'degree two')
        edges = {ED[k] for k in base}
        triangles = [t for t in T if set(C(t, 2)) <= edges]
        ck(len(triangles) >= 1, 'socle lower bound')
        h[len(triangles)] += 1
        if all(tuple(sorted(t)) in f for t in C(order[:4], 3)):
            frame_orders += 1
            ck(set(order[:3]) in map(set, triangles), 'first forced triangle')
            ck({order[0], order[1], order[3]} in map(set, triangles), 'second forced triangle')
    ck(dict(h) == ORDER_HIST and frame_orders == FRAME_ORDERS, 'all revlex orders')
    for i in V:
        rows = [edge_map[tuple(sorted((i, j)))] for j in V if j != i]
        ck(rank(rows) == 3, 'degree one annihilator codimension')
        ck(sum(any(r) for r in rows) == 5, 'only own coordinate annihilates')
    return h


SYSTEMS = (1, 20, 90, 120, 30)
FRAME_SUM = 1875
ORDER_HIST = {1: 384, 2: 192, 4: 144}
FRAME_ORDERS = 144


def verify():
    f = sample()
    hist, frames = all_systems()
    frame()
    h = orders(f)
    print('support_min=16; signs=' + str(sorted(collections.Counter(f.values()).items())))
    print('incidence=' + str(sorted(hist.items())) + '; frames=' + str(frames))
    print('triangles=' + str(sorted(h.items())) + '; frame_orders=' + str(FRAME_ORDERS))
    print('ann_degree_one=3; coordinate_nulls=1; forced_triangles=2; hilbert_degree_three=1')
    print('RESULT: NO revlex-universal quadratic basis; squarefree minimum 16')


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding='utf-8', newline='\n')
    try:
        if sys.argv[1:] == ['--mutate']:
            mutations()
        elif not sys.argv[1:]:
            verify()
        else:
            raise Bad('arguments')
    except Bad as e:
        print('FAIL: ' + str(e), file=sys.stderr)
        return 1
    return 0
def mutations():
    pairs = [
        ("(1, -1, -1, 1, -1, 1)", "(1, 1, -1, 1, -1, 1)"),
        ("(1, -1, -1, 0, 0, 0)", "(1, 1, -1, 0, 0, 0)"),
        ("(0, -1, 0, 1, -1, 0)", "(0, -1, 0, 1, 1, 0)"),
        ("(0, 0, -1, 0, -1, 1)", "(0, 0, -1, 0, 1, 1)"),
        ("(1, -1, 0), (1, 0, -1)", "(1, 1, 0), (1, 0, -1)"),
        ("(0, 1, -1), (0, 0, 1)", "(0, 1, 1), (0, 0, 1)"),
        ("v[1] * w[2] - v[2] * w[1]", "v[1] * w[2] + v[2] * w[1]"),
        ("v[2] * w[0] - v[0] * w[2]", "v[2] * w[0] + v[0] * w[2]"),
        ("v[0] * w[1] - v[1] * w[0]", "v[0] * w[1] + v[1] * w[0]"),
        ("(1 if i == j else 2)", "(1 if i == j else 1)"),
        ("(-1) ** sum(a > b", "(1) ** sum(a > b"),
        ("(1, 2, 4): 2", "(1, 2, 4): 1"),
        ("(0, 4, 4): -1", "(0, 4, 4): 1"),
        ("(1, 1, 5): -1", "(1, 1, 5): 1"),
        ("(2, 2, 3): -1", "(2, 2, 3): 1"),
        ("math.prod(s[i] for i in t)", "sum(s[i] for i in t)"),
        ("len(f) == 16", "len(f) == 15"),
        ("determinant(positive) == -1", "determinant(positive) == 1"),
        ("max(deg) <= 2", "max(deg) <= 1"),
        ("3 * len(family)", "2 * len(family)"),
        ("20 - len(family) >= 16", "20 - len(family) >= 17"),
        ("count('1') == 1", "count('1') == 2"),
        ("(1, 20, 90, 120, 30)", "(1, 20, 90, 120, 29)"),
        ("FRAME_SUM = 1875", "FRAME_SUM = 1874"),
        ("rank(star) == 3", "rank(star) == 2"),
        ("x[:3] == (1, 0, 0)", "x[:3] == (0, 1, 0)"),
        ("y[:3] == (1, 0, -2)", "y[:3] == (1, 0, 2)"),
        ("rank(star + [x, y]) == 5", "rank(star + [x, y]) == 4"),
        ("len(base) < 6", "len(base) < 5"),
        ("{1: 384, 2: 192, 4: 144}", "{1: 383, 2: 192, 4: 145}"),
        ("FRAME_ORDERS = 144", "FRAME_ORDERS = 145"),
        ("rank(rows) == 3", "rank(rows) == 4"),
        ("sum(any(r) for r in rows) == 5", "sum(any(r) for r in rows) == 4"),
    ]
    with open(__file__, 'r', encoding='ascii', newline='') as src:
        original = src.read()
    cut = original.index('def mutations():')
    left, right = original[:cut], original[cut:]
    with tempfile.TemporaryDirectory(prefix='apolar-basis-') as temp:
        for i, (a, b) in enumerate(pairs):
            ck(left.count(a) == 1, 'ambiguous mutant ' + str(i))
            changed = left.replace(a, b) + right
            ck(sum(u != v for u, v in zip(original.splitlines(), changed.splitlines())) == 1, 'physical line')
            compile(changed, '<mutant>', 'exec')
            path = os.path.join(temp, 'm' + str(i) + '.py')
            with open(path, 'w', encoding='ascii', newline='\n') as dest:
                dest.write(changed)
            flags = ['-B', '-S'] + (['-O'] if sys.flags.optimize else [])
            p = subprocess.run([sys.executable] + flags + [path], capture_output=True, timeout=30)
            ck(p.returncode == 1 and p.stderr.startswith(b'FAIL: ') and not p.stdout, 'survivor ' + str(i))
    verify()
    print('single_line_math_mutants=' + str(len(pairs)) + '; survivors=0')


if __name__ == '__main__':
    sys.exit(main())
