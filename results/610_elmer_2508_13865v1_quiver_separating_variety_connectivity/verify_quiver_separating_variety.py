"""Exact finite checks for the quiver separating-set argument (not a proof assistant)."""
import itertools
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction
from functools import lru_cache
from pathlib import Path


def need(condition, tag):
    if not condition:
        raise ValueError(tag)


def euler(a, b, edges):
    diag = sum(i * j for i, j in zip(a, b))  # m01
    off = sum(a[i] * b[j] for i, j in edges)  # m02
    return diag - off  # m03


def cartan(d, edges):
    c = [2 * x for x in d]  # m04
    for i, j in edges:
        c[i] -= d[j]  # m05
        c[j] -= d[i]  # m06
    return c


def ground(d, b, edges):
    c = cartan(d, edges)
    x = [Fraction(v, w) for v, w in zip(b, d)]
    bulk = sum(di * ci * xi * (1 - xi) for di, ci, xi in zip(d, c, x))  # m07
    cut = sum(d[i] * d[j] * (x[i] - x[j]) ** 2 for i, j in edges)  # m08
    return bulk - cut  # m09


def incidence(d, b, edges):
    h = tuple(i - j for i, j in zip(d, b))  # m10
    rep = sum(d[i] * d[j] for i, j in edges)
    base = sum(i * j for i, j in zip(b, h))  # m11
    forced = sum(b[i] * h[j] for i, j in edges)  # m12
    weight = euler(h, b, edges) - euler(b, h, edges)  # m13
    return rep + base - forced, weight


def arm_tree(lengths):
    scale = math.lcm(*lengths)
    d, edges = [scale], []
    for length in lengths:
        parent = 0
        for k in range(1, length):
            edges.append((parent, len(d)))
            parent = len(d)
            d.append((length - k) * scale // length)  # m14
    return tuple(d), edges


def principal_dets(size, edges):
    a = [[2 * int(i == j) for j in range(size)] for i in range(size)]
    for i, j in edges:
        a[i][j] -= 1
        a[j][i] -= 1

    @lru_cache(None)
    def det(rows, cols):
        if not rows:
            return 1
        total = 0
        for k, col in enumerate(cols):
            v = a[rows[0]][col]
            if v:
                minor = det(rows[1:], cols[:k] + cols[k + 1:])
                total += (1 if k % 2 == 0 else -1) * v * minor  # m15
        return total

    return [det(t, t) for r in range(size + 1) for t in itertools.combinations(range(size), r)]


def slice_dimensions(n, p, r):
    cod = (n - 1) * p * p + p  # m16
    quotient = (n - 1) * p * p + 1  # m17
    ambient_loop_pair = 2 * n * p * p  # m18
    smallest = (n + 1) * p * p - p  # m19
    biggest = (n + 1) * p * p - 1  # m20
    t = r - 1  # m21
    return cod + t, quotient + t, ambient_loop_pair, smallest, biggest


def residues(v):
    p = tuple(itertools.combinations(range(4), 2))
    return tuple(v[i][0] * v[j][1] - v[i][1] * v[j][0] for i, j in p)  # m22


def plucker(z):
    a, b, c, d, e, f = z
    return a * f - b * e + c * d  # m23


def symp(x, y):
    first = x[0] * y[1] - x[1] * y[0]  # m24
    second = x[2] * y[3] - x[3] * y[2]  # m25
    return first - second  # m26


def star_dimensions(k):
    dim_rep = 2 * 4 * k  # m27
    dim_group = 3 * k  # m28
    grams = math.comb(4, 2) * k  # m29
    lagrangian_dim = 3
    null_dim = (lagrangian_dim + 2 * 4) * k  # m30
    return dim_rep - dim_group, grams, 2 * dim_rep - null_dim


def verify():
    need(euler((2, 3), (5, 7), [(0, 1)]) == 17, 'Euler order')
    need(cartan((3, 2), [(0, 0), (1, 0)]) == [-2, 1], 'loop counted twice')
    graphs = [((1,), [(0, 0)] * 2, -1), ((1, 1), [(0, 1)] * 3, -1),
              ((2, 1, 1, 1, 1, 1), [(i, 0) for i in range(1, 6)], -1),
              ((2, 1), [(0, 0), (0, 1)], -1)]
    for lengths, q in [((2, 3, 7), -21), ((2, 4, 5), -10), ((3, 3, 4), -6)]:
        d, edges = arm_tree(lengths)
        graphs.append((d, edges, q))
    count = 0
    for d, edges, q in graphs:
        size = len(d)
        need(euler(d, d, edges) == q, 'negative Tits witness')
        delta = cartan(d, edges)
        need(max(delta) <= 0 and min(delta) < 0, 'fundamental cone')
        need(sum(i * j for i, j in zip(delta, d)) == 2 * q, 'Cartan pairing')
        dets = principal_dets(size, edges)
        need(all(v >= 0 for v in dets[:-1]) and dets[-1] < 0, 'minimal vertex obstruction')
        # Edge-deletion check for multigraphs and trees alike.
        for edge in range(len(edges)):
            ds = principal_dets(size, edges[:edge] + edges[edge + 1:])
            need(min(ds) >= 0, 'minimal edge obstruction')
        trials = [tuple(int((mask >> i) & 1) * v for i, v in enumerate(d)) for mask in range(1 << size)]
        trials.extend(tuple((v * (m + i + 1)) % (v + 1) for i, v in enumerate(d)) for m in range(12))
        if max(d) <= 2:
            trials.extend(itertools.product(*(range(v + 1) for v in d)))
        # Independent integer-scaled ground identity, sampled on the larger examples.
        for orient in [edges, [(j, i) for i, j in edges]]:
            for b in dict.fromkeys(trials):
                h = tuple(x - y for x, y in zip(d, b))
                pairing = euler(b, h, orient) + euler(h, b, orient)
                need(ground(d, b, orient) == pairing, 'ground-state identity')
                rep = sum(d[i] * d[j] for i, j in orient)
                inc, weight = incidence(d, b, orient)
                need(inc - rep == euler(b, h, orient), 'incidence')
                need(weight == euler(d, b, orient) - euler(b, d, orient), 'stability sign')
                if any(b) and any(h):
                    need(pairing < 0 and (weight < 0 or inc < rep), 'proper subdimension')
                count += 1
        for p in (4, 5, 7):
            n = 1 - q
            lower, dim, amb, small, large = slice_dimensions(n, p, size)
            rep = sum(p * d[i] * p * d[j] for i, j in edges)
            sl = sum((p * i) ** 2 - 1 for i in d)
            need(dim == rep - sl, 'slice quotient dimension')
            need(amb == 2 * n * p ** 2, 'ambient')
            need(large == n * p ** 2 + p ** 2 - 1, 'graph component')
            need(large - small == p - 1, 'subdimension gap')
            need(lower == amb - small + size - 1 and lower - dim == p - 1, 'height transfer')
    for k in range(1, 8):
        need(star_dimensions(k) == (5 * k, 6 * k, 5 * k), 'tame Gram count vs component height')
    cols = ((1, 3), (2, -1), (-2, 4), (3, 2))
    left = residues(cols)
    need(left == (-7, 10, -7, 6, 7, -16), 'signed brackets')
    need(plucker(left) == 0, 'Plucker relation')
    pairs = list(itertools.combinations(range(4), 2))
    for perm in itertools.permutations(cols):
        right = residues(perm)
        stack = [a + b for a, b in zip(cols, perm)]
        need(tuple(symp(stack[i], stack[j]) for i, j in pairs) == tuple(a - b for a, b in zip(left, right)),
             'stacked Gram differences')
    # Exhaust the 4-column F_2 Gram map; inconclusive alone about characteristic zero.
    vectors = list(itertools.product((0, 1), repeat=4))
    pairval = [[symp(x, y) % 2 for y in vectors] for x in vectors]
    seen = set()
    for a, b, c, d in itertools.product(range(16), repeat=4):
        seen.add((pairval[a][b], pairval[a][c], pairval[a][d], pairval[b][c], pairval[b][d], pairval[c][d]))
    need(len(seen) == 64, 'surjective alternating Gram smoke test')
    return count


# Each replacement affects one labeled production line only; the test oracles are unchanged.
REPL = [
    ('i * j', 'i + j'), ('a[i] * b[j]', 'a[j] * b[i]'), ('diag - off', 'diag + off'),
    ('2 * x', '3 * x'), ('-= d[j]', '+= d[j]'), ('-= d[i]', '+= d[i]'),
    ('1 - xi', '1 + xi'), ('** 2', '** 3'), ('bulk - cut', 'bulk + cut'),
    ('i - j', 'i + j'), ('i * j', 'i + j'), ('b[i] * h[j]', 'b[j] * h[i]'),
    ('euler(h, b, edges) -', 'euler(h, b, edges) +'), ('length - k', 'length + k'),
    ('else -1', 'else 1'), ('+ p ', '- p '), ('+ 1 ', '- 1 '),
    ('2 * n', '3 * n'), ('- p ', '+ p '), ('- 1 ', '+ 1 '), ('r - 1', 'r + 1'),
    (' - v[i][1]', ' + v[i][1]'), ('- b * e', '+ b * e'), (' - x[1]', ' + x[1]'),
    (' - x[3]', ' + x[3]'), ('first - second', 'first + second'), ('2 * 4', '3 * 4'),
    ('3 * k', '2 * k'), ('comb(4, 2)', 'comb(4, 1)'), ('+ 2 * 4', '+ 3 * 4'),
]


def mutate():
    raw = Path(__file__).read_bytes()
    lines = raw.decode('ascii').splitlines(True)
    flags = sys.flags
    args = ['-B'] * flags.dont_write_bytecode + ['-S'] * flags.no_site + ['-O'] * flags.optimize
    signature = '%d,%d,%d' % (flags.dont_write_bytecode, flags.no_site, flags.optimize)
    with tempfile.TemporaryDirectory() as folder:
        for index, (old, new) in enumerate(REPL, 1):
            tag = '# m%02d' % index
            hits = [i for i, line in enumerate(lines) if line.rstrip().endswith(tag)]
            need(len(hits) == 1, 'target marker')
            i = hits[0]
            need(lines[i].count(old) == 1, 'target operator')
            edited = lines[:]
            edited[i] = edited[i].replace(old, new)
            need(sum(x != y for x, y in zip(edited, lines)) == 1, 'line change')
            target = os.path.join(folder, 'mutant_%02d.py' % index)
            with open(target, 'wb') as stream:
                stream.write(''.join(edited).encode('ascii'))
            cmd = [sys.executable] + args + [target, '--physical', signature]
            run = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            need(run.returncode == 1 and not run.stderr and run.stdout.startswith(b'MATH_REJECT '),
                 'physical mutant %02d: %s' % (index, run.stdout.decode('ascii', 'replace').strip()))
    print('physical_single_line_math_mutants=%d clean_rejections=%d' % (len(REPL), len(REPL)))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    args = sys.argv[1:]
    if args == ['--mutate']:
        mutate()
        return 0
    if args:
        f = sys.flags
        mode = '%d,%d,%d' % (f.dont_write_bytecode, f.no_site, f.optimize)
        if args != ['--physical', mode]:
            return 3
    count = verify()
    print('wild_distinct_graphs=7 incidence_checks=%d slice_witnesses=21' % count)
    print('paired_stars: quotient=10 exact_minimum=12 threshold=11')
    print('four_column_binary_Gram: matrices=65536 alternating_outputs=64')
    return 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except ValueError as exc:
        print('MATH_REJECT', exc)
        sys.exit(1)
