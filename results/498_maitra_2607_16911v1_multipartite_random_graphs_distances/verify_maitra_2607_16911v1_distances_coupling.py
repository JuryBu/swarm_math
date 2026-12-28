"""Exact finite checks: graph fibres, transportation cuts, pairing paths and the core laws."""
import ast
import itertools
import math
import subprocess
import sys
import tempfile
from collections import deque
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def eq(x, y, why):
    if x != y:
        raise Failure(why)


def edges(n, b=None):
    if b is None:
        return tuple(itertools.combinations(range(n), 2))
    return tuple((i, j) for i in range(b) for j in range(b, n))


def degree(mask, ed, n):
    out = [0] * n
    for i, (a, b) in enumerate(ed):
        if mask & (1 << i):
            out[a] += 1  # M01
            out[b] += 1  # M02
    return tuple(out)


def fibre(d, ed):
    return tuple(x for x in range(1 << len(ed)) if degree(x, ed, len(d)) == d)


def sub(a, b):
    return a & b == a  # M03


def capacity(left, right):
    a, b = len(left), len(right)
    t = a + b + 1
    cap = [[0] * (t + 1) for _ in range(t + 1)]
    for i, x in enumerate(left, 1):
        cap[0][i] = b  # M04
        for j, y in enumerate(right, a + 1):
            if sub(x, y):
                cap[i][j] = a * b  # M05
    for j in range(a + 1, t):
        cap[j][t] = a  # M06
    return cap


def flow(cap):
    c = [r[:] for r in cap]
    s, t = 0, len(c) - 1
    ans = 0
    while True:
        prev = {s: s}
        q = deque([s])
        while q and t not in prev:
            v = q.popleft()
            for w, h in enumerate(c[v]):
                if h > 0 and w not in prev:
                    q.append(w)
                    prev[w] = v
        if t not in prev:
            return ans
        route = []
        w = t
        while w != s:
            v = prev[w]
            route.append((v, w))
            w = v
        inc = min(c[v][w] for v, w in route)
        for v, w in route:
            c[v][w] -= inc
            c[w][v] += inc  # M07
        ans += inc  # M08


def hall(left, right):
    a, b = len(left), len(right)
    deficit = 0
    for mask in range(1 << a):
        sel = [x for i, x in enumerate(left) if mask & (1 << i)]
        nbr = sum(any(sub(x, y) for x in sel) for y in right)
        deficit = max(deficit, b * len(sel) - a * nbr)  # M09
    return a * b - deficit  # M10


def opt(l, r):
    amount = flow(capacity(l, r))
    eq(amount, hall(l, r), "cut-duality")
    return Q(amount, len(l) * len(r))  # M11


def falling(m, h):
    return math.prod(range(m - h + 1, m + 1))  # M12


def oddpool(m, h):
    return math.prod(2 * (m - j) - 1 for j in range(h))  # M13


def paired(m):
    if not m:
        yield ()
    else:
        for j in range(1, len(m)):
            keep = m[1:j] + m[j + 1:]
            for r in paired(keep):
                yield ((m[0], m[j]),) + r


def cross_count(m, h):
    return sum(all(p[i] == i for i in range(h)) for p in itertools.permutations(range(m)))  # M14


def ordinary_count(m, h):
    req = set((2 * i, 2 * i + 1) for i in range(h))
    return sum(req.issubset(p) for p in paired(tuple(range(2 * m))))  # M15


def family(m, bip):
    if bip:
        return math.factorial(m - 1), math.factorial(m)  # M16
    return oddpool(m - 1, m - 1), oddpool(m, m)  # M17


def moment(d, e, same):
    return sum(a * (b - int(same)) for a, b in zip(d, e))  # M18


def matrix_rows(parts, types):
    k = len(parts)
    tab = {}
    for i, j, l in itertools.product(range(k), repeat=3):
        ds = [types[v][i] for v in parts[j]]
        es = [types[v][l] for v in parts[j]]
        num = moment(ds, es, i == l)  # M19
        tab[i, j, l] = Q(num, sum(ds)) if sum(ds) else Q(0)
    return tab


def mass(parts, types, i, j):
    return sum(types[v][j] for v in parts[i])  # M20


def word_weight(word, parts, types, tab):
    w = Q(mass(parts, types, word[0], word[1]))
    for i, j, l in zip(word, word[1:], word[2:]):
        w *= tab[i, j, l]  # M21
    return w


def vertex_sum(word, parts, types):
    # Exact sum AFTER dropping distinct vertex constraints; uses a different factorization.
    den = math.prod(mass(parts, types, a, b) for a, b in zip(word, word[1:]))
    if not den:
        return Q(0)
    total = 0
    for seq in itertools.product(*(parts[i] for i in word)):
        w = types[seq[0]][word[1]] * types[seq[-1]][word[-2]]  # M22
        for h in range(1, len(word) - 1):
            a, b = word[h - 1], word[h + 1]
            w *= types[seq[h]][a] * (types[seq[h]][b] - (a == b))  # M23
        total += w  # M24
    return Q(total, den)  # M25


def core(s):
    deg = tuple(2 ** (j + 1) for j in range(1, s + 1))  # M26
    wt = tuple(4 ** (s - j) for j in range(1, s + 1))  # M27
    return deg, wt


def core_nu(s):
    deg, wt = core(s)
    a = sum(w * d * (d - 1) for d, w in zip(deg, wt))  # M28
    b = sum(w * d for d, w in zip(deg, wt))  # M29
    return Q(a, b)  # M30


def nmeans(s):
    # Closed-form checks from geometric sums, independent of table loop.
    w = (4 ** s - 1) // 3  # M31
    first = 2 * (4 ** s - 2 ** s)  # M32
    second = 4 * s * 4 ** s  # M33
    return w, first, second


def block_size(n, s):
    w, _, _ = nmeans(s)
    b = n // ((1 << (3 * s)) * w)  # M34
    return b, b * w  # M35


def hit_count(r, same):
    return int(same) + sum(3 * 2 ** (t - 1) for t in range(1, r + 1) if (t % 2 == 0) == same)  # M36


def pair_paths(ed, mask, length):
    n = max(max(e) for e in ed) + 1
    adj = [[] for _ in range(n)]
    for h, (a, b) in enumerate(ed):
        if mask & (1 << h):
            adj[a].append(b)
            adj[b].append(a)
    def walk(v, seen, left):
        if not left:
            return 1
        return sum(walk(w, seen | {w}, left - 1) for w in adj[v] if w not in seen)  # M37
    return sum(walk(v, {v}, length) for v in range(n))  # M38


def delta(d, p):
    return tuple(b - a for a, b in zip(d, p))  # M39


def admissible_pair(d, p, ed):
    return bool(fibre(delta(d, p), ed))  # M40


def one_edge_opt(l, r, bit):
    left_ok = sum(not x & bit for x in l)
    right_ok = sum(bool(y & bit) for y in r)
    eq(left_ok, right_ok, "addition-bijection")
    return Q(left_ok, max(len(l), len(r)))  # M41


def check_transport():
    eq(degree(1, ((0, 1),), 2), (1, 1), "incidence")
    eq((sub(1, 3), sub(1, 2)), (True, False), "order")
    c = capacity((1, 2), (1, 3, 5))
    eq((c[0][1], c[1][3], c[3][-1]), (3, 6, 2), "capacities")
    # This augmenting-path order needs a backward edge to reach flow two.
    c = [[0] * 6 for _ in range(6)]
    for a, b in ((0, 1), (0, 2), (1, 3), (1, 4), (2, 3), (3, 5), (4, 5)):
        c[a][b] = 1
    eq(flow(c), 2, "residual-backedge")
    d, p = (1, 1, 0), (1, 1, 2)
    ed = edges(3)
    eq(delta(d, p), (0, 0, 2), "difference")
    eq((admissible_pair(d, p, ed), opt(fibre(d, ed), fibre(p, ed))), (False, 0), "graphic-zero")
    d, p = (1, 0, 1, 0), (1, 2, 1, 2)
    ed = edges(4, 2)
    eq((admissible_pair(d, p, ed), opt(fibre(d, ed), fibre(p, ed))), (False, 0), "bip-zero")
    d, p = (0, 1, 0, 1), (1, 1, 1, 1)
    ed = edges(4)
    eq((admissible_pair(d, p, ed), opt(fibre(d, ed), fibre(p, ed))), (True, Q(1, 3)), "graphic-third")
    eq(opt(fibre((1, 0, 1, 0), edges(4, 2)), fibre(p, edges(4, 2))), Q(1, 2), "bip-half")
    six = edges(6)
    low, up = fibre((4, 0, 2, 2, 2, 2), six), fibre((5, 1, 2, 2, 2, 2), six)
    eq((len(low), len(up), opt(low, up)), (3, 3, 1), "three-shared-matchings")
    for ed in (edges(4, 2), edges(4)):
        fib = {}
        for x in range(1 << len(ed)):
            fib.setdefault(degree(x, ed, 4), []).append(x)
        for d, l in fib.items():
            for i, (a, b) in enumerate(ed):
                p = tuple(y + int(j in (a, b)) for j, y in enumerate(d))
                if p in fib:
                    eq(opt(l, fib[p]), one_edge_opt(l, fib[p], 1 << i), "one-edge")


def check_pool():
    for m in range(1, 7):
        for h in range(m + 1):
            f = falling(m, h)
            eq(f * math.factorial(m - h), math.factorial(m), "cross-product")
            eq(f * cross_count(m, h), math.factorial(m), "permutations")
            eq(3 ** h * f >= m ** h, True, "depleted-bip")
            g = oddpool(m, h)
            eq(6 ** h * g >= (2 * m) ** h, True, "depleted-ordinary")
            if m <= 5:
                eq(g * ordinary_count(m, h), math.factorial(2 * m) // (2 ** m * math.factorial(m)), "pairs")
    for m in range(2, 41):
        a, b = family(m, True)
        eq((a, b, Q(a, b)), (math.factorial(m - 1), math.factorial(m), Q(1, m)), "bi-family")
        a, b = family(m, False)
        eq((a, b), (math.prod(range(1, 2 * m - 2, 2)), math.prod(range(1, 2 * m, 2))), "simple-family")


def check_paths():
    parts = ((0, 1, 2), (3, 4))
    types = ((2, 1), (1, 2), (1, 0), (2, 1), (1, 1))
    tab = matrix_rows(parts, types)
    eq(moment([3, 1], [2, 5], False), 11, "mixed")
    eq(moment([3, 1], [3, 1], True), 6, "falling-second")
    eq(mass(parts, types, 0, 0), 4, "first-stub")
    eq((tab[1, 0, 1], tab[1, 0, 0]), (Q(2, 3), Q(4, 3)), "row")
    c = max(Q(sum(types[v][j] ** 2 for v in parts[i]), mass(parts, types, i, j))
            for i, j in itertools.product(range(2), repeat=2))
    all_ed = edges(5)
    br = []
    for x in range(1 << len(all_ed)):
        vals = [[0, 0] for _ in range(5)]
        for j, (a, b) in enumerate(all_ed):
            if x & (1 << j):
                vals[a][int(b >= 3)] += 1
                vals[b][int(a >= 3)] += 1
        if tuple(map(tuple, vals)) == types:
            br.append(x)
    eq(len(br), 1, "simple-fibre-example")
    ed = ((0, 1), (1, 2), (2, 3))
    eq([pair_paths(ed, 7, t) for t in (1, 2, 3, 4)], [6, 4, 2, 0], "four-path")
    for t in range(1, 5):
        total = Q(0)
        for w in itertools.product(range(2), repeat=t + 1):
            u = word_weight(w, parts, types, tab)
            eq(u, vertex_sum(w, parts, types), "transfer")
            first = mass(parts, types, w[0], w[1])
            last = mass(parts, types, w[-2], w[-1])
            eq(u ** 2 <= first * last * c ** (2 * (t - 1)), True, "telescope")
            total += u
        # Conditioning has cost: 3 intra-pairings, 6 cross matchings, one other pairing.
        # All simple realisations have product of factorials multiplicity eight.
        simple = Q(8 * len(br), 18)
        avg = Q(sum(pair_paths(all_ed, x, t) for x in br), len(br))
        eq(simple * avg <= 6 ** t * total, True, "simple-transfer")
    return len(br)


def check_core():
    for s in range(1, 23):
        d, w = core(s)
        z, a, b = nmeans(s)
        eq(d[-1], 2 << s, "degree-support")
        eq(w[0], 1 << (2 * s - 2), "weight-support")
        eq((sum(w), sum(i * j for i, j in zip(d, w)), sum(i * i * j for i, j in zip(d, w))),
           (z, a, b), "raw-core-moments")
        eq(core_nu(s), Q(b - a, a), "excess")
        eq(core_nu(s) > 2 * s - 1, True, "divergent")
        n = (2 ** (s * s + 100 * s)) + z
        size, m = block_size(n, s)
        eq((n >> (3 * s)) - m in range(z), True, "rounding")
        eq(size * z, m, "multiplicity")
        eq(size > max(d), True, "circulants")
        eq(Q(m * b, n * z) <= Q(4 * (2 ** (2 * s)), 2 ** (3 * s)), True, "diluted-moment")
    eq((hit_count(0, True), hit_count(0, False)), (1, 0), "root-type")
    eq((hit_count(4, True), hit_count(4, False)), (31, 15), "bip-tree")


def main_checks():
    check_transport()
    check_pool()
    check_paths()
    check_core()


CHANGES = (
    ('+= 1', '+= 2'), ('+= 1', '+= 2'), ('== a', '== b'), ('= b', '= a'), ('a * b', 'a + b'),
    ('= a', '= b'), ('+= inc', '+= 0'), ('+= inc', '+= 2 * inc'), (' - a *', ' + a *'),
    ('- deficit', '+ deficit'), ('len(l) * len(r)', 'len(l) + len(r)'), ('m - h + 1', 'm - h + 2'),
    ('- 1 for', '+ 1 for'), ('p[i] == i', 'p[i] != i'), ('issubset(p)', 'isdisjoint(p)'),
    ('factorial(m - 1)', 'factorial(m)'), ('oddpool(m - 1, m - 1)', 'oddpool(m, m - 1)'),
    ('- int(same)', '+ int(same)'), ('i == l', 'i != l'), ('[j] for', '[i] for'), ('w *=', 'w +='),
    ('* types[seq[-1]]', '+ types[seq[-1]]'), ('- (a == b)', '+ (a == b)'), ('+= w', '+= 2 * w'),
    ('total, den', 'total, den + 1'), ('j + 1', 'j + 2'), ('s - j', 's - j + 1'),
    ('d - 1', 'd + 1'), ('w * d', 'w + d'), ('Q(a, b)', 'Q(b, a)'), ('4 ** s - 1', '4 ** s + 2'),
    ('4 ** s -', '4 ** s +'), ('4 * s *', '3 * s *'), ('3 * s', '2 * s'), ('b * w', 'b * w + 1'),
    ('int(same)', 'int(not same)'), ('if w not in seen', 'if w in seen'), ('range(n)', 'range(1, n)'),
    ('b - a', 'a - b'), ('return bool', 'return not bool'), ('max(len(l)', 'min(len(l)'),
)


def execute():
    source = Path(__file__).read_bytes()
    data = source.decode('ascii')
    eq(b'\r' not in source and source.endswith(b'\n'), True, "source-lines")
    eq(max(map(len, data.splitlines())) <= 115, True, "line-width")
    syntax = ast.parse(data)
    bad = (ast.Div, ast.Assert)
    eq(any(isinstance(n, bad) for n in ast.walk(syntax)), False, "syntax")
    eq(any(isinstance(n, ast.Constant) and type(n.value).__name__ == 'float' for n in ast.walk(syntax)),
       False, "constants")
    main_checks()
    if sys.argv[1:] == ['--kernel']:
        return
    eq(len(CHANGES) >= 40, True, "mutation-count")
    lines = data.splitlines(True)
    altered = set()
    with tempfile.TemporaryDirectory() as td:
        for i, (a, b) in enumerate(CHANGES, 1):
            marker = '# M%02d' % i
            loc = [j for j, line in enumerate(lines) if line.rstrip().endswith(marker)]
            eq(len(loc), 1, "unique-locus")
            j = loc[0]
            eq(lines[j].count(a), 1, "unique-token-" + str(i))
            patch = lines[:]
            patch[j] = patch[j].replace(a, b)
            test = Path(td).joinpath('mutant_%02d.py' % i)
            test.write_bytes(''.join(patch).encode('ascii'))
            eq(test.read_bytes().splitlines()[j] != source.splitlines()[j], True, "disk")
            altered.add(j)
            for flags in (['-B', '-S'], ['-B', '-S', '-O']):
                p = subprocess.run([sys.executable] + flags + [str(test), '--kernel'], capture_output=True)
                eq((p.returncode, p.stderr, p.stdout.startswith(b'FAIL ')), (3, b'', True), "mutant-" + str(i))
    eq(len(altered), len(CHANGES), "independent-lines")
    print("OK transport=maxflow/mincut; graphic=0,1/3; bipartite=0,1/2; matching families m=2..40")
    print("OK full-depletion pools; typed transfer rows and independent vertex sums; core stages s=1..22")
    print("OK physical single-line mutants=41; killed=41/41 in each mode; distinct loci=41")


if __name__ == '__main__':
    try:
        execute()
    except Failure as exc:
        print('FAIL ' + str(exc))
        sys.exit(3)
