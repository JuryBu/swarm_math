"""Clean-room audit. Run python3 -B -S FILE, optionally with -O before FILE."""
import ast
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path
import subprocess
import sys
import tempfile


class Disproof(Exception):
    pass


def check(truth, tag):
    if not truth:
        raise Disproof(tag)


def mm(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h


I = (1, 0, 0, 1)
U = (1, 1, 0, 1)
K = (0, 30, 1, 4)


def neg(x):
    return tuple(-t % 31 for t in x)


def canon(x):
    z = tuple(t % 31 for t in x)
    return min(z, neg(z))


def prod(x, y):
    return canon(mm(x, y))


def adj(x):
    a, b, c, d = x
    return d, -b, -c, a


def cc(x, y):
    return canon(mm(mm(x, y), adj(x)))


def subgroup(x):
    lst = [I]
    n = x
    while n != I:
        check(len(lst) <= 31, 'cyclic closure')
        lst.append(n)
        n = prod(n, x)
    return frozenset(lst)


def local():
    sl = {(a, b, c, d) for a, b, c, d in product(range(31), repeat=4) if (a * d - b * c) % 31 == 1}
    group = sorted({canon(x) for x in sl})
    check(len(sl) == 29760 and len(group) == 14880, 'group order')
    check(all(mm(x, adj(x))[0] % 31 == 1 for x in group), 'det inverse')
    sq = {i * i % 31 for i in range(31)}
    check(30 not in sq and len(sq) == 16, 'nonsquare')
    normminus = [(a, b) for a, b in product(range(31), repeat=2) if (a * a + b * b) % 31 == 30]
    check(len(normminus) == 32, 'norm fiber')
    coords = {canon((a, -b, b, a)) for a, b in product(range(31), repeat=2) if (a * a + b * b) % 31 == 1}
    coset = {canon((a, b, b, -a)) for a, b in normminus}
    check(len(coords) == len(coset) == 16 and coords.isdisjoint(coset), 'dihedral cosets')
    rotor = next(x for x in coords if len(subgroup(x)) == 16)
    check(all(prod(z, z) == I and cc(z, rotor) == canon(adj(rotor)) for z in coset), 'dihedral inversion')
    orders = {x: len(subgroup(x)) for x in group}
    hist = dict(Counter(orders.values()))
    check(hist == {1: 1, 2: 465, 3: 992, 4: 930, 5: 1984, 8: 1860, 15: 3968, 16: 3720, 31: 960}, 'spectrum')
    check(orders[canon(U)] == 31 and orders[canon(K)] == 16, 'matrix orders')
    powers = [tuple(n % 31 for n in K)]
    for _ in range(4):
        powers.append(tuple(t % 31 for t in mm(powers[-1], powers[-1])))
    check(powers[-1] == (30, 0, 0, 30) and canon(powers[-2]) != I, 'SL signs')
    invs = [x for x in group if orders[x] == 2]
    elementary = {p: {subgroup(x) for x in group if orders[x] == p} for p in (2, 3, 5, 31)}
    fours = set()
    for a, b in combinations(invs, 2):
        w = prod(a, b)
        if orders[w] == 2:
            fours.add(frozenset([I, a, b, w]))
    elementary[4] = fours
    check(len(fours) == 1240, 'four-groups')
    summary = []
    for p, expected in ((2, [32]), (3, [30]), (4, [24, 24]), (5, [30]), (31, [465])):
        todo = set(elementary[p])
        sizes = []
        while todo:
            A = min(tuple(sorted(s)) for s in todo)
            base = list(t for t in A if t != I)
            gens = base[:2] if p == 4 else base[:1]
            orb = set()
            norm = []
            central = []
            for h in group:
                img = [cc(h, y) for y in gens]
                if p == 4:
                    conjA = frozenset([I, img[0], img[1], prod(*img)])
                else:
                    conjA = subgroup(img[0])
                orb.add(conjA)
                if conjA == frozenset(A):
                    norm.append(h)
                    if img == gens:
                        central.append(h)
            check(orb <= todo and len(orb) * len(norm) == len(group), 'orbit stabilizer')
            todo.difference_update(orb)
            sizes.append(len(norm))
            bits = set(orders[x] for x in norm)
            if 16 in bits:
                check(p == 2 and bits <= {1, 2, 4, 8, 16}, 'order-16 obstruction')
            if 31 in bits:
                check(p == 31 and {x for x in norm if orders[x] == 31} == set(A) - {I}, 'unipotent subgroup')
            if p in (3, 5):
                rot = next(x for x in norm if orders[x] == 15)
                rotors = subgroup(rot)
                mirrors = set(norm) - rotors
                good = all(orders[h] == 2 and cc(h, rot) == canon(adj(rot)) for h in mirrors)
                check(len(mirrors) == 15 and good, 'split dihedral')
            if p == 4:
                triples = sorted({tuple(sorted(subgroup(x))) for x in norm if orders[x] == 3})
                action = {tuple(triples.index(tuple(sorted(cc(h, y) for y in C))) for C in triples) for h in norm}
                check(len(triples) == 4 and len(action) == 24, 'S4 on Sylow triplets')
                check(set(central) == set(A), 'rank bound')
        check(sorted(sizes) == expected, 'normalizer classes')
        summary.append((p, len(elementary[p]), sizes))
    print('PSL orders:', sorted(hist.items()), 'SL k^(1,2,4,8,16):', powers)
    print('Elementary order / number / orbit normalizers:', summary)


def comp(a, b):
    return tuple(a[i] for i in b)


def pi(a):
    return tuple(a.index(i) for i in range(len(a)))


def conj(a, b):
    return comp(comp(a, b), pi(a))


def wm(g, h):
    a, s = g
    b, r = h
    z = pi(s)
    return tuple(prod(v, b[z[j]]) for j, v in enumerate(a)), comp(s, r)


def wi(g):
    a, s = g
    return tuple(canon(adj(a[i])) for i in s), pi(s)


def wreath():
    for p in (5, 7):
        ids = tuple(range(p))
        t = tuple(-j % p for j in ids)
        a = tuple(canon(U) if j == 0 else canon(K) if j <= p // 2 else I for j in ids)
        x = a, t
        xx = wm(x, x)
        check(xx == ((prod(U, U),) + (canon(K),) * (p - 1), ids), 'square labels')
        top = [tuple((sign * j + shift) % p for j in ids) for sign, shift in product((-1, 1), ids)]
        f = set()
        n = 0
        # Identity and one-site generators; also a nonsymmetric multilabel base.
        words = [(I,) * p]
        for i, v in product(ids, (U, K)):
            words.append(tuple(canon(v) if j == i else I for j in ids))
        words.append(tuple(canon((1, j + 2, 0, 1)) if j % 2 else canon(K) for j in ids))
        for b, s in product(words, top):
            g = b, s
            y = wm(wm(g, x), wi(g))
            by, sy = y
            check(wm(g, wi(g)) == ((I,) * p, ids), 'wreath inverse')
            z, sz = wm(y, y)
            check((z, sz) == wm(wm(g, xx), wi(g)), 'wreath conjugation')
            i = s[0]
            check(all((sy[j] == j) == (j == i) for j in ids), 'reflection fixed')
            check(len(subgroup(by[i])) == 31, 'fixed label')
            check([len(subgroup(z[j])) for j in ids] == [31 if j == i else 16 for j in ids], 'orders moved')
            f.add(sy)
            n += 1
        check(len(f) == p, 'top surjectivity')
        print('Wreath p / conjugator tests:', p, n)


def pc():
    s = tuple(permutations(range(4)))
    g = (1, 2, 3, 0)
    P = sorted({conj(a, g) for a in s})
    return s, g, P


def table(P):
    return [[P.index(conj(a, b)) for b in P] for a in P]


def partitions(n, pre=(0,)):
    if len(pre) == n:
        yield pre
    else:
        for c in range(max(pre) + 2):
            yield from partitions(n, pre + (c,))


def quotient(T):
    n = len(T)
    good = []
    pp = list(partitions(n))
    for lab in pp:
        induced = {}
        for a, b in product(range(n), repeat=2):
            u = lab[a], lab[b]
            v = lab[T[a][b]]
            if induced.setdefault(u, v) != v:
                break
        else:
            good.append(lab)
    return len(pp), good


def quandle():
    s, g, P = pc()
    sw = (1, 0, 2, 3)
    trans = sorted({conj(a, sw) for a in s})
    for li in (P, trans):
        T = table(li)
        m, good = quotient(T)
        check(m == 203 and sorted(max(q) + 1 for q in good) == [1, 3, 6], 'congruence census')
        fold = next(q for q in good if max(q) == 2)
        check(all(fold[T[a][b]] == (2 * fold[a] - fold[b]) % 3 for a, b in product(range(6), repeat=2)),
              'fold operation')
        check(len(set(map(tuple, T))) == 6, 'faithful')
        if li == P:
            check(all(fold[j] == fold[P.index(pi(a))] for j, a in enumerate(P)), 'inverse fold')
        print('Congruences, sizes 1/3/6:', fold)


def transport():
    s, g, P = pc()
    T = table(P)
    sect = [min(a for a in s if conj(a, g) == b) for b in P]
    e = tuple(range(4))
    gps = [e, g, comp(g, g), pi(g)]
    Q = [[gps.index(comp(pi(sect[T[a][b]]), comp(P[a], sect[b]))) for b in range(6)] for a in range(6)]
    for a, b, d in product(range(6), repeat=3):
        check((Q[a][T[b][d]] + Q[b][d] - Q[T[a][b]][T[a][d]] - Q[a][d]) % 4 == 0, 'transport identity')
    check(all(Q[a][a] == 1 and Q[a][P.index(pi(P[a]))] == 3 for a in range(6)), 'inverse loop')
    x, y, z = P.index(g), P.index(pi(g)), P.index((1, 3, 0, 2))
    check((Q[x][z], Q[y][z]) == (2, 3), 'sign sections')
    seen = set()
    h = Counter()
    trace = {}
    for a, b in product(range(6), repeat=2):
        if (a, b) in seen:
            continue
        now = a, b
        L = n = 0
        while now not in seen:
            seen.add(now)
            j, k = now
            n += Q[j][k]
            L += 1
            now = T[j][k], j
        check(now == (a, b), 'Hurwitz permutation')
        h[L, n % 4] += 1
    check(h == {(1, 1): 6, (2, 2): 3, (3, 1): 8}, 'weighted cycles')
    for m, constant in ((1, False), (3, False), (3, True)):
        v = [0] * 4
        for (L, j), cnt in h.items():
            if m % L == 0:
                idx = m if constant else j * (m // L)
                v[idx % 4] += L * cnt
        trace[m, constant] = v[0] - v[2], v[1] - v[3]
    check(list(trace.values()) == [(0, 6), (0, 18), (0, -30)], 'similarity traces')
    print('Hurwitz (period,weight exponent) counts:', sorted(h.items()), 'traces:', list(trace.values()))


def invword(w):
    return tuple(-i for i in reversed(w))


def reducefree(w, cyclic=True):
    stack = []
    for i in w:
        if not i:
            continue
        if stack and stack[-1] == -i:
            stack.pop()
        else:
            stack.append(i)
    while cyclic and len(stack) >= 2 and stack[-1] == -stack[0]:
        stack = stack[1:-1]
    return tuple(stack)


def presentation(T, loop):
    n = len(T)
    pairs = list(product(range(n), repeat=2))
    reached = {0}
    omit = {(i, i) for i in reached}
    while len(reached) != n:
        a, b = next((a, b) for a, b in pairs if b in reached and T[a][b] not in reached)
        omit.add((a, b))
        reached.add(T[a][b])
    omit.update((i, i) for i in reached)
    ids = {p: i for i, p in enumerate((p for p in pairs if p not in omit), 1)}
    gen = lambda a, b: ids.get((a, b), 0)
    words = [(gen(a, T[b][d]), gen(b, d), -gen(a, d), -gen(T[a][b], T[a][d]))
             for a, b, d in product(range(n), repeat=3)]
    if loop:
        words.append((next(ids[a, b] for a, b in pairs if a != b and T[a][b] == b),))
    return ids, words


def abelian(words, N):
    rows = [[w.count(j) - w.count(-j) for j in range(1, N + 1)] for w in words]
    for piv in range(N + 1):
        entry = next(((i, j) for i, row in enumerate(rows) for j, x in enumerate(row) if abs(x) == 1), None)
        if entry is None:
            return piv, {tuple(row) for row in rows if any(row)}
        i, k = entry
        p = rows.pop(i)
        rows = [[z - row[k] * p[k] * t for j, (z, t) in enumerate(zip(row, p)) if j != k] for row in rows]
    raise Disproof('unit elimination')


def solution(left, x, right):
    return invword(left) + invword(right) if x > 0 else right + left


def eliminate(words, N):
    history = []
    live = set(range(1, N + 1))
    words = list(map(reducefree, words))
    while True:
        chosen = next(((w, j, x) for w in words for j, x in enumerate(w) if w.count(x) + w.count(-x) == 1), None)
        if chosen is None:
            break
        w, j, x = chosen
        left, right = w[:j], w[j + 1:]
        sol = solution(left, x, right)
        v = abs(x)
        history.append((v, sol))
        live.remove(v)
        words = [reducefree(t for y in z for t in (sol if y == v else invword(sol) if y == -v else (y,)))
                 for z in words]
    return history, live, Counter(w for w in words if w)


def runpresent(T, loop, key):
    ids, words = presentation(T, loop)
    N = len(ids)
    h, live, rels = eliminate(words, N)
    piv, resid = abelian(words, N)
    check((N, len(h), piv) == {'R': (4, 4, 4), 'P': (25, 24, 24), 'L': (25, 25, 25)}[key], 'pivot counts')
    if key == 'P':
        check(live == {16} and dict(rels) == {(16,) * 4: 12, (-16,) * 4: 12}, 'residual words')
        check({abs(x[0]) for x in resid} == {4}, 'Smith residual')
    else:
        check(not live and not rels and not resid, 'trivial residues')
    print('Presentation:', key, 'gens', N, 'eliminated', len(h), 'residue', sorted(rels.items()))
    return ids, h, live, words


def ties():
    left, right = (2, 3), (-4, 5, -6)
    for x in (1, -1):
        sol = solution(left, x, right)
        val = sol if x > 0 else invword(sol)
        check(not reducefree(left + val + right, False), 'oriented free word')
    R = [[(2 * x - y) % 3 for y in range(3)] for x in range(3)]
    T = table(pc()[2])
    runpresent(R, False, 'R')
    runpresent(T, False, 'P')
    runpresent(T, True, 'L')


def matrices():
    T = table(pc()[2])
    ids, hist, live, orig = runpresent(T, False, 'P')
    vals = {v: 1 for v in live}
    signed = lambda x: vals[abs(x)] if x > 0 else -vals[abs(x)] if x < 0 else 0
    for v, word in reversed(hist):
        vals[v] = sum(signed(x) for x in word) % 4
    check(all(sum(signed(x) for x in w) % 4 == 0 for w in orig), 'lift original relators')
    B = (0, -1, 1, 0)
    D = (1, -1, 1, 1)
    B2 = mm(B, B)
    B3 = mm(B2, B)
    check(mm(B3, B) == I and B2 != I and mm(D, B) == mm(B, D), 'commuting pair of exact order')
    ker = [I, B, B2, B3]
    H = [(1, t, 0, 1) for t in range(6)]
    Q = {}
    RR = {}
    DD = [mm(mm(h, D), adj(h)) for h in H]
    for a, b in product(range(6), repeat=2):
        e = vals.get(ids.get((a, b)), 0)
        k = T[a][b]
        Q[a, b] = mm(mm(H[k], mm(ker[e], D)), adj(H[b]))
        RR[a, b] = mm(mm(H[k], ker[e]), adj(H[b]))
        check(Q[a, b] == mm(RR[a, b], DD[b]), 'right normalization')
    uniq = set(Q.values())
    check(any(mm(j, k) != mm(k, j) for j, k in product(uniq, repeat=2)), 'genuine noncommuting labels')
    for a, b, d in product(range(6), repeat=3):
        check(mm(Q[a, T[b][d]], Q[b, d]) == mm(Q[T[a][b], T[a][d]], Q[a, d]), 'matrix identity')
        check(mm(RR[a, T[b][d]], RR[b, d]) == mm(RR[T[a][b], T[a][d]], RR[a, d]), 'normalized identity')
    ix = [(a, b) for a, b in ids if a != b and T[a][b] == b]
    check(all(vals[ids[a, b]] in (1, 3) and Q[a, b] != Q[b, b] for a, b in ix), 'primitive holonomy')
    print('Matrix labels (distinct) / inverse-loop exponents:', len(uniq), [vals[ids[p]] for p in ix])


# MUTATIONS: (targeted suite, unique original line fragment, single replacement, expected mathematical failure).
MUT = [
    ('local', 'if (a * d - b * c) % 31 == 1}', 'if (a * d - b * c) % 31 == 0}', 'group order'),
    ('local', 'return min(z, neg(z))', 'return z', 'group order'),
    ('local', 'sq = {i * i', 'sq = {i + i', 'nonsquare'),
    ('local', 'if (a * a + b * b) % 31 == 30', 'if (a * a + b * b) % 31 == 0', 'norm fiber'),
    ('local', 'coset = {canon((a, b, b, -a))', 'coset = {canon((a, -b, b, a))', 'dihedral inversion'),
    ('local', 'U = (1, 1, 0, 1)', 'U = (1, 0, 0, 1)', 'matrix orders'),
    ('local', 'K = (0, 30, 1, 4)', 'K = (0, 30, 1, 0)', 'matrix orders'),
    ('local', 'if orders[w] == 2:', 'if orders[w] == 1:', 'four-groups'),
    ('wreath', 'b[z[j]]', 'b[j]', 'square labels'),
    ('wreath', 'j <= p // 2', 'j < p // 2', 'square labels'),
    ('wreath', 't = tuple(-j % p', 't = tuple(j % p', 'square labels'),
    ('wreath', 'if j == 0 else canon(K)', 'if j == 1 else canon(K)', 'square labels'),
    ('wreath', 'for i in s), pi(s)', 'for i in range(len(s))), pi(s)', 'wreath inverse'),
    ('wreath', 'i = s[0]', 'i = s[1]', 'reflection fixed'),
    ('quandle', 'range(max(pre) + 2)', 'range(max(pre) + 1)', 'congruence census'),
    ('quandle', 'u = lab[a], lab[b]', 'u = lab[a], lab[a]', 'congruence census'),
    ('quandle', 'v = lab[T[a][b]]', 'v = lab[b]', 'congruence census'),
    ('transport', 'gps = [e, g, comp(g, g), pi(g)]', 'gps = [e, pi(g), comp(g, g), g]', 'inverse loop'),
    ('transport', 'gps = [e, g, comp(g, g), pi(g)]', 'gps = [e, g, pi(g), comp(g, g)]', 'transport identity'),
    ('transport', 'sect = [min(a', 'sect = [max(a', 'sign sections'),
    ('transport', 'n += Q[j][k]', 'n += Q[k][j]', 'weighted cycles'),
    ('transport', 'now = T[j][k], j', 'now = k, j', 'weighted cycles'),
    ('transport', 'if m % L == 0:', 'if L == 1:', 'similarity traces'),
    ('transport', 'idx = m if constant else', 'idx = 1 if constant else', 'similarity traces'),
    ('transport', 'v[idx % 4] += L * cnt', 'v[idx % 4] += cnt', 'similarity traces'),
    ('ties', 'if b in reached and T[a][b] not in reached', 'if a in reached and T[a][b] not in reached',
     'pivot counts'),
    ('ties', 'gen(b, d), -gen(a, d)', 'gen(b, d), gen(a, d)', 'residual words'),
    ('ties', 'gen(b, d), -gen(a, d)', '-gen(b, d), -gen(a, d)', 'residual words'),
    ('ties', 'and T[a][b] == b),))', 'and T[a][b] == b),) * 2)', 'pivot counts'),
    ('ties', 'return invword(left) + invword(right) if', 'return invword(right) + invword(left) if',
     'oriented free word'),
    ('ties', 'if x > 0 else right + left', 'if x > 0 else left + right', 'oriented free word'),
    ('ties', 'w.count(j) - w.count(-j)', 'w.count(j) + w.count(-j)', 'Smith residual'),
    ('matrices', 'B = (0, -1, 1, 0)', 'B = (0, 1, 1, 0)', 'commuting pair of exact order'),
    ('matrices', 'D = (1, -1, 1, 1)', 'D = (1, 1, 0, 1)', 'commuting pair of exact order'),
    ('matrices', 'H = [(1, t, 0, 1)', 'H = [(1, 0, 0, 1)', 'genuine noncommuting labels'),
    ('matrices', 'mm(H[k], mm(ker[e], D))', 'mm(H[b], mm(ker[e], D))', 'right normalization'),
    ('matrices', '[mm(mm(h, D), adj(h))', '[mm(mm(adj(h), D), h)', 'right normalization'),
    ('matrices', 'vals = {v: 1 for v in live}', 'vals = {v: 2 for v in live}', 'primitive holonomy'),
]


def hygiene(raw):
    check(raw.isascii() and b'\r' not in raw and raw.endswith(b'\n'), 'ASCII LF')
    check(not raw.startswith(b'#!') and max(map(len, raw.splitlines())) <= 115, 'source shape')
    for n in ast.walk(ast.parse(raw)):
        check(not isinstance(n, (ast.Div, ast.Assert)), 'AST operators')
        if isinstance(n, ast.Constant):
            check(not isinstance(n.value, (float, complex)), 'exact constants')
        if isinstance(n, ast.Attribute):
            check(n.attr != 'bit' + '_count', 'portable methods')


def suites():
    return {f.__name__: f for f in (local, wreath, quandle, transport, ties, matrices)}


def mutation_run():
    raw = Path(__file__).read_bytes()
    hygiene(raw)
    prefix, tail = raw.decode('ascii').split('# MUTATIONS:', 1)
    flags = ['-B'] * sys.flags.dont_write_bytecode + ['-S'] * sys.flags.no_site + ['-O'] * sys.flags.optimize
    mode = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    with tempfile.TemporaryDirectory() as td:
        for i, (suite, a, b, expected) in enumerate(MUT, 1):
            lines = prefix.splitlines(keepends=True)
            hits = [j for j, s in enumerate(lines) if a in s]
            check(len(hits) == 1, 'mutation has unique site: %d' % i)
            j = hits[0]
            lines[j] = lines[j].replace(a, b, 1)
            file = Path(td).joinpath('mutant_%02d.py' % i)
            changed = ''.join(lines) + '# MUTATIONS:' + tail
            check(sum(x != y for x, y in zip(raw.splitlines(), changed.encode('ascii').splitlines())) == 1,
                  'one physical line')
            file.write_bytes(changed.encode('ascii'))
            cp = subprocess.run([sys.executable] + flags + [str(file), '--one', suite, repr(mode)],
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=180)
            wanted = ('MATH:' + expected + '\n').encode('ascii')
            if cp.returncode != 23 or cp.stderr != wanted:
                raise RuntimeError('mutant %d expected %s; %s %r' % (i, expected, cp.returncode, cp.stderr[-500:]))
    print('Killed %d/%d physical single-line mutants by designated mathematical checks.' % (len(MUT), len(MUT)))


def main():
    for f in (sys.stdout, sys.stderr):
        f.reconfigure(encoding='utf-8', newline='\n')
    if sys.argv[1:2] == ['--one']:
        if sys.argv[3] != repr((sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)):
            raise RuntimeError('mode not inherited')
        try:
            suites()[sys.argv[2]]()
        except Disproof as fail:
            print('MATH:' + str(fail), file=sys.stderr)
            return 23
    else:
        for f in suites().values():
            f()
        mutation_run()
    return 0


if __name__ == '__main__':
    sys.exit(main())
