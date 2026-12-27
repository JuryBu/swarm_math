"""Independent combinatorial referee checks. Python >=3.9; no external data files or packages."""
import ast
import itertools as it
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path


def need(test, name):
    if not test:
        raise ValueError(name)


def edge(x, y):
    return (x, y) if x < y else (y, x)


def walk(c):
    return [(c[i - 1], c[i]) for i in range(len(c))]


def canon(c):
    c = tuple(c)
    return min(s[i:] + s[:i] for s in [c, c[::-1]] for i in range(len(c)))


def chunks(es, nodes):
    nbr = {x: set() for x in nodes}
    for x, y in es:
        nbr[x].add(y)
        nbr[y].add(x)
    todo = set(nbr)
    parts = []
    while todo:
        current = {next(iter(todo))}
        front = list(current)
        while front:
            for y in nbr[front.pop()] - current:
                current.add(y)
                front.append(y)
        parts.append(current)
        todo -= current
    return parts


def cyclic(n):
    return [[(i + j) % n for j in range(n)] for i in range(n)]


def table(n, mul):
    return [[mul(x, y) for y in range(n)] for x in range(n)]


def factor(name):
    if name.isdecimal():
        return cyclic(int(name))
    if name in ('D8', 'Q8', 'M27'):
        n, m, a, t = {'D8': (4, 2, 3, 0), 'Q8': (4, 2, 3, 2), 'M27': (9, 3, 4, 0)}[name]
        # Normal forms x^i y^j; yxy^-1=x^a, y^m=x^t.
        def mul(x, y):
            i, j = divmod(x, m)
            k, h = divmod(y, m)
            f, b = divmod(j + h, m)
            return m * ((i + pow(a, j, n) * k + t * f) % n) + b
        return table(n * m, mul)
    need(name == 'H3', 'factor')
    def heis(x, y):
        a, b, c = x // 9, x // 3 % 3, x % 3
        d, e, f = y // 9, y // 3 % 3, y % 3
        return 9 * ((a + d) % 3) + 3 * ((b + e) % 3) + (c + f + a * e) % 3
    return table(27, heis)


def group(key):
    g = [[0]]
    for k in key.split('x'):
        h = factor(k)
        n = len(h)
        g = table(len(g) * n, lambda x, y: g[x // n][y // n] * n + h[x % n][y % n])
    return g


def graph(g):
    n = len(g)
    full = set(range(n))
    need(all(set(row) == full and row[0] == i and g[0][i] == i for i, row in enumerate(g)), 'group')
    powers = []
    for i in range(n):
        h = {0}
        x = i
        while x not in h:
            h.add(x)
            x = g[x][i]
        need(x == 0, 'cycle')
        powers.append(frozenset(h))
    es = {(x, y) for x, y in it.combinations(range(n), 2)
          if x not in powers[y] and y not in powers[x] and len(powers[x] & powers[y]) > 1}
    verts = sorted({i for e in es for i in e})
    return verts, es, powers


def relabel(es, labels):
    d = {a: i for i, a in enumerate(labels)}
    need(len(labels) == len(d) and set(d) == {i for p in es for i in p}, 'label domain')
    return {edge(d[x], d[y]) for x, y in es}


def multipart(verts, es):
    return sorted(map(len, apart(verts, es)))


def apart(verts, es):
    ce = {edge(x, y) for x, y in it.combinations(verts, 2)} - es
    ps = chunks(ce, verts)
    need(all(edge(x, y) in ce for p in ps for x, y in it.combinations(p, 2)), 'multipartite')
    return sorted([sorted(p) for p in ps])


def face_data(polys):
    at = defaultdict(list)
    links = defaultdict(list)
    for i, c in enumerate(polys):
        for j, v in enumerate(c):
            x, y = c[j - 1], c[(j + 1) % len(c)]
            need(x != v and v != y and x != y, 'polygon corner')
            at[edge(x, v)].append((i, int(x < v)))
            links[v].append(edge(x, y))
    return at, links


def bad_links(links):
    bad = set()
    for v, lnk in links.items():
        deg = Counter(x for p in lnk for x in p)
        if set(deg.values()) != {2} or len(chunks(lnk, deg)) != 1:
            bad.add(v)
    return bad


def surface(polys, es):
    at, links = face_data(polys)
    need(set(at) == es and all(len(z) == 2 for z in at.values()), 'edge census')
    need(not bad_links(links), 'vertex links')
    dual = defaultdict(list)
    for (i, si), (j, sj) in at.values():
        twist = int(si == sj)
        dual[i].append((j, twist))
        dual[j].append((i, twist))
    nonor = False
    seen = {0: 0}
    active = [0]
    while active:
        i = active.pop()
        for j, d in dual[i]:
            val = d ^ seen[i]
            if j not in seen:
                seen[j] = val
                active.append(j)
            elif seen[j] != val:
                nonor = True
    need(len(seen) == len(polys), 'connected dual')
    return len(links) - len(es) + len(polys), nonor


def expand(words, image, order):
    faces = set()
    for w in words.split():
        c = tuple(map(int, w.split(',')))
        for _ in range(order):
            faces.add(canon(c))
            c = tuple(map(image, c))
    return sorted(faces)


def digits(w):
    return tuple(map(int, w))


ROT = '256437 263475 074615 041657 062713 021736 053124 035142'
NEG = '025027 034 037 046 056 125 126 134 136 147 157 246 247 356 357'
TAB = """
256347 257346 6
256437 257436 -
243657 253746 6
243756 253647 2
246375 265347 4
246537 257436 4
247365 264357 6
247536 256437 2
"""
HC = '243657 243756 246357 246375 246537 247356 247365 247536'
HC += ' 253647 253746 256347 256437 257346 257436 264357 265347'


def flags(es):
    rot = list(map(digits, ROT.split()))
    for i, r in enumerate(rot):
        need(set(r) == {y for y in range(8) if edge(i, y) in es} and len(r) == 6, 'rotation')
    for twist in [True, False]:
        pending = {(a, b, t) for x, y in es for a, b in [(x, y), (y, x)] for t in (-1, 1)}
        need(len(pending) == 96, 'flag count')
        census = Counter()
        while pending:
            root = next(iter(pending))
            a, b, t = root
            c = []
            while (a, b, t) in pending:
                pending.remove((a, b, t))
                c.append(a)
                if twist and edge(a, b) == (0, 2):
                    t = -t
                z = rot[b][(rot[b].index(a) + t) % 6]
                a, b = b, z
            need((a, b, t) == root, 'flag orbit')
            census[canon(c)] += 1
        want = NEG if twist else NEG.replace('025027', '025 027')
        expected = sorted(canon(digits(w)) for w in want.split())
        need(census == Counter({w: 2 for w in expected}), 'flag words')
        need(surface(expected, es) == (-int(twist), twist), 'capped signed surface')


def eight(es):
    hs = [p for p in it.permutations(range(2, 8)) if p[0] == 2 and p[1] < p[-1]
          and all(edge(x, y) in es for x, y in walk(p))]
    need(hs == list(map(digits, HC.split())), 'hamilton list')
    tri = list(it.product((2, 3), (4, 5), (6, 7)))
    spec = {tuple(sorted(map(digits, k.split()))): {} for k in ['246 247 356 357', '246 257 347 356']}
    keys = list(spec)
    for i, row in enumerate(TAB.splitlines()[1:]):
        h, j, b = row.split()
        spec[keys[int(i >= 2)]][(digits(h), digits(j))] = b
    observed = Counter()
    small = {k: {} for k in keys}
    for t in it.combinations(tri, 4):
        if Counter(x for f in t for x in f) != Counter({x: 2 for x in range(2, 8)}):
            continue
        observed['balanced'] += 1
        for h, j in it.combinations_with_replacement(hs, 2):
            pp = list(t) + [(0, x, y) for x, y in walk(h)] + [(1, x, y) for x, y in walk(j)]
            at, links = face_data(pp)
            if set(at) != es or any(len(v) != 2 for v in at.values()):
                continue
            observed['pairs'] += 1
            bad = bad_links(links)
            if t in spec:
                small[t][h, j] = bad
            if not bad:
                chi, nonor = surface(pp, es)
                need(chi == 0 and not nonor, 'eight orientability')
                observed['torus'] += 1
    for t in spec:
        need(set(small[t]) == set(spec[t]), 'representative rows')
        for key, b in spec[t].items():
            bad = small[t][key]
            need((not bad) if b == '-' else int(b) in bad, 'bad link witness')
    need(observed['torus'] > 0, 'nonvacuous')
    print('All labeled balanced subsets / edge-valid unordered pairs / surfaces:',
          observed['balanced'], observed['pairs'], observed['torus'], '(all orientable)')

FQ = """
0,6,15  0,6,18  0,7,16  0,7,18  0,8,14  0,8,17  0,9,13  0,9,14
0,10,12 0,10,16 0,11,15 0,11,17 0,12,19 0,13,19 2,6,14  2,6,15
2,7,13  2,7,17  2,8,15  2,8,16  2,9,12  2,9,17  2,10,13 2,10,14
2,11,12 2,11,16 4,6,16  4,6,17  4,7,13  4,7,15  4,8,12  4,8,14
4,9,12  4,9,16  4,10,15 4,10,17 4,11,13 4,11,14 6,13,18 6,13,19
"""

FD = """
0,1,9  0,6,9  0,6,11 0,7,12 0,8,12 1,6,8  1,6,11
1,7,11 2,6,10 2,6,12 2,7,9  2,7,11 2,8,13 3,6,8
3,6,13 3,7,8  3,7,9  4,6,9  4,6,12 4,7,12 4,7,13
5,6,10 5,6,13 5,7,8  5,7,13 5,8,12 1,8,13,9
"""

FA = """
0,4,12 0,4,13  0,5,10  0,5,13 0,6,10  0,6,11  0,7,12  0,7,17
0,14,16 0,15,16 0,15,17 2,8,14 2,9,14  2,9,15  4,10,16 4,10,17
4,13,16 6,10,16 6,12,17 6,13,17
0,11,3,14 2,10,3,12 2,8,7,13 2,11,16,12 4,8,5,9 4,8,6,11 4,9,14,17 6,8,7,9
"""

ROWS = """
2x3x3 8 24 3
2x2x3 6 12 0
4x3 4 4 0
D8x3 16 76 13
Q8x3 20 120 22
8x3 12 28 4
4x2x3 18 88 18
2x2x2x3 14 84 16
2x9 8 12 0
3x3x3 0 0 0
H3 0 0 0
3x9 18 108 20
M27 18 108 20
2x5 0 0 0
3x5 0 0 0
4x5 6 8 0
2x2x5 12 48 6
30 14 56 12
"""


def genus3(parts):
    n, m, l = sorted(parts)
    extra = (l, m, n) in [(3, 3, 3), (4, 4, 3), (4, 4, 1)]
    return ((l - 2) * (m + n - 2) + 1) // 2 + int(extra)


def dense(k, verts, es, power):
    if k == '2x2x2x3':
        ps = apart(verts, es)
        labs = [p[i] for i in (0, 1) for p in ps]
        pp = expand('0,1,2 0,2,5 0,3,8 0,4,8', lambda x: (x + 1) % 14, 14)
        census, lower = {3: 56}, 'density'
    elif k == 'Q8x3':
        # Quotient coordinates enumerate the nonzero generators in each underlying four-subgroup.
        four = sorted({tuple(sorted(power[i])) for i in verts if len(power[i]) == 4})
        labs = []
        for p in four:
            labs.extend(i for i in verts if len(power[i]) == 4 and tuple(sorted(power[i])) == p)
            labs.extend(i for i in verts if len(power[i]) == 12 and set(p) <= power[i])
        labs.extend(i for i in verts if len(power[i]) == 6)
        pp = expand(FQ, lambda x: x ^ 1, 2)
        census, lower = {3: 80}, 'density'
    elif k == 'D8x3':
        tails = [i for i in verts if len(power[i]) == 4]
        nbs = [{y for y in verts if edge(i, y) in es} for i in tails]
        need(len(tails) == 2 and nbs[0] == nbs[1] and len(nbs[0]) == 2, 'suppression')
        extra = edge(*nbs[0])
        need(extra not in es, 'new edge')
        core = set(verts) - set(tails)
        es = {p for p in es if set(p) <= core}
        ps = apart(core, es)
        need(sorted(map(len, ps)) == [2, 2, 2, 2, 6], 'reduced')
        large = next(set(p) for p in ps if len(p) == 6)
        labs = list(extra) + sorted(large - set(extra)) + [z for p in ps if len(p) == 2 for z in p]
        es = es | {extra}
        pp = expand(FD, lambda x: x if x < 6 else 6 + (x - 6 + 4) % 8, 2)
        census, lower = {3: 46, 4: 2}, 'density'
    else:
        labs = [4, 5, 6, 18, 7, 8, 19, 20, 9, 21, 10, 11, 22, 23, 13, 14, 16, 17]
        pp = expand(FA, lambda x: x ^ 1, 2)
        census, lower = {3: 40, 4: 14}, 'corners'
    es = relabel(es, labs)
    need(Counter(map(len, pp)) == census, 'face lengths')
    chi, nonor = surface(pp, es)
    need(nonor, 'nonorientable dense')
    if lower == 'density':
        h = 2 + (len(es) + 2) // 3 - len(labs)
    else:
        indices = [0, 2, 4, 8, 10, 14, 16, 18]
        neigh = ['CEFG', 'DEF', 'ADEG', 'BCF', 'ABCG', 'ABDG', 'ACEF']
        cc = []
        for j in range(7):
            adj = {v for i in range(7) if chr(65 + i) in neigh[j] for v in range(indices[i], indices[i + 1])}
            for u in range(indices[j], indices[j + 1]):
                nb = {v for v in range(18) if edge(u, v) in es}
                need(nb == adj, 'cell neighbors')
                cc.append(len(chunks((e for e in es if set(e) <= nb), nb)))
        need(cc == [1]*2 + [5]*2 + [3]*4 + [5]*2 + [3]*4 + [2]*2 + [1]*2, 'corner components')
        forced = sum(c for c in cc if c >= 2)
        def upper(h):
            bmin = 2 - h - len(labs) + len(es)
            return 4 * (2 * len(es) - 3 * bmin)
        need(forced == 48 and upper(17) == 44, 'forced corners')
        h = next(h for h in range(31) if upper(h) >= forced)
    need(2 - chi == h, 'lower meets upper')
    return h


def example(k, verts, es, pw):
    if not es:
        return 0
    if k in ('Q8x3', 'D8x3', '4x2x3', '2x2x2x3'):
        return dense(k, verts, es, pw)
    if k == '8x3':
        enum = {n: [i for i in verts if len(pw[i]) == n] for n in (4, 6, 8, 12)}
        need([len(p) for p in enum.values()] == [2, 2, 4, 4], 'cyclic 24 order counts')
        a, b, c, d = enum.values()
        want = {edge(x, y) for xx, yy in [(a, b), (b, c), (c, d)] for x in xx for y in yy}
        need(es == want, 'cyclic 24 paths')
        return (len(c) - 2) * (len(b) + len(d) - 2) // 2
    parts = multipart(verts, es)
    if k == '2x3x3':
        need(parts == [2]*4, 'X')
        ps = apart(verts, es)
        neo = relabel(es, sum(ps, []))
        eight(neo)
        flags(neo)
        return 3
    if len(parts) == 2:
        a, b = parts
        return ((a - 2) * (b - 2) + 1) // 2
    need(len(parts) == 3, 'tripartite')
    return genus3(parts)


def biclique(es):
    nbr = defaultdict(int)
    for i, j in es:
        nbr[i] |= 1 << j
        nbr[j] |= 1 << i
    # Choose four vertices, retaining only candidate common-neighbor intersections.
    choices = sorted((m for m in nbr.values() if pop(m) >= 5), key=pop, reverse=True)
    def seek(index, left, mask):
        if left == 0:
            return True
        tested = set()
        for i in range(index, len(choices) - left + 1):
            keep = mask & choices[i]
            if keep not in tested and pop(keep) >= 5 and seek(i + 1, left - 1, keep):
                return True
            tested.add(keep)
        return False
    return seek(0, 4, -1)


def pop(n):
    return bin(n).count('1')


def abelian(n, low=2):
    if n == 1:
        yield []
    for d in range(low, n + 1):
        if n % d == 0:
            for tail in abelian(n // d, d):
                if not tail or tail[0] % d == 0:
                    yield [d] + tail


def extensions():
    # Every group of order 16 has an index-two subgroup K of one of these five types.
    # All normal forms k*u^j arise from conjugation a and u^2=t in K.
    for k in ('8', '4x2', '2x2x2', 'D8', 'Q8'):
        g = group(k)
        inv = [row.index(0) for row in g]
        for tail in it.permutations(range(1, 8)):
            aut = (0,) + tail
            if any(aut[g[i][j]] != g[aut[i]][aut[j]] for i in range(8) for j in range(8)):
                continue
            for t in range(8):
                if aut[t] != t or any(aut[aut[i]] != g[g[t][i]][inv[t]] for i in range(8)):
                    continue
                def mul(x, y):
                    i, j = divmod(x, 2)
                    a, b = divmod(y, 2)
                    z = g[i][aut[a] if j else a]
                    return 2 * (g[z][t] if j and b else z) + (j ^ b)
                yield table(16, mul)


def check_class(g):
    vv, es, _ = graph(g)
    if not es or biclique(es):
        return
    n, e = len(vv), len(es)
    if e > 3 * n:
        return
    ps = multipart(vv, es)
    need(ps in ([2, 2, 2], [2, 2, 2, 2]) or (len(ps) == 2 and ps[0] <= 2), 'unexpected small graph')


def census_small():
    total = 0
    for n in range(2, 73):
        if n & (n - 1) == 0:
            continue
        for ns in abelian(n):
            check_class(group('x'.join(map(str, ns))))
            total += 1
    extra = []
    for n in range(3, 10, 2):
        for ab in abelian(n):
            for fac in ('D8', 'Q8'):
                extra.append(fac + 'x' + 'x'.join(map(str, ab)))
    for odd in ('M27', 'H3'):
        extra.extend([odd, '2x' + odd])
    for code in extra:
        check_class(group(code))
    ex = 0
    for g in extensions():
        check_class(table(48, lambda i, j: 3*g[i // 3][j // 3] + (i + j) % 3))
        ex += 1
    # Beyond 72: explicit witnesses with both odd Sylows, larger odd power, and nonabelian odd line array.
    for key in ('3x3x5', '5x5x3', '3x9x5', '2x27', '2xH3', '4xH3', '2xM27', '4x3x3'):
        check_class(group(key))
    print('Orders through 72: abelian types', total, '; extra presentations', len(extra),
          '; order-48 indexed extensions', ex, '; additional stress groups 8')


def checks():
    for row in ROWS.strip().splitlines():
        k, n, e, h = row.split()
        vv, es, pw = graph(group(k))
        need((len(vv), len(es)) == (int(n), int(e)), 'orders/edges ' + k)
        need(example(k, vv, es, pw) == int(h), 'genus ' + k)
        print('%-11s V=%s E=%s h=%s' % (k, n, e, h))
    need([genus3(v) for v in [(3, 3, 3), (4, 4, 1), (4, 4, 3)]] == [3, 4, 6], 'tripartite exceptions')
    census_small()
    print('PASS: rotation flags, complete face orbits, links, dual parity and bounds')


def source_check(raw):
    need(raw.isascii() and b'\r' not in raw and raw.endswith(b'\n') and not raw.startswith(b'#!'), 'format')
    need(max(map(len, raw.splitlines())) <= 115, 'width')
    for node in ast.walk(ast.parse(raw.decode('ascii'))):
        need(not isinstance(node, (ast.Assert, ast.Div)), 'forbidden syntax')
        need(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), 'float')


def mutations(raw):
    orig = raw.decode('ascii')
    edits = []
    for var, howmany in [('FQ', 7), ('FD', 6), ('FA', 6)]:
        head = var + ' = """\n'
        start = orig.index(head) + len(head)
        stop = orig.index('"""', start)
        data = orig[start:stop]
        for word in data.split()[:howmany]:
            pos = start + data.index(word)
            edits.append((pos, word, '99' + word[word.index(','):]))
    for var, word, new in [
        ('ROT', '256437', '256436'), ('ROT', '263475', '263474'),
        ('NEG', '025027', '025026'), ('NEG', '056', '057'),
        ('TAB', '256347 257346 6', '256347 257346 0'), ('HC', '243657', '243675'),
        ('ROWS', '16 76 13', '16 76 12'), ('ROWS', '20 120 22', '20 120 21'),
        ('ROWS', '12 28 4', '12 28 3'), ('ROWS', '18 88 18', '18 88 17'),
        ('ROWS', '14 84 16', '14 84 15'), ('ROWS', '18 108 20', '18 108 19'),
        ('ROWS', '8 24 3', '8 24 2'), ('def dense(', 'forced == 48', 'forced == 47'),
        ('def dense(', 'upper(17) == 44', 'upper(17) == 45'),
        ('def dense(', "'CEFG'", "'CEFD'"), ('def dense(', '9, 21, 10, 11', '9, 21, 10, 10'),
    ]:
        edits.append((orig.index(word, orig.index(var)), word, new))
    modes = [[], ['-O']]
    with tempfile.TemporaryDirectory(prefix='referee-genus-') as tmp:
        for i, (pos, old, new) in enumerate(edits):
            need(orig[pos:pos+len(old)] == old, 'mutation targeting')
            dest = Path(tmp, 'bad%02d.py' % i)
            dest.write_bytes((orig[:pos] + new + orig[pos+len(old):]).encode('ascii'))
            for flags_ in modes:
                r = subprocess.run([sys.executable, '-B', '-S'] + flags_ + [str(dest)], capture_output=True)
                need(r.returncode == 1 and r.stderr == b'' and b'\nFAIL ' in b'\n' + r.stdout,
                     'undetected physical mutant %d' % i)
    print('PASS: %d physical mutants rejected in both modes (%d processes); stderr empty'
          % (len(edits), 2 * len(edits)))


def main():
    raw = Path(__file__).read_bytes()
    source_check(raw)
    if sys.argv[1:] == ['--mutations']:
        mutations(raw)
    else:
        need(len(sys.argv) == 1, 'usage: [--mutations]')
        checks()


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    try:
        main()
    except (ValueError, IndexError, KeyError, StopIteration) as exc:
        print('FAIL ' + str(exc))
        sys.exit(1)
