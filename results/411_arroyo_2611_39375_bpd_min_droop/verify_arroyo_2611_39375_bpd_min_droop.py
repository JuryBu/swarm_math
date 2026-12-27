from __future__ import annotations

import argparse
import collections
import itertools
import pathlib
import subprocess
import sys
import tempfile

DOT, R, J, H, V, X = b".rjHV+"


def check(test, message):
    if not test:
        raise ValueError(message)


def rothe(w):
    n = len(w)
    rows = {v: i for i, v in enumerate(w)}
    out = bytearray()
    for i, a in enumerate(w):
        for j in range(n):
            if j == a:
                out.append(R)
            elif j > a and i > rows[j]:
                out.append(X)
            elif i > rows[j]:
                out.append(V)
            elif j > a:
                out.append(H)
            else:
                out.append(DOT)
    return bytes(out)


def nexts(s, n):
    for p, z in enumerate(s):
        if z != R:
            continue
        a, c = divmod(p, n)
        d = c + 1
        while d < n and s[a*n+d] == X:
            d += 1
        b = a + 1
        while b < n and s[b*n+c] == X:
            b += 1
        if b == n or d == n:
            continue
        ne, sw, se = a*n+d, b*n+c, b*n+d
        if s[ne] not in (H, J) or s[sw] not in (V, J) or s[se] != DOT:
            continue
        if any(s[i*n+d] != H for i in range(a+1, b)):
            continue
        if any(s[b*n+j] != V for j in range(c+1, d)):
            continue
        if any(s[i*n+j] != X for i in range(a+1, b) for j in range(c+1, d)):
            continue
        t = bytearray(s)
        t[p], t[se] = DOT, J
        t[ne] = R if s[ne] == H else V
        t[sw] = R if s[sw] == V else H
        for i in range(a+1, b):
            t[i*n+c], t[i*n+d] = H, X
        for j in range(c+1, d):
            t[a*n+j], t[b*n+j] = V, X
        yield bytes(t), (a, b, c, d)


def graph(w):
    n = len(w)
    grids = [rothe(w)]
    lookup = {grids[0]: 0}
    adj = []
    for i, s in enumerate(grids):
        adj.append([])
        for t, rect in nexts(s, n):
            if t not in lookup:
                lookup[t] = len(grids)
                grids.append(t)
            adj[i].append(lookup[t])
    return grids, adj


def potential(s, n):
    total = 0
    for j in range(n):
        flux = 0
        for i in range(n):
            z = s[i*n+j]
            flux += z in (H, R, X)
            if z == DOT:
                total += i + j + 2 - flux
    return total


def undirected(adj):
    g = [set(a) for a in adj]
    for i, a in enumerate(adj):
        for j in a:
            g[j].add(i)
    return g


def pattern(v):
    return tuple(sorted(v).index(i) for i in v)


def deletions(w):
    return {pattern(w[:i]+w[i+1:]) for i in range(len(w))}


def occurrences(w, u):
    return [p for p in itertools.combinations(range(len(w)), len(u)) if pattern(tuple(w[i] for i in p)) == u]


def ordinary_embedding(small, large):
    left = undirected(small)
    right = undirected(large)
    dom = [{j for j, b in enumerate(right) if len(b) >= len(a)} for a in left]

    def visit(pending, used):
        if not pending:
            return True
        v = min(pending, key=lambda k: (len(dom[k] - used), -len(left[k]), k))
        rem = pending - {v}
        for t in sorted(dom[v] - used):
            old = [(x, dom[x]) for x in left[v] & rem]
            for x, orig in old:
                dom[x] = orig & right[t]
            ok = visit(rem, used | {t})
            for x, orig in old:
                dom[x] = orig
            if ok:
                return True
        return False

    return visit(set(range(len(left))), set())


def enumerate_pipes(w):
    n = len(w)
    out = set()
    grid = bytearray(n*n)
    bot = tuple(range(n))

    def row(i, south, crossed):
        if i < 0:
            if all(x < 0 for x in south):
                out.add(bytes(grid))
            return
        north = [-1]*n

        def col(j, west, pairs):
            if j == n:
                if west == w[i]:
                    row(i-1, tuple(north), pairs)
                return
            down = south[j]
            if west >= 0 and down >= 0:
                key = tuple(sorted((west, down)))
                if key in pairs:
                    return
                options = [(X, down, west, pairs | {key})]
            elif west >= 0:
                options = [(H, -1, west, pairs), (J, west, -1, pairs)]
            elif down >= 0:
                options = [(V, down, -1, pairs), (R, -1, down, pairs)]
            else:
                options = [(DOT, -1, -1, pairs)]
            for tile, up, east, seen in options:
                north[j] = up
                grid[i*n+j] = tile
                col(j+1, east, seen)

        col(0, -1, crossed)

    row(n-1, bot, set())
    return out


def per(word):
    return tuple(int(c)-1 for c in word)


def family(k):
    return (k, k+2) + tuple(range(k)) + (k+1,)


def anchored(w, occ):
    a, b, low, end = occ
    c, d = w[a], w[end]
    return (a, b, c, d), all(w[i] < c for i in range(a+1, b)) and all(w.index(j) < a for j in range(c+1, d))


def catalogue(max_n, embeds):
    prev = {}
    logs = []
    for n in range(1, max_n+1):
        cur = {}
        vertices = edges = pairs = 0
        for w in itertools.permutations(range(n)):
            grids, adj = graph(w)
            if embeds and n <= 6:
                cur[w] = adj
                for u in deletions(w) if n > 1 else ():
                    check(ordinary_embedding(prev[u], adj), 'small ordinary embedding')
                    pairs += 1
            vals = [potential(s, n) for s in grids]
            for i, a in enumerate(adj):
                for j in a:
                    check(vals[i] == vals[j]+1, 'unit flux law')
            vertices += len(grids)
            edges += sum(map(len, adj))
        logs.append((n, vertices, edges, pairs))
        prev = cur
    return logs


def witness_suite():
    alt = b'..rHHrH+HHVrjrHVV.VrVVr++'
    check(alt in enumerate_pipes(per('21453')) and potential(alt, 5) == 10, 'flux above an inner blank')
    small = per("321465")
    large = per("3241576")
    check(small in deletions(large), 'pattern deletion')
    u = per("2413")
    w = per("35124")
    check(occurrences(w, u) == [(0, 1, 2, 4), (0, 1, 3, 4)], 'two occurrence positions')
    cases = [
        (u, [[1], []], [9, 8]),
        (w, [[1], []], [17, 16]),
        (small, [[1], [2, 3, 4], [], [], []], [14, 13, 12, 12, 12]),
        (large, [[1], [2, 3], [4, 5], [], [], []], [19, 18, 17, 17, 16, 16]),
    ]
    for v, want, costs in cases:
        grids, adj = graph(v)
        check(adj == want, 'all witness edges')
        check(set(grids) == enumerate_pipes(v), 'independent labelled pipe enumeration')
        check([potential(s, len(v)) for s in grids] == costs, 'witness flux values')
        padded = v + (len(v),)
        check(graph(padded)[1] == adj, 'fixed-point padding')
    check(sorted(map(len, undirected(cases[2][1]))) == [1, 1, 1, 1, 4], 'undirected star degrees')
    check(not ordinary_embedding(cases[2][1], cases[3][1]), 'degree obstruction')
    check(ordinary_embedding([[]], [[1], []]), 'single vertex embeds')
    check(ordinary_embedding([[1], [2], []], [[1, 2], [2], []]), 'non-induced means extra edges allowed')
    for k in range(1, 11):
        wk = family(k)
        occs = occurrences(wk, u)
        expected = (0, 1, k, k+1)
        check(len(occs) == k and all(anchored(wk, o) == (expected, True) for o in occs), 'anchors')
        check(graph(wk)[1] == [[1], []], 'unbounded multiplicity family sample')
    count = 0
    for n in range(4, 7):
        for p in itertools.permutations(range(n)):
            moves = {rect for t, rect in nexts(rothe(p), n)}
            for occ in occurrences(p, u):
                key, clear = anchored(p, occ)
                check((key in moves) == clear, 'rectangle criterion')
                count += 1
    check(count == 1+25+450, 'tested occurrence count')
    for n in (1, 2, 3, 4):
        for p in itertools.permutations(range(n)):
            grids, adj = graph(p)
            check(set(grids) == enumerate_pipes(p), 'small independent tile search')
            for m in range(1, n):
                for q in itertools.permutations(range(m)):
                    if len(occurrences(p, q)) >= 2 and len(graph(q)[0]) > 1:
                        check(len(graph(q)[0]) == 2 and sum(map(len, adj)) >= 2, 'nontrivial minimum')
    check(len(occurrences(per("12"), per("1"))) == 2 and graph(per("12"))[1] == [[]], 'singleton minimum')


# Mutant recipes are restricted to the implementation preceding this marker.
MUT = [
    ('if j == a:', 'if j+1 == a:'),
    ('elif j > a and i > rows[j]:', 'elif j > a or i > rows[j]:'),
    ('out.append(X)', 'out.append(H)'),
    ('out.append(V)', 'out.append(R)'),
    ('out.append(H)', 'out.append(V)'),
    ('out.append(DOT)', 'out.append(J)'),
    ('if z != R:', 'if z != J:'),
    ('s[a*n+d] == X:', 's[a*n+d] == H:'),
    ('s[b*n+c] == X:', 's[b*n+c] == V:'),
    ('s[ne] not in (H, J)', 's[ne] not in (J,)'),
    ('s[sw] not in (V, J)', 's[sw] not in (J,)'),
    ('s[se] != DOT:', 's[se] != J:'),
    ('t[p], t[se] = DOT, J', 't[p], t[se] = J, DOT'),
    ('t[ne] = R if s[ne] == H else V', 't[ne] = J if s[ne] == H else V'),
    ('t[sw] = R if s[sw] == V else H', 't[sw] = J if s[sw] == V else H'),
    ('t[i*n+c], t[i*n+d] = H, X', 't[i*n+c], t[i*n+d] = X, H'),
    ('t[a*n+j], t[b*n+j] = V, X', 't[a*n+j], t[b*n+j] = X, V'),
    ('flux += z in (H, R, X)', 'flux += z in (H, R)'),
    ('flux += z in (H, R, X)', 'flux += z in (V, R, X)'),
    ('total += i + j + 2 - flux', 'total += i + j + 2 + flux'),
    ('total += i + j + 2 - flux', 'total += i + 2 - flux'),
    ('if z == DOT:', 'if z == J:'),
    ('g[j].add(i)', 'g[i].add(j)'),
    ('return tuple(sorted(v).index(i) for i in v)', 'return tuple(sorted(v, reverse=True).index(i) for i in v)'),
    ('if len(b) >= len(a)', 'if len(b) > len(a)'),
    ('if len(b) >= len(a)', 'if len(b) == len(a)'),
    ('if west == w[i]:', 'if west != w[i]:'),
    ('[(V, down, -1, pairs), (R, -1, down, pairs)]', '[(V, down, -1, pairs)]'),
    ('[(H, -1, west, pairs), (J, west, -1, pairs)]', '[(H, -1, west, pairs)]'),
    ('(k, k+2) + tuple(range(k))', '(k+2, k) + tuple(range(k))'),
    ('all(w[i] < c for i', 'all(w[i] > c for i'),
    ('all(w.index(j) < a for j', 'all(w.index(j) > a for j'),
]


def mutation_run():
    path = pathlib.Path(__file__).resolve()
    text = path.read_bytes().decode('ascii')
    pre, marker, post = text.partition('# Mutant recipes are restricted')
    check(marker, 'mutation marker missing')
    with tempfile.TemporaryDirectory() as d:
        for no, (old, new) in enumerate(MUT, 1):
            check(pre.count(old) == 1, 'mutation site not unique: ' + old)
            changed = pre.replace(old, new) + marker + post
            dest = pathlib.Path(d, 'mutant_%02d.py' % no)
            dest.write_bytes(changed.encode('ascii'))
            for flags in [[], ['-O']]:
                run = subprocess.run([sys.executable, '-B', '-S'] + flags + [str(dest), '--child'],
                                     stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=60)
                check(run.returncode == 7 and run.stdout.startswith(b'CHECK FAIL: ') and not run.stderr
                      and b'line width' not in run.stdout,
                      'mutant not killed by an invariant: %02d' % no)
    print('physical source mutants: %d/%d killed in both child modes' % (len(MUT), len(MUT)))


def main():
    import ast
    src = pathlib.Path(__file__).read_bytes()
    check(src.isascii() and b'\r' not in src and src.endswith(b'\n'), 'ASCII LF')
    check(max(map(len, src.splitlines())) <= 115, 'line width')
    bad = (ast.Assert, ast.Div)
    check(not any(isinstance(v, bad) or isinstance(v, ast.Constant) and isinstance(v.value, float)
                  for v in ast.walk(ast.parse(src))), 'forbidden arithmetic or assert')
    parser = argparse.ArgumentParser()
    parser.add_argument('--child', action='store_true')
    parser.add_argument('--mutate', action='store_true')
    parser.add_argument('--order-eight', action='store_true')
    args = parser.parse_args()
    witness_suite()
    if args.child:
        return
    print('witnesses, pipe enumeration, anchor criterion, padding and multiplicity: PASS')
    results = catalogue(8 if args.order_eight else 7, True)
    expected = [(1, 1, 0, 0), (2, 2, 0, 2), (3, 7, 1, 10), (4, 41, 18, 60),
                (5, 393, 343, 408), (6, 6080, 8731, 3120), (7, 150371, 319750, 0)]
    check(results[:7] == expected, 'catalogue receipts')
    if args.order_eight:
        check(results[7] == (8, 5903710, 17376462, 0), 'order-eight receipt')
    for n, vertices, edges, pairs in results:
        print('n=%d vertices=%d edges=%d verified_single_deletions=%d' % (n, vertices, edges, pairs))
    if args.mutate:
        mutation_run()


if __name__ == '__main__':
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding='utf-8', newline='\n')
    try:
        main()
    except ValueError as exc:
        print('CHECK FAIL: ' + str(exc))
        sys.exit(7)
