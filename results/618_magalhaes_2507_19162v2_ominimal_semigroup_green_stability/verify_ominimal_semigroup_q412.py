"""Finite algebra checks for the idempotent stabilizer argument. No topology is inferred from enumeration."""
import itertools
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile


class Mismatch(Exception):
    pass


def need(truth, label):
    if not truth:
        raise Mismatch(label)


def points(t):
    return range(len(t))


def isunit(t, x):
    return all(t[x][y] == y and t[y][x] == y for y in points(t))  # M01


def unitize(t):
    if any(isunit(t, e) for e in points(t)):  # M02
        return t
    n = len(t)
    old = tuple(tuple(row) + (x,) for x, row in enumerate(t))  # M03
    return old + (tuple(range(n + 1)),)  # M04


def opposite(t):
    return tuple(tuple(t[j][i] for j in points(t)) for i in points(t))  # M05


def assoc(t):
    return all(t[t[i][j]][k] == t[i][t[j][k]] for i, j, k in itertools.product(points(t), repeat=3))  # M06


def right(t, a):
    return frozenset(t[a][i] for i in points(t))  # M07


def left(t, a):
    return frozenset(t[i][a] for i in points(t))  # M08


def mid(t, a, s, b):
    return t[t[a][s]][b]  # M09


def ideal(t, s):
    return frozenset(mid(t, a, s, b) for a in points(t) for b in points(t))  # M10


def green_r(t, s, x):
    return right(t, s) == right(t, t[s][x])  # M11


def green_l(t, s, x):
    return left(t, s) == left(t, t[x][s])  # M12


def green_j(t, s, h):
    return ideal(t, s) == ideal(t, h)  # M13


def preimage(t, s, x):
    return {(a, b) for a in points(t) for b in right(t, x) if mid(t, a, s, b) == s}  # M14


def pair(t, p, q):
    u, v = p
    c, d = q
    return (t[u][c], t[d][v])  # M15


def pows(t, e):
    return t[e][e] == e  # M16


def neutral(t, s, e, f):
    return t[e][s] == s and t[s][f] == s  # M17


def factors(t, x, f):
    return {k for k in points(t) if t[x][k] == f}  # M18


def recover(t, s, x, k):
    return t[t[s][x]][k]  # M19


def first_projector(t, p):
    return t[p[0]][p[0]] == p[0]  # M20


def absorb_right(t, e, s, f):
    return t[t[t[e][s]][f]][f]  # M21


def compose(f, g):
    return tuple(f[g[k]] for k in range(len(f)))  # M22


def matrix(p, q):
    if not p or not q or p[1] != q[0]:  # M23
        return ()
    return (p[0], q[1])  # M24


def rectangle(p, q):
    return (p[0], q[1])  # M25


def right_witness(t, s, x):
    return {u for u in points(t) if t[t[s][x]][u] == s}  # M26


def left_witness(t, s, x):
    return {u for u in points(t) if t[u][t[x][s]] == s}  # M27


def upper(t, s, x):
    return {(u, v) for u in points(t) for v in points(t) if mid(t, u, t[s][x], v) == s}  # M28


def pair_trace(t, s, x, u, v):
    return (u, t[x][v])  # M29


def diag(t, s, x):
    return {(a, b) for a, b in preimage(t, s, x) if pows(t, a) and pows(t, b)}  # M30


def sandwich_comp(t, s, a, b, c, d):
    return mid(t, a, mid(t, c, s, d), b)  # M31


def graph_image(t, s):
    return {(a, b, mid(t, a, s, b)) for a in points(t) for b in points(t)}  # M32


def raw(models, func):
    return tuple(tuple(models.index(func(a, b)) for b in models) for a in models)


def reach(t, s, dirs):
    seen = {s}
    while True:
        nxt = set(seen)
        for q in seen:
            for y in points(t):
                if 'r' in dirs:
                    nxt.add(t[q][y])
                if 'l' in dirs:
                    nxt.add(t[y][q])
        if nxt == seen:
            return seen
        seen = nxt


def check(t, counts):
    m = unitize(t)
    n = len(t)
    ident = [e for e in points(t) if all(t[e][a] == a == t[a][e] for a in points(t))]
    size = n if ident else n + 1
    need(len(m) == size and all(len(row) == size for row in m), 'unitization shape')
    for i in points(m):
        for j in points(m):
            exp = (t[i][j] if j < n else i) if i < n else j
            need(m[i][j] == exp, 'unitization law')
            need(opposite(m)[i][j] == m[j][i], 'opposite law')
    A = tuple(points(m))
    lefts = [reach(m, s, 'l') for s in A]
    rights = [reach(m, s, 'r') for s in A]
    both = [reach(m, s, 'lr') for s in A]
    for s in A:
        need(left(m, s) == lefts[s] and right(m, s) == rights[s] and ideal(m, s) == both[s], 'ideals by graph')
        need(isunit(m, s) == (s == (ident[0] if ident else n)), 'two-sided identity')
        need(pows(m, s) == (m[s][s] == s), 'individual projector')
        G = {(i, j, m[i][m[s][j]]) for i in A for j in A}
        need(graph_image(m, s) == G, 'sandwich map graph')
        for x in A:
            sx, xs = m[s][x], m[x][s]
            rs, ls = rights[s] == rights[sx], lefts[s] == lefts[xs]
            need(green_r(m, s, x) == rs and green_l(m, s, x) == ls, 'one-sided Green')
            need(green_j(m, s, x) == (both[s] == both[x]), 'two-sided Green')
            rw = {k for k in A if m[s][m[x][k]] == s}
            lw = {k for k in A if m[m[k][x]][s] == s}
            need(right_witness(m, s, x) == rw and left_witness(m, s, x) == lw, 'witnesses')
            need(bool(rw) == rs and bool(lw) == ls, 'one-sided reverse divisibility')
            need(both[s] != both[xs] or ls, 'left stability')
            need(both[s] != both[sx] or rs, 'right stability')
            pre = preimage(m, s, x)
            ref = {(a, b) for a, b, z in G if z == s and b in rights[x]}
            need(pre == ref, 'closed stabilizer fiber algebra')
            W = {(u, v) for u in A for v in A if m[u][m[sx][v]] == s}
            need(upper(m, s, x) == W and bool(W) == (both[s] == both[sx]), 'Green hypothesis')
            need(bool(pre) == bool(W), 'fiber nonemptiness')
            for u, v in W:
                p = pair_trace(m, s, x, u, v)
                need(p == (u, m[x][v]) and p in pre, 'seed from Green equation')
            need(diag(m, s, x) == {p for p in ref if m[p[0]][p[0]] == p[0] and m[p[1]][p[1]] == p[1]},
                 'idempotents in fiber')
            need(not pre or diag(m, s, x), 'finite idempotent existence')
            for a, b in pre:
                for c, d in pre:
                    pq = pair(m, (a, b), (c, d))
                    need(pq == (m[a][c], m[d][b]) and pq in pre, 'opposite pair closure')
                    need(sandwich_comp(m, s, a, b, c, d) == mid(m, pq[0], s, pq[1]), 'sandwich action')
            for e, f in diag(m, s, x):
                need(first_projector(m, (e, f)) and absorb_right(m, e, s, f) == s, 'idempotent absorption')
                need(neutral(m, s, e, f), 'two neutral actions')
                K = factors(m, x, f)
                need(K == {k for k in A if m[x][k] == f} and K, 'right-ideal factors')
                for k in K:
                    need(recover(m, s, x, k) == s, 'recovered Green witness')
            counts[0] += 1
            counts[1] += len(pre)
            counts[2] += len(diag(m, s, x))
            counts[3] += len(W)
    if size <= 4:
        for i, j, s in itertools.product(A, repeat=3):
            need(first_projector(m, (i, j)) == (m[i][i] == i), 'coordinate idempotence')
            need(absorb_right(m, i, s, j) == m[i][m[s][m[j][j]]], 'right absorption identity')
            need(neutral(m, s, i, j) == (m[i][s] == s == m[s][j]), 'neutral predicate for all pairs')
        for a, b, c, d, s in itertools.product(A, repeat=5):
            y = sandwich_comp(m, s, a, b, c, d)
            need(y == m[m[a][c]][m[s][m[d][b]]], 'full transformation composition')


def run():
    counts = [0] * 4
    V = tuple(itertools.product(range(2), repeat=2))
    F = raw(V, compose)
    for i, f in enumerate(V):
        for j, g in enumerate(V):
            need(V[F[i][j]] == (f[g[0]], f[g[1]]), 'ordered composition of maps')
    labels = ((),) + V
    B = raw(labels, matrix)
    for i, p in enumerate(labels):
        for j, q in enumerate(labels):
            want = (p[0], q[1]) if p and q and p[-1] == q[0] else ()
            need(labels[B[i][j]] == want, 'matrix-unit multiplication')
    R = raw(V, rectangle)
    for i, p in enumerate(V):
        for j, q in enumerate(V):
            need(V[R[i][j]] == (p[0], q[-1]), 'rectangular multiplication')
    for t in (F, opposite(F), B, R):
        need(assoc(t), 'structured associativity')
        check(t, counts)
    ns = []
    for n in (1, 2, 3):
        accepted = 0
        for digits in itertools.product(range(n), repeat=n*n):
            table = tuple(digits[k:k+n] for k in range(0, n*n, n))
            if assoc(table):
                accepted += 1
                check(table, counts)
        ns.append(accepted)
    need(ns == [1, 8, 113], 'full labeled small semigroup census')
    print('labeled_associative_1_2_3=' + ','.join(map(str, ns)) + '; structured_tables=4')
    print('s_x_in_unitizations=%d; stabilizer_pairs=%d; idempotent_pairs=%d; green_seeds=%d' % tuple(counts))
    print('finite algebra only; definable compactness and the idempotent theorem are theoretical inputs')


CHANGES = [
    ('and t[y][x] == y', 'or t[y][x] == y'),
    ('if any(', 'if not any('),
    ('+ (x,)', '+ (0,)'),
    ('range(n + 1)', 'range(n)'),
    ('t[j][i]', 't[i][j]'),
    ('t[i][t[j][k]]', 't[k][t[j][i]]'),
    ('t[a][i]', 't[i][a]'),
    ('t[i][a]', 't[a][i]'),
    ('t[t[a][s]][b]', 't[t[b][s]][a]'),
    ('mid(t, a, s, b)', 'mid(t, a, b, s)'),
    ('t[s][x]', 't[x][s]'),
    ('t[x][s]', 't[s][x]'),
    ('ideal(t, h)', 'left(t, h)'),
    ('right(t, x)', 'left(t, x)'),
    ('t[d][v]', 't[v][d]'),
    ('t[e][e] == e', 't[e][e] != e'),
    (' and ', ' or '),
    ('t[x][k] == f', 't[k][x] == f'),
    ('t[t[s][x]][k]', 't[t[x][s]][k]'),
    ('t[p[0]][p[0]]', 't[p[1]][p[1]]'),
    ('t[t[t[e][s]][f]][f]', 't[t[t[e][s]][e]][f]'),
    ('f[g[k]]', 'g[f[k]]'),
    ('p[1] != q[0]', 'p[1] == q[0]'),
    ('(p[0], q[1])', '(q[0], p[1])'),
    ('(p[0], q[1])', '(p[0], p[1])'),
    ('t[t[s][x]][u]', 't[t[x][s]][u]'),
    ('t[u][t[x][s]]', 't[u][t[s][x]]'),
    ('t[s][x]', 't[x][s]'),
    ('t[x][v]', 't[v][x]'),
    ('and pows(t, b)', 'or pows(t, b)'),
    ('mid(t, c, s, d)', 'mid(t, d, s, c)'),
    ('mid(t, a, s, b)', 'mid(t, b, s, a)'),
]


def mutate():
    source = Path(__file__).read_bytes().decode('ascii')
    lines = source.splitlines(keepends=True)
    flags = ['-B', '-S'] + ['-O'] * sys.flags.optimize
    need(sys.flags.dont_write_bytecode and sys.flags.no_site, 'use -B -S')
    kills = []
    with tempfile.TemporaryDirectory() as folder:
        for k, (before, after) in enumerate(CHANGES, 1):
            tag = '  # M%02d' % k
            ids = [j for j, line in enumerate(lines) if line.rstrip().endswith(tag)]
            need(len(ids) == 1, 'unique mutation location')
            j = ids[0]
            need(lines[j].count(before) == 1, 'unique mathematical replacement')
            copy = lines[:]
            copy[j] = copy[j].replace(before, after)
            script = Path(folder, 'single_%02d.py' % k)
            script.write_bytes(''.join(copy).encode('ascii'))
            proc = subprocess.run([sys.executable] + flags + [str(script), '--child', str(sys.flags.optimize)],
                                  stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            need(proc.returncode == 3 and not proc.stdout and proc.stderr.startswith(b'FAILED: '),
                 'uncaught or surviving mutant %02d: %r %r' % (k, proc.stdout, proc.stderr))
            digest = hashlib.sha256(script.read_bytes()).hexdigest()
            reason = proc.stderr.decode('ascii').strip()
            print('M%02d line=%d sha256=%s %s' % (k, j + 1, digest, reason))
            kills.append(k)
    print('physical single-line mathematical mutants killed: %d/%d; IDs=%s' %
          (len(kills), len(CHANGES), ','.join('%02d' % k for k in kills)))


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    if sys.argv[1:2] == ['--child']:
        if not (sys.flags.dont_write_bytecode and sys.flags.no_site and sys.flags.optimize == int(sys.argv[2])):
            return 4
    try:
        if sys.argv[1:] == ['--mutate']:
            mutate()
        else:
            run()
    except Mismatch as err:
        print('FAILED: ' + str(err), file=sys.stderr)
        return 3
    return 0


if __name__ == '__main__':
    sys.exit(main())
