"""Clean-room incidence checks. No manuscript, network or external dependency needed."""
import ast
import collections
import functools
import itertools
import math
from fractions import Fraction as F
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class MathFailure(Exception):
    pass


def need(condition, message):
    if not condition:
        raise MathFailure(message)


def q(a=0, b=0, c=0, d=0):
    return tuple(map(F, (a, b, c, d)))


Z, O = q(), q(1)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def neg(x):
    return tuple(-a for a in x)


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    s = a*e - b*f - c*g - d*h
    i = a*f + b*e + c*h - d*g
    j = a*g - b*h + c*e + d*f
    k = a*h + b*g - c*f + d*e
    return s, i, j, k


def inv(x):
    need(x != Z, "attempted inverse of a mathematical zero")
    n = sum(a*a for a in x)
    return tuple(F(y, n) for y in (x[0], -x[1], -x[2], -x[3]))


def dot(row, col):
    return functools.reduce(add, (mul(a, b) for a, b in zip(row, col)), Z)


def qrank(mat):
    t = [r[:] for r in mat]
    rank = 0
    for j in range(len(t[0])):
        candidates = [k for k in range(rank, len(t)) if t[k][j] != Z]
        if not candidates:
            continue
        k = candidates[0]
        t[k], t[rank] = t[rank], t[k]
        u = inv(t[rank][j])
        t[rank] = [mul(u, z) for z in t[rank]]
        for k in range(rank+1, len(t)):
            u = t[k][j]
            t[k] = [add(x, neg(mul(u, y))) for x, y in zip(t[k], t[rank])]
        rank += 1
    return rank


def block(x):
    a, b, c, d = x
    return ((a, -b, -c, -d), (b, a, -d, c), (c, d, a, -b), (d, -c, b, a))


def ratprod(x, y):
    return tuple(tuple(sum(a*b for a, b in zip(r, c)) for c in zip(*y)) for r in x)


def blockrank(mat):
    # Left regular action, scalar elimination independent of quaternion code.
    w = [[n for m in row for n in block(m)[k]] for row in mat for k in range(4)]
    p = 0
    for j in range(len(w[0])):
        cand = [i for i in range(p, len(w)) if w[i][j]]
        if cand:
            i = cand[-1]
            w[p], w[i] = w[i], w[p]
            for i in range(p+1, len(w)):
                m = F(w[i][j], w[p][j])
                w[i] = [x - m*y for x, y in zip(w[i], w[p])]
            p += 1
    return p


def cyc(row):
    return list(zip(row, row[1:]+row[:1]))


def surface(faces):
    darts = collections.Counter(z for f in faces for z in cyc(f))
    need(all(len(f) == len(set(f)) == 4 for f in faces), "embedded quadrilaterals")
    need(all(n == 1 and darts[y, x] == 1 for (x, y), n in darts.items()), "two opposite darts")
    adj = {x: set(y for (a, y) in darts if a == x) for x, unused in darts}
    for v, neighbors in adj.items():
        turn = {}
        for f in faces:
            if v in f:
                k = f.index(v)
                turn[f[k-1]] = f[(k+1) % 4]
        walk, w = set(), min(neighbors)
        while w not in walk:
            walk.add(w)
            w = turn[w]
        need(walk == neighbors, "single vertex link")
    vertices = list(adj)
    colors = {vertices[0]: 0}
    todo = vertices[:1]
    while todo:
        x = todo.pop()
        for y in adj[x]:
            if y not in colors:
                colors[y] = 1-colors[x]
                todo.append(y)
            need(colors[x] != colors[y], "proper coloring")
    need(len(colors) == len(adj), "connected")
    need(len(adj) - len(darts)//2 + len(faces) == 0, "torus Euler characteristic")
    return adj, colors


def cell_draw(kind):
    # Fijavz et al. author preprint Fig.3. Upper/lower case = identified boundary copies.
    rim = 'APBqcrbpaRCQ'
    coords = [(2, 0), (4, 0), (6, 0), (8, 2), (8, 4), (8, 6)]
    coords += [(6, 8), (4, 8), (2, 8), (0, 6), (0, 4), (0, 2)]
    xy = dict(zip(rim, coords))
    if kind == 1:
        xy.update(D=(3, 4), S=(5, 5))
        es = 'QD PD RD DS Pc cS aS bS'
    elif kind == 2:
        xy.update(D=(4, 3), S=(3, 5))
        es = 'QD PD Dr DS CS aS bS Pc'
    elif kind in (3, 4):
        xy.update(S=(3, 4), T=(6, 4))
        es = 'AS AT Pc CS Sb cT Tb'
        if kind == 3:
            xy.update(U=(2, 6))
            es += ' CU Ua Ub'
        else:
            xy.update(D=(2, 6))
            es += ' RD Dp DS'
    else:
        xy.update(D=(4, 2), E=(4, 6), S=(2, 4), T=(6, 4))
        es = 'QD PD BT cT rE pE aS CS SD DT TE ES'
    edges = cyc(rim) + [tuple(e) for e in es.split()]
    neighbors = {x: [] for x in xy}
    for a, b in edges:
        neighbors[a].append(b)
        neighbors[b].append(a)

    def compare(o, a, b):
        u, v = xy[a][0]-xy[o][0], xy[a][1]-xy[o][1]
        s, t = xy[b][0]-xy[o][0], xy[b][1]-xy[o][1]
        half = int(v < 0 or (v == 0 and u < 0))
        other = int(t < 0 or (t == 0 and s < 0))
        return (half-other) if half != other else (v*s-u*t)

    for x in neighbors:
        neighbors[x].sort(key=functools.cmp_to_key(functools.partial(compare, x)))
    remaining = set((a, b) for a in neighbors for b in neighbors[a])
    faces = []
    while remaining:
        a, b = min(remaining)
        loop = []
        while (a, b) in remaining:
            loop.append(a)
            remaining.remove((a, b))
            ns = neighbors[b]
            a, b = b, ns[(ns.index(a)-1) % len(ns)]
        if len(loop) != 12:
            faces.append(''.join(loop).upper())
    faces.append('AQBR')
    return faces


def izfaces(shift):
    # Izosimov Fig.10: staggered diamonds; vertical seam shifted for (b).
    def lab(x, y):
        x = (x + shift*(y//4)) % 4
        y %= 4
        if not y % 2:
            return (x-1)//2 + 2*(y//2)
        return 10 + x//2 + 2*(y//2)

    result = []
    for y in range(4):
        for x in range(y % 2, 4, 2):
            f = [lab(x-1, y), lab(x, y-1), lab(x+1, y), lab(x, y+1)]
            result.append(f if f[0] < 10 else f[1:]+f[:1])
    return result


def degree_rows(adj, black, white):
    return [''.join(str(i) for i, w in enumerate(white) if w in adj[b]) for b in black]


def facekey(faces, reverse=False):
    cycles = [tuple(reversed(f)) if reverse else tuple(f) for f in faces]
    return frozenset(min(r[j:]+r[:j] for j in range(4)) for r in cycles)


def embeddings():
    models = [izfaces(s) for s in (0, 2)]
    targets = [{facekey(f), facekey(f, True)} for f in models]
    hits = []
    for k in (1, 2):
        faces = cell_draw(k)
        match = set()
        for bs in itertools.permutations(range(4)):
            for ws in itertools.permutations(range(10, 14)):
                labels = dict(zip('ABCDPQRS', bs+ws))
                code = facekey([[labels[v] for v in f] for f in faces])
                match.update(i for i in (0, 1) if code in targets[i])
        hits.append(sorted(match))
    need(sorted(hits) == [[0], [1]], "two inequivalent oriented maps up to global reversal")
    return hits


def topology():
    signatures = []
    expected = [('ABCD', 'PQRS', 8), ('ABCD', 'PQRS', 8), ('ABC', 'PQRSTU', 9),
                ('ABCD', 'PQRST', 9), ('ABCDE', 'PQRST', 10)]
    for k, (bl, wh, size) in enumerate(expected, 1):
        faces = cell_draw(k)
        adj, unused = surface(faces)
        neighborhoods = degree_rows(adj, bl, wh)
        need(set(adj) == set(bl+wh) and len(adj) == size, "figure vertex colors")
        need(all(set(adj[x]) <= set(wh) for x in bl), "figure bipartition")
        need(min(max(len(adj[x]) for x in bl), max(len(adj[x]) for x in wh)) <= 4, "HGT side")
        if k <= 3:
            need(all(len(s) == len(wh) for s in neighborhoods), "complete bipartite core")
        if k == 4:
            need(neighborhoods == ['01234', '01234', '01234', '023'], "T4 degrees and edges")
        if k == 5:
            need(neighborhoods == ['0123', '0124', '1234', '0134', '0234'], "T5 edges")
        signatures.append(','.join(neighborhoods))
    return signatures


def schemes():
    # Letters are generators of a free group, lower-case inverses, 1 empty.
    u = ['111B', '1b11', 'AA1B', '1baa']
    v = ['1AA1', '1bb1', '1A1B', '1b1a']
    return u, v


def wordface(f, words):
    items = []
    for x, y in cyc(f):
        if x < 10:
            c = words[x][y-10]
        else:
            c = words[y][x-10].swapcase()
        if c != '1':
            if items and items[-1] == c.swapcase():
                items.pop()
            else:
                items.append(c)
    return ''.join(items)


def hol(f, mat):
    out = O
    for x, y in cyc(f):
        edge = mat[x][y-10] if x < 10 else inv(mat[y][x-10])
        need(edge != Z, "actual edge unit")
        out = mul(out, edge)
    return out


def split(faces, offset):
    turn = {}
    for f in faces:
        if 3 in f:
            p = f.index(3)
            turn[f[p-1]] = f[(p+1) % 4]
    start = min(turn)
    if offset:
        start = turn[start]
    middle = turn[start]
    finish = turn[middle]
    result = []
    for f in faces:
        g = f[:]
        if 3 in f and f[f.index(3)-1] in (start, middle):
            g[f.index(3)] = 4
        result.append(g)
    result.append([3, finish, 4, start])
    return result


def pappus_overlap():
    # Izosimov Fig.9 read clockwise. Here 0..4 are ell_1..ell_5; 10..13 are A_1..A_4.
    fig = [[11, 4, 10, 3], [11, 1, 13, 4], [11, 3, 12, 0], [10, 4, 13, 0], [10, 1, 12, 3],
           [10, 0, 12, 2], [10, 2, 13, 1], [11, 2, 12, 1], [11, 0, 13, 2]]
    surface(fig)
    targets = {facekey(fig), facekey(fig, True)}
    names = (0, 1, 2, 3, 4, 10, 11, 12, 13)
    hits = []
    for shift in (0, 2):
        for off in (0, 1):
            fs = split(izfaces(shift), off)
            count = 0
            for a in itertools.permutations(range(3)):
                for b in itertools.permutations((3, 4)):
                    for c in itertools.permutations(range(10, 14)):
                        labels = dict(zip(names, a+b+c))
                        key = facekey([[labels[v] for v in f] for f in fs])
                        count += key in targets
            hits.append(count)
    need(hits == [4, 4, 0, 0], "Example 6.1 dual Pappus collision on both U splits only")
    return hits


def verify_split(faces, m, h, offset):
    expanded = split(faces, offset)
    adj, unused = surface(expanded)
    need(len(adj[3]) == len(adj[4]) == 3 and len(adj) == 9, "balanced split")
    after = [[3 if x == 4 else x for x in f] for f in expanded[:-1]]
    need(after == faces and len(set(3 if x == 4 else x for x in expanded[-1])) == 3, "contraction")
    cloned = m + [m[3][:]]
    source = [hol(f, m) for f in faces] + [O]
    need([hol(f, cloned) for f in expanded] == source, "copy-label expansion")
    mm = [r[:] for r in cloned]
    for i in (3, 4):
        j, = set(range(4)) - set(x-10 for x in adj[i])
        row = mm[i]
        row[j] = Z
        row[j] = neg(mul(dot(row, h), inv(h[j])))
        need(dot(row, h) == Z, "missing coordinate solved on right")
    need(qrank(mm) == 3 and blockrank(mm) == 12, "completed rank exactly three")
    need([hol(f, mm) for f in expanded] == source, "unique defect preserved")
    # Explicit P,L using first three columns as row coordinates. h_4 is a unit.
    last = [neg(mul(t, inv(h[-1]))) for t in h[:3]]
    ls = [[O if i == j else Z for i in range(3)] for j in range(3)] + [last]
    need(all(dot(row[:3], ls[j]) == row[j] for row in mm for j in range(4)), "rank-three witnesses")


def algebra():
    pairs = [(q(0, 1), q(0, 0, 1)), (q(1, 2, -1, 3), q(2, -1, 2, 1))]
    for a, b in pairs:
        ai, bi = inv(a), inv(b)
        need(mul(a, ai) == mul(ai, a) == mul(b, bi) == O, "inverse")
        need(ratprod(block(a), block(b)) == block(mul(a, b)), "Hamilton product vs matrix product")
        need(ratprod(block(b), block(a)) == block(mul(b, a)), "opposite matrix product")
        comm = mul(mul(mul(a, b), ai), bi)
        need(comm != O, "noncentral pair")
        t = mul(inv(add(a, neg(O))), add(b, neg(O)))
        hs = [(b, neg(b), neg(b), O), (neg(O), neg(t), t, O)]
        alphabet = {'1': O, 'A': a, 'B': b, 'a': ai, 'b': bi}
        for ix, words in enumerate(schemes()):
            m = [[alphabet[c] for c in s] for s in words]
            h = hs[ix]
            faces = izfaces(2*ix)
            adj, unused = surface(faces)
            need(all(len(v) == 4 for v in adj.values()), "K44")
            free = [wordface(f, words) for f in faces]
            need(free.count('') == 7 and free.count('ABab') == 1, "exact free facial words")
            obs = [hol(f, m) for f in faces]
            need(obs.count(O) == 7 and obs[free.index('ABab')] == comm, "one commutator face")
            need(qrank(m) == 4 and blockrank(m) == 16, "rank-four obstruction")
            need(qrank(m[:3]) == 3 and all(x != Z for x in h), "kernel support")
            need(all(dot(row, h) == Z for row in m[:3]) and dot(m[3], h) != Z, "common right kernel")
            if ix == 0:
                need(dot(m[3], h) == mul(add(O, neg(ai)), add(b, neg(O))), "U residual order")
            for off in (0, 1):
                verify_split(faces, m, h, off)
    # Regression checks for all exceptional branches, not a proof of a universal locus.
    g = q(1, 1, -1)
    for a, b in [(O, g), (g, O), (g, g), (g, inv(g)), (O, O), (q(2), q(3))]:
        alphabet = dict(zip('1ABab', (O, a, b, inv(a), inv(b))))
        for ix, words in enumerate(schemes()):
            mat = [[alphabet[c] for c in row] for row in words]
            singular = (a == O or b == O) if ix == 0 else (a == b or a == inv(b))
            rank = qrank(mat)
            need((rank < 4) == singular and blockrank(mat) == 4*rank, "singular branches")
    return len(pairs)


def wall():
    rows = ['1111', '1121', '1112', '1210']
    m = [[q(int(v)) for v in row] for row in rows]
    h = (O, neg(O), Z, Z)
    need(qrank(m[:3]) == 3 and blockrank(m[:3]) == 12, "wall row rank")
    need(all(dot(r, h) == Z for r in m[:3]), "wall unique right kernel")
    need(h[-1] == Z and dot(m[-1], h) == neg(O), "universal wall coefficient and constant")
    # Exact graph peeling, not a submatrix rank inference.
    sets = {x: set() for x in range(8)}
    for i in range(4):
        for j in range(4):
            if (i, j) != (3, 3):
                sets[i].add(j+4)
                sets[j+4].add(i)
    peak = 0
    while sets:
        v = min(sets, key=lambda x: len(sets[x]))
        peak = max(peak, len(sets[v]))
        for u in sets.pop(v):
            sets[u].remove(v)
    need(peak == 3, "wall degeneracy")


def bounds():
    ks = []
    for g in range(1, 21):
        k = 2 + math.isqrt(4*g)
        n = 2*k - 2
        ds = [d for d in range(4, 51) if 2*d*(d-4) <= 8*(g-1)]
        need(max(ds) == k and (n+1) == 2*max(ds)-1, "genus dimension formula")
        ks.append(k)
    need(ks == [4, 4, 5, 6, 6, 6, 7, 7, 8, 8, 8, 8, 9, 9, 9, 10, 10, 10, 10, 10], "integer table")
    return ks


def run():
    return topology(), embeddings(), algebra(), wall(), bounds()


# -- physical source mutation catalog --
MUT = [
    ('a*e - b*f - c*g - d*h', 'a*e + b*f - c*g - d*h'),
    ('a*f + b*e + c*h - d*g', 'a*f + b*e - c*h - d*g'),
    ('a*g - b*h + c*e + d*f', 'a*g + b*h + c*e + d*f'),
    ('a*h + b*g - c*f + d*e', 'a*h - b*g - c*f + d*e'),
    ('sum(a*a for a in x)', 'sum(a*a for a in x) + 1'),
    ('(x[0], -x[1], -x[2], -x[3])', '(x[0], x[1], -x[2], -x[3])'),
    ('(mul(a, b) for a, b in zip(row, col))', '(mul(b, a) for a, b in zip(row, col))'),
    ('[mul(u, z) for z in t[rank]]', '[mul(z, u) for z in t[rank]]'),
    ('neg(mul(u, y))', 'neg(mul(y, u))'),
    ('(b, a, -d, c)', '(b, a, d, c)'),
    ('(c, d, a, -b)', '(c, d, a, b)'),
    ('(d, -c, b, a)', '(d, c, b, a)'),
    ('x - m*y for x, y in zip(w[i], w[p])', 'x + m*y for x, y in zip(w[i], w[p])'),
    ('xy.update(D=(3, 4), S=(5, 5))', 'xy.update(D=(7, 7), S=(5, 5))'),
    ("bS Pc'", "bS qC'"),
    ("' CU Ua Ub'", "' CU Ua Uq'"),
    ("' RD Dp DS'", "' RD Dp DT'"),
    ("CS SD DT TE ES'", "CS SD DE TE ES'"),
    ("faces.append('AQBR')", "faces.append('AQBP')"),
    ('shift*(y//4)', 'shift*(y//2)'),
    ('(x-1)//2 + 2*(y//2)', '(x-1)//2 + 2*(y//3)'),
    ("'111B', '1b11'", "'111A', '1b11'"),
    ("'1b11', 'AA1B'", "'1B11', 'AA1B'"),
    ("'AA1B', '1baa'", "'AA1b', '1baa'"),
    ("'1AA1', '1bb1'", "'1Aa1', '1bb1'"),
    ("'1bb1', '1A1B'", "'1bB1', '1A1B'"),
    ("'1A1B', '1b1a'", "'1A1B', '1b1A'"),
    ('mul(out, edge)', 'mul(edge, out)'),
    ('in (start, middle):', 'in (start, finish):'),
    ('[3, finish, 4, start]', '[3, start, 4, finish]'),
    ('neg(mul(dot(row, h), inv(h[j])))', 'neg(mul(inv(h[j]), dot(row, h)))'),
    ('neg(mul(t, inv(h[-1])))', 'mul(t, inv(h[-1]))'),
    ('inv(add(a, neg(O))), add(b, neg(O))', 'add(b, neg(O)), inv(add(a, neg(O)))'),
    ('(b, neg(b), neg(b), O)', '(b, b, neg(b), O)'),
    ('(neg(O), neg(t), t, O)', '(O, neg(t), t, O)'),
    ("'1111', '1121', '1112'", "'1111', '1111', '1112'"),
    ("'1112', '1210'", "'1112', '1110'"),
    ('h = (O, neg(O), Z, Z)', 'h = (O, neg(O), O, Z)'),
    ('(i, j) != (3, 3)', '(i, j) != (4, 4)'),
    ('2 + math.isqrt(4*g)', '2 + 2*math.isqrt(g)'),
    ('n = 2*k - 2', 'n = 2*k - 1'),
    ('2*d*(d-4) <= 8*(g-1)', '2*d*(d-4) <= 8*g'),
]


def flags():
    f = sys.flags
    return '%d,%d,%d' % (f.dont_write_bytecode, f.no_site, f.optimize)


def main():
    if len(sys.argv) == 3 and sys.argv[1] == '--physical':
        if sys.argv[2] != flags():
            print('FLAG-ERROR')
            return 23
        try:
            run()
        except MathFailure as exc:
            print('MATH-FAIL ' + flags() + ' ' + str(exc))
            return 9
        print('SURVIVED')
        return 0
    src = Path(__file__).read_bytes()
    code = src.decode('ascii')
    if (b'\r' in src or not src.endswith(b'\n') or src.startswith(b'#!') or
            max(map(len, code.splitlines())) > 115 or ('bit' + '_count') in code):
        raise ValueError('source gate')
    bad = (ast.Assert, getattr(ast, "Di"+"v"))
    if any(isinstance(n, bad) or (isinstance(n, ast.Constant) and isinstance(n.value, float))
           for n in ast.walk(ast.parse(code))):
        raise ValueError('AST gate')
    rows, match, pairs, unused, ks = run()
    origin, sep, tail = code.partition('# -- physical source mutation catalog --')
    opts = ['-B'] if sys.flags.dont_write_bytecode else []
    if sys.flags.no_site:
        opts.append('-S')
    if sys.flags.optimize:
        opts.append('-' + 'O'*sys.flags.optimize)
    with tempfile.TemporaryDirectory() as dr:
        for i, (old, new) in enumerate(MUT):
            if origin.count(old) != 1 or old == new or '\n' in old+new:
                raise ValueError('ambiguous mutation %d' % (i+1))
            altered = origin.replace(old, new, 1) + sep + tail
            if sum(x != y for x, y in zip(code.splitlines(), altered.splitlines())) != 1:
                raise ValueError('nonphysical mutation')
            name = Path(dr, 'mut_%02d.py' % (i+1))
            name.write_bytes(altered.encode('ascii'))
            cmd = [sys.executable] + opts + [str(name), '--physical', flags()]
            p = subprocess.run(cmd, capture_output=True, timeout=60)
            expected = ('MATH-FAIL ' + flags() + ' ').encode('ascii')
            if p.returncode != 9 or p.stderr or not p.stdout.startswith(expected) or p.stdout.count(b'\n') != 1:
                print('INVALID MUTANT', i+1, p.returncode, p.stdout[:160], p.stderr[-300:])
                return 1
    print('FIG3 rows T1-T5:', ' | '.join(rows))
    print('Fig10(a,b) matched to T1,T2:', match)
    print('Fig9 dual vs U0,U1,V0,V1, all isomorphisms:', pappus_overlap())
    print('Q-rational exact noncommuting pairs:', pairs, '; completed splits: 8; block ranks: 16 -> 12')
    print('Free facial words: 7 empty, 1 ABab per model; wall: coefficient 0, residual -1')
    print('k(1..20):', *ks)
    print('uniform n(1..20):', *(2*k-2 for k in ks))
    print('Native child flags verified; mathematical physical mutants killed: %d/%d' % (len(MUT), len(MUT)))
    return 0


if __name__ == '__main__':
    sys.exit(main())
