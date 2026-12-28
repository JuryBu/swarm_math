"""Exact certificates for two failures of descent/propagation."""
import ast
from collections import Counter
from itertools import permutations, product
from pathlib import Path
import subprocess
import sys
import tempfile


def check(test, msg):
    if not test:
        raise ValueError(msg)


def mul(s, t):
    return tuple(s[j] for j in t)


def inv(s):
    return tuple(s.index(j) for j in range(len(s)))


def conj(s, t):
    return mul(mul(s, t), inv(s))


def partition(n):
    def visit(labels, top):
        if len(labels) == n:
            yield labels
        else:
            for k in range(top + 2):
                yield from visit(labels + (k,), max(k, top))
    yield from visit((0,), 0)


def congr(tab):
    ans = []
    for f in partition(len(tab)):
        out = {}
        for a, b in product(range(len(f)), repeat=2):
            key = f[a], f[b]
            val = f[tab[a][b]]
            if out.setdefault(key, val) != val:
                break
        else:
            ans.append(f)
    return ans


def tab_for(cls):
    return [[cls.index(conj(a, b)) for b in cls] for a in cls]


def octa():
    s4 = tuple(permutations(range(4)))
    g = (1, 2, 3, 0)
    t = (1, 0, 2, 3)
    x = sorted({conj(a, g) for a in s4})
    y = sorted({conj(a, t) for a in s4})
    check(len(x) == len(y) == 6, 'conjugacy sizes')
    op = tab_for(x)
    check(len(set(map(tuple, op))) == 6, 'faithful rows')
    check(len(list(partition(6))) == 203, 'Bell count')
    for cls in (x, y):
        table = tab_for(cls)
        fs = congr(table)
        check(sorted(max(f) + 1 for f in fs) == [1, 3, 6], 'complete quotients')
        f = next(f for f in fs if max(f) == 2)
        for a, b in product(range(6), repeat=2):
            check(f[table[a][b]] == (2 * f[a] - f[b]) % 3, 'dihedral table')
            if cls == x:
                check((f[a] == f[b]) == (cls[b] in (cls[a], inv(cls[a]))), 'antipodes')
    fs = congr(op)
    f = next(f for f in fs if max(f) == 2)
    sec = [next(a for a in s4 if conj(a, g) == b) for b in x]
    roots = [tuple(range(4)), g, mul(g, g), inv(g)]
    q = [[roots.index(mul(mul(inv(sec[op[a][b]]), x[a]), sec[b])) for b in range(6)] for a in range(6)]
    for a, b, d in product(range(6), repeat=3):
        left = q[a][op[b][d]] + q[b][d]
        right = q[op[a][b]][op[a][d]] + q[a][d]
        check((left - right) % 4 == 0, 'character cocycle')
    for a in range(6):
        check(q[a][a] == 1, 'direct loop')
        check(q[a][x.index(inv(x[a]))] == 3, 'inverse loop')
    traces = []
    for degree in (1, 2, 3):
        counts = [0] * 4
        for a, b in product(range(6), repeat=2):
            i, j, z = a, b, 0
            for step in range(degree):
                z += q[i][j]
                i, j = op[i][j], i
            if (i, j) == (a, b):
                counts[z % 4] += 1
        traces.append(counts)
    check(traces == [[0, 6, 0, 0], [0, 0, 12, 0], [0, 24, 0, 6]], 'braid traces')
    def parity(s):
        return sum(s[i] > s[j] for i in range(4) for j in range(i + 1, 4)) % 2
    signs = list(map(parity, sec))
    slots = {}
    for a, b in product(range(6), repeat=2):
        quad = q[a][b] % 2
        gauge = (quad + signs[b] - signs[op[a][b]]) % 2
        check(gauge == 1, 'sign extension')
        slots.setdefault((f[a], f[b]), set()).add(quad)
    check(any(len(v) == 2 for v in slots.values()), 'not a literal pullback')
    check(len({tuple(row) for row in op}) == len(x), 'distinct operator permutations')
    return 'S4: 203 partitions per rack; quotients 1/3/6; 216 cocycle triples; loop exponents 1/3'


def norm(m):
    v = tuple(z % 31 for z in m)
    return min(v, tuple(-z % 31 for z in v))


def mm(v, w):
    a, b, c, d = v
    e, f, g, h = w
    return norm((a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h))


def mi(v):
    a, b, c, d = v
    return norm((d, -b, -c, a))


def mc(v, w):
    return mm(mm(v, w), mi(v))


ONE = (1, 0, 0, 1)
U = (1, 1, 0, 1)
K = (0, 1, 30, 27)


def powers(v):
    out = [ONE]
    w = v
    while w != ONE:
        check(len(out) <= 32 and w not in out, 'projective order bound')
        out.append(w)
        w = mm(w, v)
    return out


def matrices():
    group = set()
    for a, b in product(range(31), repeat=2):
        if a:
            ai = pow(a, -1, 31)
            for c in range(31):
                d = (1 + b * c) * ai % 31
                group.add(norm((a, b, c, d)))
        elif b:
            c = -pow(b, -1, 31) % 31
            for d in range(31):
                group.add(norm((a, b, c, d)))
    return group


def matrix_case():
    group = matrices()
    check(len(group) == 14880, 'group size')
    check(all((a * d - b * c) % 31 == 1 for a, b, c, d in group), 'det one')
    check(all(mm(v, mi(v)) == ONE for v in group), 'projective inverse')
    check(len(powers(K)) == 16 and len(powers(U)) == 31, 'labels')
    j = powers(K)[8]
    prime_reps = [j, norm((0, -1, 1, 1)), norm((0, -1, 1, 12)), U]
    # For odd p, p^2 does not divide the group order. Sylow covers all lines.
    norms = []
    for v, p in zip(prime_reps, (2, 3, 5, 31)):
        vs = set(powers(v))
        check(len(vs) == p, 'prime generator')
        n = sum(mc(h, v) in vs for h in group)
        norms.append(n)
    check(norms == [32, 30, 30, 465], 'line normalizers')
    invol = {v for v in group if mm(v, v) == ONE and v != ONE}
    orbit = {mc(h, j) for h in group}
    check(orbit == invol and len(orbit) == 465, 'one involution class')
    cj = {v for v in group if mm(j, v) == mm(v, j)}
    fours = {frozenset((ONE, j, h, mm(j, h))) for h in cj & invol if h != j}
    check(len(fours) == 8, 'Klein four through one involution')
    for f in fours:
        cc = {v for v in cj if all(mm(v, a) == mm(a, v) for a in f)}
        check(cc == f and len(f) == 4, 'Klein centralizer')
    us = set(powers(U))
    bor = {h for h in group if mc(h, U) in us}
    check(len(bor) == 465 and 465 % 31 == 0 and 465 % (31 * 31) != 0, 'unique normal Sylow')
    return 'PSL2(31): 14880 matrices; line normalizers 32/30/30/465; 465 involutions; 8 four-groups locally'


def wreath(v, w):
    a, s = v
    b, t = w
    si = inv(s)
    return tuple(mm(a[i], b[si[i]]) for i in range(5)), mul(s, t)


def wi(v):
    a, s = v
    return tuple(mi(a[s[i]]) for i in range(5)), inv(s)


def blocks():
    rng = tuple(range(5))
    rot = tuple((i + 1) % 5 for i in rng)
    ref = tuple(-i % 5 for i in rng)
    lift = ((U, K, K, ONE, ONE), ref)
    ident = ((ONE,) * 5, rng)
    check(wreath(lift, wi(lift)) == ident, 'wreath inverse')
    square = wreath(lift, lift)
    check(square == ((mm(U, U), K, K, K, K), rng), 'cycle products')
    group = [tuple((a + s * i) % 5 for i in rng) for a in rng for s in (1, -1)]
    refs = sorted({conj(s, ref) for s in group})
    check(len(group) == 10 and len(refs) == 5, 'dihedral order and class')
    for mask in range(1, 1 << 5):
        sub = {j for j in rng if mask & (1 << j)}
        closed = all(refs.index(conj(refs[a], refs[b])) in sub for a in sub for b in sub)
        check(closed == (len(sub) in (1, 5)), 'all reflection subracks')
    for s in group:
        for h in ((ONE,) * 5, (U, K, ONE, mi(U), mi(K))):
            z = wreath(wreath((h, s), lift), wi((h, s)))
            b, pos = z
            zz, top = wreath(z, z)
            check(top == rng, 'square in base')
            for i in rng:
                if i == pos[i]:
                    check(len(powers(b[i])) == 31, 'fixed label')
                else:
                    check(len(powers(zz[i])) == 16, 'moving label')
    check(len(set(mul(rot, s) for s in group)) == 10, 'rotation')
    return 'D10: 31 nonempty subsets; only 5 singletons and full class; wreath labels at 1+2+2 vertices'


PARTS = {'octa': octa, 'matrix': matrix_case, 'blocks': blocks}


def presentation(op, extra):
    n = len(op)
    non_diag = [(a, b) for a, b in product(range(n), repeat=2) if a != b]
    seen = {0}
    tree = set()
    while len(seen) < n:
        e = next((a, b) for a, b in non_diag if b in seen and op[a][b] not in seen)
        tree.add(e)
        seen.add(op[e[0]][e[1]])
    free = [e for e in non_diag if e not in tree]
    rows = []
    for a, b, d in product(range(n), repeat=3):
        r = Counter(((a, op[b][d]), (b, d)))
        r.subtract(((op[a][b], op[a][d]), (a, d)))
        rows.append([r[e] for e in free])
    if extra:
        e = next(e for e in non_diag if op[e[0]][e[1]] == e[1])
        rows.append([int(k == e) for k in free])
    count = 0
    while True:
        pivot = next(((i, j) for i, row in enumerate(rows) for j, a in enumerate(row) if abs(a) == 1), None)
        if pivot is None:
            break
        i, j = pivot
        lead = rows.pop(i)
        for row in rows:
            k = row[j] * lead[j]
            row[:] = [b - k * a for a, b in zip(lead, row)]
            row.pop(j)
        count += 1
    return len(free), count, sorted({abs(a) for row in rows for a in row if a})


def classes():
    s4 = tuple(permutations(range(4)))
    x = sorted({conj(a, (1, 2, 3, 0)) for a in s4})
    d = [[(2 * a - b) % 3 for b in range(3)] for a in range(3)]
    return [presentation(d, False), presentation(tab_for(x), False), presentation(tab_for(x), True)]


def reduced(word):
    res = []
    for a in word:
        if res and res[-1] == -a:
            res.pop()
        else:
            res.append(a)
    while len(res) > 1 and res[0] == -res[-1]:
        res = res[1:-1]
    return tuple(res)


def negative(w):
    return tuple(-a for a in reversed(w))


def nonabelian(op, extra):
    n = len(op)
    edges = [(a, b) for a, b in product(range(n), repeat=2) if b != a]
    reached, tree = {0}, set()
    while len(reached) < n:
        a, b = next((a, b) for a, b in edges if b in reached and op[a][b] not in reached)
        tree.add((a, b))
        reached.add(op[a][b])
    ids = {e: i + 1 for i, e in enumerate(e for e in edges if e not in tree)}
    free = set(ids.values())
    words = []
    for a, b, d in product(range(n), repeat=3):
        seq = [(1, (a, op[b][d])), (1, (b, d)), (-1, (a, d)), (-1, (op[a][b], op[a][d]))]
        words.append(reduced(s * ids[e] for s, e in seq if e in ids))
    if extra:
        e = next(e for e in edges if op[e[0]][e[1]] == e[1])
        words.append((ids[e],))
    while True:
        cut = next(((w, i, abs(t)) for w in words for i, t in enumerate(w)
                    if sum(abs(c) == abs(t) for c in w) == 1), None)
        if cut is None:
            break
        w, i, var = cut
        # w = A x^e B; hence x = A^-1 B^-1 if e=1, otherwise x = B A.
        img = negative(w[:i]) + negative(w[i + 1:])
        if w[i] < 0:
            img = negative(img)
        def subst(row):
            return reduced(c for t in row for c in (img if t == var else negative(img) if t == -var else (t,)))
        words = [subst(row) for row in words]
        free.remove(var)
    return sorted(free), sorted(set(w for w in words if w))


def free_group_case():
    x = sorted({conj(s, (1, 2, 3, 0)) for s in permutations(range(4))})
    d = [[(2 * a - b) % 3 for b in range(3)] for a in range(3)]
    check(nonabelian(d, False) == ([], []), 'base normalized group trivial')
    wanted = ([16], [(-16,) * 4, (16,) * 4])
    check(nonabelian(tab_for(x), False) == wanted, 'octahedron nonabelian presentation')
    check(nonabelian(tab_for(x), True) == ([], []), 'identify one antipodal loop')
    return 'Nonabelian Tietze elimination: 4/4, 24/25 leaving C4, 25/25 after loop equality'


def homology():
    check(classes() == [(4, 4, []), (25, 24, [4]), (25, 25, [])], 'gauge quotient')
    return 'Integral normalized presentation: R3=0; octahedron=C4; identifying the two loops gives 0'


def exceptionals():
    sizes = []
    for p, k in ((3, 2), (5, 2), (5, 3), (7, 3), (7, 5)):
        op = [[((1 - k) * a + k * b) % p for b in range(p)] for a in range(p)]
        sizes.append(sorted(max(f) + 1 for f in congr(op)))
    # Multiply by the residue of T in F2[T] modulo T^2+T+1.
    tw = (0, 2, 3, 1)
    op4 = [[a ^ tw[a ^ b] for b in range(4)] for a in range(4)]
    sizes.append(sorted(max(f) + 1 for f in congr(op4)))
    check(sizes == [[1, 3], [1, 5], [1, 5], [1, 7], [1, 7], [1, 4]], 'six affine quotients')
    return 'Six affine exceptions simple; both S4 exceptions have only proper nontrivial quotient R3'


PARTS['homology'] = homology
PARTS['exceptionals'] = exceptionals
PARTS['freegroup'] = free_group_case
# group, unique source fragment, replacement; replacements touch one physical source line.
MUTATIONS = (
    ('octa', 'g = (1, 2, 3, 0)', 'g = (1, 0, 2, 3)'),
    ('octa', 't = (1, 0, 2, 3)', 't = (1, 0, 3, 2)'),
    ('octa', 'range(top + 2)', 'range(top + 1)'),
    ('octa', '(k,), max(k, top)', '(k,), top'),
    ('octa', 'key = f[a], f[b]', 'key = f[a], f[a]'),
    ('octa', 'val = f[tab[a][b]]', 'val = f[b]'),
    ('octa', '[1, 3, 6]', '[1, 2, 6]'),
    ('octa', '2 * f[a] - f[b]', 'f[b] - f[a]'),
    ('octa', 'q[a][a] == 1', 'q[a][a] == 3'),
    ('octa', 'q[a][x.index(inv(x[a]))] == 3', 'q[a][x.index(inv(x[a]))] == 1'),
    ('octa', 'z += q[i][j]', 'z += 1'),
    ('octa', 'i, j = op[i][j], i', 'i, j = j, i'),
    ('octa', 'quad = q[a][b] % 2', 'quad = 1'),
    ('octa', 'quad + signs[b] - signs[op[a][b]]', 'quad + signs[b] - signs[b]'),
    ('octa', 'q[op[a][b]][op[a][d]]', 'q[op[b][a]][op[a][d]]'),
    ('matrix', 'ai = pow(a, -1, 31)', 'ai = pow(a, 1, 31)'),
    ('matrix', '(1 + b * c) * ai', '(1 - b * c) * ai'),
    ('matrix', 'c = -pow(b, -1, 31)', 'c = pow(b, -1, 31)'),
    ('matrix', 'd, -b, -c, a', 'd, b, -c, a'),
    ('matrix', 'K = (0, 1, 30, 27)', 'K = (0, 1, 30, 30)'),
    ('matrix', 'U = (1, 1, 0, 1)', 'U = (1, 0, 0, 1)'),
    ('matrix', 'j = powers(K)[8]', 'j = powers(K)[4]'),
    ('matrix', '1, 12)), U]', '1, 1)), U]'),
    ('matrix', 'mc(h, v) in vs for h', 'mc(h, v) == v for h'),
    ('matrix', '[32, 30, 30, 465]', '[16, 30, 30, 465]'),
    ('matrix', 'mm(v, v) == ONE and v != ONE', 'mm(v, v) == ONE'),
    ('matrix', 'len(fours) == 8', 'len(fours) == 16'),
    ('matrix', 'all(mm(v, a) == mm(a, v) for a in f)', 'any(mm(v, a) == mm(a, v) for a in f)'),
    ('blocks', '((U, K, K, ONE, ONE), ref)', '((U, K, ONE, ONE, ONE), ref)'),
    ('blocks', 'tuple(-i % 5 for i in rng)', 'tuple((1 - i) % 5 for i in rng)'),
    ('blocks', 'b[si[i]]', 'b[i]'),
    ('blocks', 'mi(a[s[i]])', 'mi(a[i])'),
    ('blocks', 'len(sub) in (1, 5)', 'len(sub) in (1, 2, 5)'),
    ('blocks', 'len(powers(b[i])) == 31', 'len(powers(b[i])) == 16'),
    ('blocks', 'len(powers(zz[i])) == 16', 'len(powers(zz[i])) == 31'),
    ('homology', 'r.subtract(((op[a][b], op[a][d]), (a, d)))', 'r.subtract(((op[a][b], d), (a, d)))'),
    ('homology', 'if a != b]', 'if True]'),
    ('homology', 'seen.add(op[e[0]][e[1]])', 'seen.update(range(n))'),
    ('homology', 'int(k == e)', 'int(k != e)'),
    ('homology', '(25, 24, [4])', '(25, 24, [2])'),
    ('freegroup', 'negative(w[:i]) + negative(w[i + 1:])', 'w[:i] + w[i + 1:]'),
    ('freegroup', '[(-16,) * 4, (16,) * 4]', '[(-16,) * 2, (16,) * 2]'),
    ('freegroup', 'words.append((ids[e],))', 'words.append((ids[e],) * 4)'),
    ('freegroup', '(-1, (op[a][b], op[a][d]))', '(1, (op[a][b], op[a][d]))'),
)


def source_gate(s):
    check(s.isascii() and '\r' not in s and s.endswith('\n'), 'source encoding')
    check(not s.startswith('#!') and max(map(len, s.splitlines())) <= 115, 'source format')
    for t in ast.walk(ast.parse(s)):
        check(type(t).__name__ not in ('Div', 'Assert'), 'syntax gate')
        check(not isinstance(t, ast.Constant) or type(t.value).__name__ != 'fl' + 'oat', 'constant gate')
        check(not isinstance(t, ast.Attribute) or t.attr != 'bit_' + 'count', 'method gate')


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    if len(sys.argv) == 3:
        check(sys.flags.no_site and sys.dont_write_bytecode, 'child isolation')
        check(sys.flags.optimize == int(sys.argv[2]), 'child optimization')
        try:
            PARTS[sys.argv[1]]()
        except ValueError as error:
            print('Rejected:', error)
            return 71
        return 0
    for f in PARTS.values():
        print(f())
    src = Path(__file__).read_bytes().decode('ascii')
    source_gate(src)
    head, tail = src.split('\nMUTATIONS = ', 1)
    flags = ['-B', '-S'] + ['-O'] * sys.flags.optimize
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp, 'candidate.py')
        for idx, (part, old, new) in enumerate(MUTATIONS, 1):
            check(head.count(old) == 1, 'nonunique mutation ' + str(idx))
            mutant = head.replace(old, new) + '\nMUTATIONS = ' + tail
            compile(mutant, str(path), 'exec')
            path.write_bytes(mutant.encode('ascii'))
            cmd = [sys.executable] + flags + [str(path), part, str(sys.flags.optimize)]
            r = subprocess.run(cmd, capture_output=True, timeout=30)
            check(r.returncode == 71 and r.stdout.startswith(b'Rejected:'), 'surviving mutation ' + str(idx))
    print('Physical single-line mathematical mutations rejected:', len(MUTATIONS))
    return 0


if __name__ == '__main__':
    sys.exit(main())
