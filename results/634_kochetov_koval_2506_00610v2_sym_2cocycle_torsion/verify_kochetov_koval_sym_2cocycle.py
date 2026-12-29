"""Exact replay of a finite support in the elementary abelian group of order 32768."""

import collections
import itertools
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class MathFail(Exception):
    pass


def eq(a, b):
    if a != b:
        raise MathFail()


def canon(s):
    t = tuple(sorted(s, key=abs))
    return t if t[0] > 0 else tuple(-x for x in t)


def cells():
    faces = set()
    for k in (1, 2, 3):
        for dom in itertools.combinations((1, 2, 3), k):
            for signs in itertools.product((-1, 1), repeat=k):
                faces.add(canon(x * y for x, y in zip(dom, signs)))
    return sorted(faces, key=lambda f: (len(f), f))


def neg(f):
    return tuple(-v for v in f)


def incl(f, g):
    return set(f) < set(g) or set(neg(f)) < set(g)


def edge(i, j):
    return (1 << i) ^ (1 << j)


def pair(x, y):
    return tuple(sorted((x, y)))


def tri(i, j, k):
    return pair(edge(i, j), edge(j, k))


def slots(a, b, c):
    return (pair(a, b), pair(a ^ b, c), pair(b, c), pair(a, b ^ c))


def relation(k):
    d = collections.Counter()
    for col, s in zip(k, (1, 1, -1, -1)):
        d[col] += s
    return {u: v for u, v in d.items() if v}


def bdy(c):
    d = collections.Counter()
    for f, coeff in c.items():
        for i in range(len(f)):
            d[f[:i] + f[i + 1:]] += (-1) ** i * coeff
    return {u: v for u, v in d.items() if v}


def smith(mat):
    """Unimodular Euclidean reduction, including a test on the entire trailing block."""
    a = [r[:] for r in mat]
    m = len(a)
    n = len(a[0]) if m else 0
    ans = []
    for k in range(min(m, n)):
        pos = next(((i, j) for i in range(k, m) for j in range(k, n) if a[i][j]), None)
        if pos is None:
            break
        i, j = pos
        a[k], a[i] = a[i], a[k]
        for r in a:
            r[k], r[j] = r[j], r[k]
        while True:
            i = next((v for v in range(k + 1, m) if a[v][k]), None)
            if i is not None:
                q = a[i][k] // a[k][k]
                a[i] = [x - q * y for x, y in zip(a[i], a[k])]
                if a[i][k]:
                    a[i], a[k] = a[k], a[i]
                continue
            j = next((v for v in range(k + 1, n) if a[k][v]), None)
            if j is not None:
                q = a[k][j] // a[k][k]
                for r in a:
                    r[j] -= q * r[k]
                if a[k][j]:
                    for r in a:
                        r[j], r[k] = r[k], r[j]
                continue
            i = next((v for v in range(k + 1, m) if any(x % a[k][k] for x in a[v][k + 1:])), None)
            if i is None:
                break
            a[k] = [x + y for x, y in zip(a[k], a[i])]
        ans.append(abs(a[k][k]))
    return ans


def clean(c):
    return {u: v for u, v in c.items() if v}


def dot(c, v):
    return sum(x * v.get(i, 0) for i, x in c.items())


def verify():
    f = cells()
    eq({v for t in f for v in t if len(t) == 1}, {1, 2, 3})
    eq(all(t[0] > 0 for t in f), True)
    eq([sum(len(t) == k for t in f) for k in (1, 2, 3)], [3, 6, 4])
    top, bot = 13, 14
    ids = {x: i for i, x in enumerate(f)}
    le = [(i, j) for i, x in enumerate(f) for j, y in enumerate(f) if incl(x, y)]
    le += [(i, v) for i in range(13) for v in (top, bot)]
    eq(len(le), 62)
    t3 = [(i, j, v) for i, j in le for k, v in le if k == j]
    t4 = [(i, j, k, w) for i, j, k in t3 for v, w in le if v == k]
    eq((len(t3), len(t4)), (96, 48))
    support = {tri(*t) for t in t3}
    eq(len(support), 96)
    parity = {}
    for i, j, k in t3:
        if k == top:
            parity[tri(i, j, k)] = int(not set(f[i]).issubset(f[j]))
    for i, j, k, l in t4:
        a, b, c = edge(i, j), edge(j, k), edge(k, l)
        left = pair(a, c)
        right = pair(b, a ^ c)
        support.update((left, right))
        parity[right] = (parity.get(tri(i, j, k), 0) + parity.get(tri(i, k, l), 0)) % 2
    eq(len(support), 192)
    eq(any(0 in k for k in support), False)
    cols = sorted(support)
    idx = {v: i for i, v in enumerate(cols)}
    # A nonzero cancelled relation uses identity pairs only (see paper).
    # Enumerate all triples with a defined left product, including their permutations.
    neighbors = collections.defaultdict(set)
    for a, b in support:
        neighbors[a].add(b)
        neighbors[b].add(a)
    walk = set()
    for a in neighbors.copy():
        for b in neighbors[a]:
            for c in neighbors.get(a ^ b, ()):
                walk.add((a, b, c))
    expected = set()
    for i, j, k, l in t4:
        expected.update(itertools.permutations((edge(i, j), edge(j, k), edge(k, l))))
    eq(walk, expected)
    eq(len(walk), 288)
    rows = set()
    for t in walk:
        s = slots(*t)
        eq(all(q in support for q in s), True)
        u = relation(s)
        eq(dot(u, parity) % 2, 0)
        r = tuple(u.get(k, 0) for k in cols)
        rows.add(max(r, tuple(-x for x in r)))
    eq(len(rows), 144)
    # The indicator is an associative commutative multiplication table:
    # both nonzero-parenthesization domains coincide; off-domain all values are zero.
    eq(walk, {(c, b, a) for a, b, c in walk})
    # Equator: x+ -> y+ -> x- along two signed edges; take its antipodal quotient.
    x, y = ids[(1,)], ids[(2,)]
    ep, em = ids[(1, 2)], ids[(1, -2)]
    z = {(x, ep): 1, (y, ep): -1, (y, em): 1, (x, em): -1}
    eq(bdy(z), {})
    disk = collections.Counter()
    for sx, sy in itertools.product((-1, 1), repeat=2):
        verts = (sx, 2 * sy, 3)
        for perm in itertools.permutations(range(3)):
            inv = sum(perm[i] > perm[j] for i, j in ((0, 1), (1, 2), (0, 2)))
            chain = tuple(ids[canon(verts[t] for t in perm[:k])] for k in (1, 2, 3))
            disk[chain] += sx * sy * (-1) ** inv
    eq(len(disk), 24)
    eq(bdy(disk), {k: 2 * v for k, v in z.items()})
    w = {tri(i, j, v): s * c for (i, j), c in z.items() for v, s in ((top, 1), (bot, -1))}
    eq(len(w), 8)
    eq(dot(w, parity) % 2, 1)
    twice = collections.Counter()
    for (i, j, k), c in disk.items():
        for v, s in ((top, -1), (bot, 1)):
            rel = relation(slots(edge(i, j), edge(j, k), edge(k, v)))
            for u, b in rel.items():
                twice[u] += s * c * b
    eq(clean(twice), {k: 2 * v for k, v in w.items()})
    diag = smith([list(r) for r in sorted(rows)])
    eq(diag, [1] * 95 + [2])
    eq(len(idx) - len(diag), 96)
    eq(smith([[6, 0], [0, 10]]), [2, 30])
    eq(smith([[0, -12, 30], [15, 6, 0]]), [3, 30])
    eq(smith([[0, 0], [0, 0]]), [])
    eq(smith([[2 ** 96, 0], [0, 3 ** 63]]), [1, 2 ** 96 * 3 ** 63])


def mutate():
    lines = pathlib.Path(__file__).read_bytes().decode("ascii").splitlines(True)
    # Each edit replaces an arithmetic datum or a formula in executable mathematical code.
    edits = [
        ('(1, 2, 3), k', '(1, 2, 4), k'),
        ('return t if t[0] > 0', 'return t if t[-1] > 0'),
        ('return tuple(-v for v in f)', 'return tuple(v for v in f)'),
        ('or set(neg(f)) < set(g)', 'and set(neg(f)) < set(g)'),
        ('return (1 << i) ^ (1 << j)', 'return (1 << i) ^ (1 << (j % 13))'),
        ('return pair(edge(i, j), edge(j, k))', 'return pair(edge(i, j), edge(i, k))'),
        ('pair(a ^ b, c), pair(b, c)', 'pair(a ^ c, b), pair(b, c)'),
        ('pair(a, b ^ c))', 'pair(b, a ^ c))'),
        ('zip(k, (1, 1, -1, -1))', 'zip(k, (1, -1, -1, -1))'),
        ('+= (-1) ** i * coeff', '+= (-1) ** (i + 1) * coeff'),
        ('top, bot = 13, 14', 'top, bot = 13, 12'),
        ('for i in range(13) for v', 'for i in range(12) for v'),
        ('in le if k == j]', 'in le if k == i]'),
        ('in le if v == k]', 'in le if v == j]'),
        ('int(not set(f[i]).issubset(f[j]))', 'int(set(f[i]).issubset(f[j]))'),
        ('left = pair(a, c)', 'left = pair(a, b)'),
        ('right = pair(b, a ^ c)', 'right = pair(c, a ^ b)'),
        ('+ parity.get(tri(i, k, l), 0)', '+ parity.get(tri(j, k, l), 0)'),
        ('neighbors[a].add(b)', 'neighbors[a].add(a)'),
        ('neighbors[b].add(a)', 'neighbors[b].add(b)'),
        ('neighbors.get(a ^ b, ())', 'neighbors.get(a | b, ())'),
        ('edge(i, j), edge(j, k), edge(k, l))))', 'edge(i, j), edge(i, k), edge(k, l))))'),
        ('(y, ep): -1', '(y, ep): 1'),
        ('(y, em): 1', '(y, em): -1'),
        ('(x, em): -1', '(x, em): 1'),
        ('verts = (sx, 2 * sy, 3)', 'verts = (sx, 2, 3)'),
        ('(0, 1), (1, 2), (0, 2)', '(0, 1), (1, 2), (0, 1)'),
        ('disk[chain] += sx * sy', 'disk[chain] += sx + sy'),
        ('v, s in ((top, 1), (bot, -1))', 'v, s in ((top, 1), (bot, 1))'),
        ('v, s in ((top, -1), (bot, 1))', 'v, s in ((top, 1), (bot, 1))'),
        ('twice[u] += s * c * b', 'twice[u] += s * c + b'),
        ('ans.append(abs(a[k][k]))', 'ans.append(a[k][k] ** 2)'),
    ]
    flags = []
    if sys.flags.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    flags.extend(["-O"] * sys.flags.optimize)
    marker = "%d,%d,%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    with tempfile.TemporaryDirectory() as home:
        for n, (a, b) in enumerate(edits, 1):
            hits = [i for i, line in enumerate(lines) if i < lines.index("def mutate():\n") and a in line]
            eq(len(hits), 1)
            i = hits[0]
            tmp = lines[:]
            tmp[i] = tmp[i].replace(a, b)
            file = pathlib.Path(home, "mutation_%02d.py" % n)
            file.write_bytes("".join(tmp).encode("ascii"))
            run = subprocess.run([sys.executable] + flags + [str(file), "--child", marker],
                                 stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=25)
            if (run.returncode, run.stdout, run.stderr) != (7, b"MATH_REJECT\n", b""):
                raise RuntimeError("unclean or surviving mutation %d" % n)
    print("32 single-line mathematical mutants: 32 rejected")


if __name__ == "__main__":
    if sys.argv[1:2] == ["--child"]:
        mode = "%d,%d,%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if sys.argv[2:] != [mode]:
            sys.exit(9)
        try:
            verify()
        except MathFail:
            print("MATH_REJECT")
            sys.exit(7)
    else:
        verify()
        print("G=(C2)^15; cells=13; triangle generators=96; tetrahedra=48; all generators=192")
        print("admissible ordered triples=288; distinct relations up to sign=144")
        print("upper and lower certificates: 2w=0, parity(w)=1; Smith=1^95,2; free rank=96")
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        elif sys.argv[1:]:
            sys.exit(2)
