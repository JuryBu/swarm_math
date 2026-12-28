"""Clean-room finite audit. No author code. Integer signs; field 0 denotes Q."""
import hashlib
import itertools as it
import math
import os
import subprocess
import sys
import tempfile
from functools import lru_cache
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")
FIELDS = (0, 2, 3, 5)


class Difference(Exception):
    pass


def eq(x, y, label):
    if x != y:
        raise Difference("%s: %r != %r" % (label, x, y))


def pc(x):
    return bin(x).count("1")


def pts(x):
    return [j for j in range(x.bit_length()) if x & (1 << j)]


def subs(x):
    u = x
    yield x
    while x:
        x = (x - 1) & u
        yield x


def graph(n, edges):
    g = [0] * n
    for u, v in edges:
        g[u] |= 1 << v
        g[v] |= 1 << u
    return tuple(g)


@lru_cache(None)
def comps(g, f):
    left = set(pts(f))
    out = []
    while left:
        root = min(left)
        group = {root}
        todo = [root]
        left.remove(root)
        while todo:
            u = todo.pop()
            nxt = set(pts(g[u])) & left
            left -= nxt
            todo.extend(nxt)
            group.update(nxt)
        out.append(sum(1 << v for v in group))
    return tuple(out)


def cutdata(g, m):
    n = len(g)
    u = (1 << n) - 1
    disc = [f for f in subs(u) if len(comps(g, f)) > 1]
    k = min([n - pc(f) for f in disc] + [n - 1])
    bad = any(pc(f) == m for f in disc)
    h = sum(len(comps(g, u ^ (1 << i))) == 1 for i in range(n))
    return k, bad, h


def join(g, h):
    n, s = len(g), len(h)
    edges = [(i, j) for i in range(n) for j in pts(g[i]) if i < j]
    edges += [(n + i, n + j) for i in range(s) for j in pts(h[i]) if i < j]
    edges += [(i, n + j) for i in range(n) for j in range(s)]
    return graph(n + s, edges)


def rank(cols, p):
    piv = {}
    for raw in cols:
        c = {i: (v % p if p else v) for i, v in raw.items() if (v % p if p else v)}
        while c:
            i = min(c)
            if i not in piv:
                piv[i] = c
                break
            b = piv[i]
            a, d = c[i], b[i]
            c = {j: d * c.get(j, 0) - a * b.get(j, 0) for j in c.keys() | b.keys()}
            if p:
                c = {j: z % p for j, z in c.items() if z % p}
            else:
                t = math.gcd(*c.values()) or 1
                c = {j: z // t for j, z in c.items() if z}
    return len(piv)


def boundary(f):
    return [(f ^ (1 << v), (-1) ** t) for t, v in enumerate(pts(f))]


@lru_cache(16000)
def hom(basis, reduced=True):
    # Entry k is H_(k-1). With reduced=False input is the basis of a quotient pair.
    b = set(basis)
    if reduced and b != {0}:
        # Quotient by closed star of any vertex: acyclic augmented subcomplex.
        mask = max((f for f in b if f and pc(f) == 1), default=0)
        if mask:
            b = {f for f in b if (f | mask) not in b}
    top = max(map(pc, b), default=-1)
    parts = [[f for f in sorted(b) if pc(f) == k] for k in range(top + 1)]
    dims = [[0] * (top + 1) for _ in FIELDS]
    for k, layer in enumerate(parts):
        mat = [{s: z for s, z in boundary(f) if s in b} for f in layer]
        ranks = [rank(mat, p) for p in FIELDS]
        for j, r in enumerate(ranks):
            dims[j][k] = len(layer) - r
            if k:
                dims[j][k - 1] -= r
    return tuple(tuple((i, d) for i, d in enumerate(row) if d) for row in dims)


def sw(a, f):
    return sum(a[v] for v in pts(f))


def weighted(g, m, a):
    u = sum(1 << i for i, x in enumerate(a) if x >= 0)
    faces = tuple(sorted(f for f in subs(u) if all(sw(a, c) < m for c in comps(g, f))))
    over = tuple(f for f in faces if sw(a, f) >= m)
    return faces, over


def equality_test(g, m, a):
    f, o = weighted(g, m, a)
    H, R = hom(f), hom(o, False)
    for row, rel in zip(H, R):
        eq(tuple(x for x in row if x[0] > m), tuple(x for x in rel if x[0] > m), "relative cutoff")
    return H


@lru_cache(None)
def folded(g, m):
    best = [0] * 4
    for a in it.product(range(-1, m), repeat=len(g)):
        for j, row in enumerate(equality_test(g, m, a)):
            best[j] = max([best[j]] + [i for i, d in row])
    return tuple(best)


def minimal(ms):
    ans = []
    for x in sorted(set(ms), key=lambda a: (pc(a), a)):
        if not any(y & x == y for y in ans):
            ans.append(x)
    return tuple(ans)


def gin(g, m):
    # Compute literal CDNW generators, not component/weight tests on a proposed face.
    gens = []
    for f in range(1, 1 << len(g)):
        if len(comps(g, f)) != 1:
            continue
        vs = pts(f)
        for rows in it.product(range(1, m + 1), repeat=len(vs)):
            if sum(rows) <= m * (len(vs) - 1):
                gens.append(sum(1 << (m * v + i - 1) for v, i in zip(vs, rows)))
    return minimal(gens)


def induced(W, gens):
    loc = [x for x in gens if (x & W) == x]
    return tuple(sorted(s for s in subs(W) if not any((g & s) == g for g in loc)))


def check_unfold(g, m):
    gens = gin(g, m)
    total = 1 << (len(g) * m)
    for W in range(total):
        a = []
        for v in range(len(g)):
            rows = [i for i in range(1, m + 1) if W & (1 << (m * v + i - 1))]
            a.append(m - max(rows) if rows else -1)
        f, _ = weighted(g, m, a)
        eq(hom(induced(W, gens)), hom(f), "unfolded induced homology")
    return total


def mark_pair(a, b):
    return (a, b) if a > b else (b, a)


def divides(a, b):
    return all(x <= y for x, y in zip(a, b))


def lcm(a, b):
    return tuple(max(x, y) for x, y in zip(a, b))


def translate(base, old, new):
    return tuple(x - y + z for x, y, z in zip(base, old, new))


def nf(a, basis):
    while True:
        for u, v in basis:
            if divides(u, a):
                a = translate(a, u, v)
                break
        else:
            return a


def lexgens(g, m):
    # Complete a monic difference-of-monomials basis in ordinary row-major lex.
    # Coefficients +1,-1 specialize in all characteristics, including two.
    n = len(g)
    L = m * n

    def mon(r, i, s, j):
        return tuple(int(k in (r * n + i, s * n + j)) for k in range(L))

    basis = []
    for i in range(n):
        for j in pts(g[i]):
            if i < j:
                for r, s in it.combinations(range(m), 2):
                    basis.append(mark_pair(mon(r, i, s, j), mon(r, j, s, i)))
    i = 0
    while i < len(basis):
        a, b = basis[i]
        for c, d in basis[:i]:
            if not any(x and y for x, y in zip(a, c)):
                continue
            t = lcm(a, c)
            h = nf(translate(t, a, b), basis)
            k = nf(translate(t, c, d), basis)
            if h != k:
                basis.append(mark_pair(h, k))
        i += 1
    heads = {a for a, b in basis}
    heads = [a for a in heads if not any(c != a and divides(c, a) for c in heads)]
    eq(all(max(a) == 1 for a in heads), True, "squarefree lex initial")
    return minimal(sum(1 << j for j, e in enumerate(a) if e) for a in heads)


def lexbetti(g, m):
    # Only unions of minimal generators contribute: other restrictions have a cone point.
    gens = lexgens(g, m)
    U = {0}
    for x in gens:
        U |= {x | y for y in U}
    tables = [{} for _ in FIELDS]
    for w in sorted(U):
        for tab, row in zip(tables, hom(induced(w, gens))):
            for shift, dim in row:
                deg = pc(w)
                key = (deg - shift, deg)
                tab[key] = tab.get(key, 0) + dim
    return tables


def regtables(tabs):
    return tuple(max(j - i for i, j in t) for t in tabs)


def ring(n):
    return graph(n, [(i, (i + 1) % n) for i in range(n)])


def path(n):
    return graph(n, [(i, i + 1) for i in range(n - 1)])


def audit_graph(g, m):
    r = folded(g, m)
    k, bad, h = cutdata(g, m)
    n = len(g)
    if len(comps(g, (1 << n) - 1)) == 1 and n >= 2:
        for v in r:
            eq(v == n - 1, h <= m, "top degree")
            if n >= m:
                eq(v == m - 1, not bad, "minimum")
                eq(not bad, k >= n - m + 1, "connectivity")
    return r


def join_check(g, h, m):
    gh = join(g, h)
    j = audit_graph(gh, m)
    if m < len(gh):
        d = int(cutdata(g, m)[1] or cutdata(h, m)[1])
        for z, v, w in zip(j, folded(g, m), folded(h, m)):
            eq(z, max(m - 1 + d, v, w), "join")
    else:
        eq(j, (len(gh) - 1,) * 4, "small order join")
    return j
def micro():
    p3, e2, z2 = path(3), path(2), graph(2, [])
    eq(pc(22), 3, "cardinality")
    eq(pts(18), [1, 4], "support")
    eq(list(subs(5)), [5, 4, 1, 0], "subsets")
    eq(p3, (2, 5, 2), "edge orientation")
    eq(comps(p3, 5), (1, 4), "separated")
    eq(comps(p3, 7), (7,), "transitive reach")
    eq(cutdata(p3, 2), (1, True, 2), "path cuts")
    eq(cutdata(ring(4), 3), (2, False, 4), "cycle cuts")
    eq(join(z2, graph(1, [])), (4, 4, 3), "factor join")
    eq(join(path(2), path(2)), (14, 13, 11, 7), "join edges")
    eq(tuple(rank([{0: 1, 1: 1}, {0: 1, 1: -1}], p) for p in FIELDS), (2, 1, 2, 2), "two torsion")
    for q in (3, 5):
        eq(rank([{0: q}], q), 0, "zero coefficient")
    eq(rank([{0: 2, 1: 4}, {0: 3, 1: 6}], 0), 1, "rational dependence")
    eq(boundary(13), [(12, 1), (9, -1), (5, 1)], "orientation")
    eq(hom((0,)), (((0, 1),),) * 4, "augmented empty")
    eq(hom((0, 1, 2)), (((1, 1),),) * 4, "two vertices")
    eq(hom(tuple(range(8))), ((),) * 4, "simplex contractible")
    eq(hom(tuple(range(7))), (((2, 1),),) * 4, "triangle boundary")
    eq(sw((0, 1, 2), 5), 2, "weight")
    eq(weighted(p3, 2, (1, 0, 1)), (tuple(range(7)), (5,)), "zero connector")
    eq(weighted(e2, 2, (1, -1)), ((0, 1), ()), "absent column")
    eq(minimal([3, 7, 5]), (3, 5), "divisibility")
    eq(gin(e2, 3), (9, 10, 17), "row indexing")
    eq(gin(z2, 2), (), "edgeless gin")
    eq(induced(5, (3, 5)), (0, 1, 4), "restricted nonface")
    eq(mark_pair((1, 2), (2, 1)), ((2, 1), (1, 2)), "head")
    eq(divides((2, 1), (3, 1)), True, "monomial division")
    eq(divides((2, 1), (1, 2)), False, "nondivision")
    eq(lcm((1, 4), (3, 2)), (3, 4), "lcm")
    eq(translate((4, 2), (2, 1), (0, 3)), (2, 4), "rewrite")
    eq(nf((2, 0), [((1, 0), (0, 1))]), (0, 2), "normal form")
    eq(lexgens(e2, 2), (9,), "literal minor")
    eq(lexbetti(e2, 2), [{(0, 0): 1, (1, 2): 1}] * 4, "hypersurface Betti")
    eq(regtables(lexbetti(e2, 3)), (1,) * 4, "Segre regularity")
    eq(check_unfold(p3, 2), 64, "unfold all restrictions")
    eq(folded(p3, 2), (2,) * 4, "path lower bound")
    eq(join_check(z2, graph(1, []), 2), (2,) * 4, "join discontinuity")
    eq(join_check(e2, graph(1, []), 3), (2,) * 4, "join at total")
    eq(join_check(e2, graph(1, []), 4), (2,) * 4, "join below total")


def hilbert(g, m, d):
    # A degree-d monomial with support S has C(d-1, |S|-1) exponent choices.
    if d == 0:
        return 1
    gens = lexgens(g, m)
    return sum(math.comb(d - 1, pc(f) - 1) for f in range(1, 1 << (len(g) * m))
               if pc(f) <= d and not any((x & f) == x for x in gens))


def extra_checks():
    z, e, a = graph(1, []), path(2), graph(2, [])
    g5 = graph(5, [(0, 1), (1, 2), (0, 2), (2, 3), (3, 4)])
    for g in (ring(5), path(5), g5, join(a, graph(3, [])), join(path(5), z)):
        r = audit_graph(g, 4)
        print("four-row graph", g, r)
    for g, h in [(e, e), (z, a), (a, a), (path(3), e), (graph(2, []), graph(3, []))]:
        for m in (2, 3, 4):
            if m * (len(g) + len(h)) <= 10:
                def seg(s, d):
                    return math.comb(d + m - 1, d) * math.comb(d + s - 1, d)
                for d in range(5):
                    lhs = hilbert(join(g, h), m, d)
                    rhs = seg(len(g) + len(h), d) + hilbert(g, m, d) + hilbert(h, m, d)
                    eq(lhs, rhs - seg(len(g), d) - seg(len(h), d), "join exact sequence Hilbert function")
            join_check(g, h, m)
    # An elementary triangulation of RP^2 tests a real characteristic jump in the engine.
    facets = ("012", "013", "024", "035", "045", "125", "134", "145", "234", "235")
    faces = set()
    for f in facets:
        faces.update(subs(sum(1 << int(v) for v in f)))
    eq(hom(tuple(sorted(faces))), ((), ((2, 1), (3, 1)), (), ()), "projective plane")
    print("Additional four-row, Hilbert-series and torsion controls: PASS")


def main_bench():
    E, Z = path(2), graph(1, [])
    A, B = graph(2, []), graph(3, [])
    bull = graph(5, [(0, 1), (1, 2), (2, 0), (0, 3), (1, 4)])
    dis = graph(5, [(0, 1), (1, 2), (3, 4)])
    L = [("K2", E, (2, 3)), ("empty3", B, (2, 3)), ("P3", path(3), (2, 3)),
         ("C5", ring(5), (2, 3)), ("bull", bull, (2, 3)), ("K23", join(A, B), (2, 3)),
         ("P5", path(5), (2, 3)), ("P3+K2", dis, (2, 3)), ("W6", join(ring(5), Z), (2, 3)),
         ("P5*K1", join(path(5), Z), (2, 3)), ("K33", join(B, B), (2, 3))]
    count = sum(check_unfold(g, m) for g, m in [(E, 2), (E, 3), (path(3), 2), (path(3), 3),
                                                  (graph(3, []), 2), (ring(4), 2)])
    print("Unfolded restrictions:", count)
    for name, g, ms in L:
        for m in ms:
            r = audit_graph(g, m)
            # Complete lex calculation on every m=2 graph plus several m=3 graphs.
            use = m == 2 or len(g) <= 3 or name in ("P5", "P3+K2")
            tab = lexbetti(g, m) if use else None
            if use:
                eq(regtables(tab), r, "lex vs weighted " + name)
            b = [sum(t.values()) for t in tab] if use else None
            print(name, m, "fold", r, "sum lex Betti", b)
    for g, h in [(A, B), (ring(5), Z), (path(5), Z), (B, B)]:
        for m in (2, 3):
            join_check(g, h, m)
    # Full ordered graph panel through four vertices (all labeled graphs).
    count = 0
    for n in range(1, 5):
        pairs = list(it.combinations(range(n), 2))
        for mask in range(1 << len(pairs)):
            g = graph(n, [pairs[i] for i in pts(mask)])
            for m in (2, 3):
                r = audit_graph(g, m)
                cc = comps(g, (1 << n) - 1)
                rs = []
                for c in cc:
                    vs = pts(c)
                    e = [(i, j) for i, j in it.combinations(range(len(vs)), 2) if g[vs[i]] & (1 << vs[j])]
                    rs.append(folded(graph(len(vs), e), m))
                eq(r, tuple(map(sum, zip(*rs))), "component sum")
                count += 1
    print("Labeled graph/row cases:", count)


# Single-line, single-edit faults in the implementation, never in expected data.
FAULTS = [
    ('return bin(x).count("1")', 'return bin(x).count("0")'),
    ('if x & (1 << j)]', 'if not x & (1 << j)]'),
    ('(x - 1) & u', '(x - 1) & (x - 1)'),
    ('g[u] |= 1 << v', 'g[u] |= 1 << u'),
    ('g[v] |= 1 << u', 'g[v] |= 1 << v'),
    ('out.append(sum(1 << v for v in group))', 'out.append(1 << root)'),
    ('if len(comps(g, f)) > 1]', 'if len(comps(g, f)) > 2]'),
    ('min([n - pc(f)', 'max([n - pc(f)'),
    ('any(pc(f) == m', 'any(pc(f) < m'),
    ('(1 << i))) == 1 for i', '(1 << i))) > 1 for i'),
    ('for i in range(n) for j in range(s)]', 'for i in range(n) for j in range(1, s)]'),
    ('if i < j]', 'if i > j and i == j]'),
    ('d * c.get(j, 0) - a * b.get(j, 0)', 'd * c.get(j, 0) - a * b.get(j, 0) * int(j == i)'),
    ('return len(piv)', 'return len(piv) + 1'),
    ('(-1) ** t)', '1 ** t)'),
    ('if (f | mask) not in b}', 'if (f | mask) in b}'),
    ('len(layer) - r', 'len(layer) + r'),
    ('dims[j][k - 1] -= r', 'dims[j][k - 1] += r'),
    ('sum(a[v] for v in pts(f))', 'sum(a[v] for v in pts(f) if v != 2)'),
    ('enumerate(a) if x >= 0)', 'enumerate(a) if x > 0)'),
    ('all(sw(a, c) < m', 'all(sw(a, c) <= m'),
    ('sw(a, f) >= m)', 'sw(a, f) > m)'),
    ('if not any(y & x == y', 'if not any(y & x == x'),
    ('if len(comps(g, f)) != 1:', 'if len(comps(g, f)) == 1:'),
    ('sum(rows) <= m *', 'sum(rows) < m *'),
    ('(m * v + i - 1)', '(m * v + m - i)'),
    ('if (x & W) == x]', 'if (x & W) == W]'),
    ('m - max(rows) if rows', 'm - min(rows) if rows'),
    ('if a > b else', 'if a < b else'),
    ('all(x <= y for x, y', 'all(x < y for x, y'),
    ('tuple(max(x, y) for x, y', 'tuple(min(x, y) for x, y'),
    ('x - y + z for x, y, z', 'x + y - z for x, y, z'),
    ('r * n + i, s * n + j', 'r * n + i, s * n + i'),
    ('U |= {x | y for y in U}', 'U |= {x & y for y in U}'),
    ('key = (deg - shift, deg)', 'key = (deg, deg - shift)'),
    ('max(j - i for i, j', 'max(i - j for i, j'),
    ('max(m - 1 + d, v, w)', 'max(m - 1, v, w)'),
]


def mutants():
    src = Path(__file__).read_text(encoding="ascii")
    body, suite = src.split("# Single-line, single-edit faults", 1)
    good = 0
    with tempfile.TemporaryDirectory() as d:
        for i, (old, new) in enumerate(FAULTS):
            eq(old in body, True, "mutation site")
            variant = body.replace(old, new, 1) + "# Single-line, single-edit faults" + suite
            eq(sum(x != y for x, y in zip(src.splitlines(), variant.splitlines())), 1, "physical line")
            f = Path(d, "m%d.py" % i)
            f.write_bytes(variant.encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            q = subprocess.run(args + [str(f), "micro"], capture_output=True, timeout=30)
            if q.returncode != 23 or not q.stdout.startswith(b"DIFF ") or q.stderr:
                raise Difference("survived or invalid %d: %r %r %r" % (i, q.returncode, q.stdout, q.stderr))
            good += 1
    print("Physical mathematical mutants killed:", good, "of", len(FAULTS))


if __name__ == "__main__":
    try:
        micro()
        if sys.argv[1:] != ["micro"]:
            mutants()
            main_bench()
            extra_checks()
            print("PASS")
    except Difference as err:
        print("DIFF", err)
        sys.exit(23)
