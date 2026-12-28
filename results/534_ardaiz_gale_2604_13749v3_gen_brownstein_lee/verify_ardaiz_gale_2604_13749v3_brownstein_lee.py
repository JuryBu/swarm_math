"""Integral tests for quadratic partial-conjugation algebras (Python standard library)."""
import collections
import hashlib
import itertools
import os
import subprocess
import sys
import tempfile
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
C = itertools.combinations


def ck(condition, name):
    if not condition:
        raise ValueError("CHECK: " + name)


def bits(s):
    while s:
        b = s & -s
        yield b.bit_length() - 1
        s ^= b


def size(s):
    return bin(s).count("1")


def nodes(g):
    return (1 << len(g)) - 1


def graph(n, edges):
    g = [0] * n
    for a, b in edges:
        g[a] |= 1 << b
        g[b] |= 1 << a
    return tuple(g)


def comp(g, pool):
    parts = []
    while pool:
        front = pool & -pool
        part = 0
        while front:
            part |= front
            nei = 0
            for i in bits(front):
                nei |= g[i]
            front = nei & pool & ~part
        parts.append(part)
        pool ^= part
    return tuple(parts)


def domains(g):
    return tuple(comp(g, nodes(g) & ~(x | 1 << i)) for i, x in enumerate(g))


def witness(g):
    for a in C(range(len(g)), 4):
        mask = sum(1 << i for i in a)
        if any(g[i] & mask for i in a):
            continue
        common = nodes(g)
        for i in a:
            common &= g[i]
        if sum(bool(s & mask) for s in comp(g, nodes(g) ^ common)) == 4:
            return a
    return ()


def induced(g, subset):
    vs = list(bits(subset))
    return graph(len(vs), ((a, b) for a, b in C(range(len(vs)), 2) if g[vs[a]] & 1 << vs[b]))


def complement(g):
    return tuple(nodes(g) ^ (adj | (1 << i)) for i, adj in enumerate(g))


def clique_poly(g):
    p = [0] * (len(g) + 1)
    for m in range(1 << len(g)):
        if all(not (m & ~(g[i] | (1 << i))) for i in bits(m)):
            p[size(m)] += 1
    return trim(p)


def trim(p):
    p = list(p)
    while len(p) > 1 and not p[-1]:
        p.pop()
    return tuple(p)


def times(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return trim(r)


def degree_colors(g):
    colors = tuple(size(a) for a in g)
    while True:
        keys = [(colors[i], tuple(sorted(colors[j] for j in bits(g[i])))) for i in range(len(g))]
        names = {k: i for i, k in enumerate(sorted(set(keys)))}
        new = tuple(names[k] for k in keys)
        if new == colors:
            return new
        colors = new


@lru_cache(None)
def canon(g):
    if not g:
        return ()
    colors = degree_colors(g)
    cells = [tuple(i for i, k in enumerate(colors) if k == a) for a in sorted(set(colors))]
    result = None
    for pieces in itertools.product(*(itertools.permutations(c) for c in cells)):
        p = sum(pieces, ())
        t = tuple(sum(1 << j for j in range(len(g)) if g[v] & (1 << p[j])) for v in p)
        if result is None or t < result:
            result = t
    return result


def extend(g):
    n = len(g)
    for m in range(1 << n):
        yield canon(tuple(g[i] | (((m >> i) & 1) << n) for i in range(n)) + (m,))


def partition(atoms):
    if not atoms:
        yield ()
        return
    atom = atoms[0]
    for rest in partition(atoms[1:]):
        yield (atom,) + rest
        for j in range(len(rest)):
            yield rest[:j] + (rest[j] | atom,) + rest[j + 1:]


def crosses(g, i, p, j, q):
    if g[i] & (1 << j):
        return False
    a = sum(p) ^ next(block for block in p if block & (1 << j))
    b = sum(q) ^ next(block for block in q if block & (1 << i))
    return bool(a & b)


def whitehead(g):
    ds = domains(g)
    ck(all(ds), "centerless")
    n = len(g)
    ps = [list(partition(row)) for row in ds]
    splits = []
    for i, parts in enumerate(ps):
        lo = sum(ds[i]) & -sum(ds[i])
        maps = {frozenset(p): idx for idx, p in enumerate(parts)}
        row = []
        for p in parts:
            repl = set()
            for block in p:
                if block & lo:
                    continue
                sub = [a for a in ds[i] if a & block]
                for m in range(1, 1 << (len(sub) - 1)):
                    a = sum(sub[k] for k in bits(m))
                    new = (set(p) - {block}) | {a, block ^ a}
                    repl.add(maps[frozenset(new)])
            row.append(repl)
        splits.append(row)
    ok = {}
    for i, j in C(range(n), 2):
        for x, p in enumerate(ps[i]):
            for y, q in enumerate(ps[j]):
                ok[i, x, j, y] = not crosses(g, i, p, j, q)
    counts = collections.Counter()

    def visit(chosen, rank):
        i = len(chosen)
        if i == n:
            for k, x in enumerate(chosen):
                for y in splits[k][x]:
                    if all(ok[j, chosen[j], k, y] for j in range(k)) and all(
                        ok[k, y, j, chosen[j]] for j in range(k + 1, n)
                    ):
                        return
            counts[rank] += 1
            return
        for x, p in enumerate(ps[i]):
            if all(ok[j, chosen[j], i, x] for j in range(i)):
                visit(chosen + (x,), rank + len(p) - 1)

    visit((), 0)
    return tuple(counts[i] for i in range(max(counts) + 1))


def relations(g):
    ds = domains(g)
    ids = {(i, a): k for k, (i, a) in enumerate((i, a) for i, row in enumerate(ds) for a in row)}
    mono = []
    forks = []
    for i, j in C(range(len(g)), 2):
        if g[i] & (1 << j):
            continue
        a = next(e for e in ds[i] if e & (1 << j))
        b = next(e for e in ds[j] if e & (1 << i))
        x, y = ids[i, a], ids[j, b]
        mono.append((x, y))
        for h in sorted(set(ds[i]) & set(ds[j])):
            s, t = ids[i, h], ids[j, h]
            forks.append(((s, t, 1), (s, y, -1), (x, t, -1)))
    return len(ids), mono, forks


def wedge(a, b):
    if a & b:
        return 0
    inversions = sum(size(b & ((1 << i) - 1)) for i in bits(a))
    return -1 if inversions % 2 else 1


def scaled_add(row, other, factor):
    for k, v in other.items():
        t = row.get(k, 0) + factor * v
        if t:
            row[k] = t
        else:
            row.pop(k, None)


def smith(matrix):
    a = [list(row) for row in matrix]
    if not a:
        return ()
    n, m = len(a), len(a[0])
    diag = []
    for p in range(min(m, n)):
        cells = ((abs(a[i][j]), i, j) for i in range(p, n) for j in range(p, m) if a[i][j])
        found = min(cells, default=None)
        if found is None:
            break
        _, i, j = found
        a[p], a[i] = a[i], a[p]
        for row in a:
            row[p], row[j] = row[j], row[p]
        while True:
            for i in range(p + 1, n):
                if a[i][p]:
                    k = a[i][p] // a[p][p]
                    a[i] = [x - k * y for x, y in zip(a[i], a[p])]
                    if a[i][p]:
                        a[p], a[i] = a[i], a[p]
                    break
            else:
                for j in range(p + 1, m):
                    if a[p][j]:
                        k = a[p][j] // a[p][p]
                        for row in a:
                            row[j] -= k * row[p]
                        if a[p][j]:
                            for row in a:
                                row[p], row[j] = row[j], row[p]
                        break
                else:
                    bad = next((i for i in range(p + 1, n) if any(x % a[p][p] for x in a[i][p+1:])), None)
                    if bad is None:
                        break
                    a[p] = [x + y for x, y in zip(a[p], a[bad])]
        diag.append(abs(a[p][p]))
    return tuple(diag)


def compile_rels(g):
    d, mono, forks = relations(g)
    mono = [(1 << i) | (1 << j) for i, j in mono]
    polys = [[((1 << i) | (1 << j), s) for i, j, s in f] for f in forks]
    return d, mono, polys


def add_unit(row, piv, residual):
    while row:
        lead = max(row)
        if lead not in piv:
            if abs(row[lead]) != 1:
                residual.append(row)
                return
            if row[lead] < 0:
                row = {m: -s for m, s in row.items()}
            piv[lead] = row
            return
        scaled_add(row, piv[lead], -row[lead])


def residual_snf(piv, residual):
    if not residual:
        return ()
    rows = []
    for r in residual:
        t = {}
        while r:
            k = max(r)
            if k in piv:
                scaled_add(r, piv[k], -r[k])
            else:
                t[k] = r.pop(k)
        if t:
            rows.append(t)
    cols = sorted(set().union(*(r.keys() for r in rows))) if rows else []
    return smith([[row.get(k, 0) for k in cols] for row in rows])


def degree_smith(q, d, mono, polys, previous):
    # Quotient first by the forbidden monomials. Enumerate viable left multipliers only.
    allowed = set()
    forbidden = [0] * d
    for m in mono:
        i, j = bits(m)
        forbidden[j] |= 1 << i
    for m in previous:
        for i in range(m.bit_length(), d):
            if not forbidden[i] & m:
                allowed.add(m | 1 << i)
    piv, residual = {}, []
    if q >= 2:
        for f in polys:
            for M, t in f:
                for w in allowed:
                    if w & M != M:
                        continue
                    v = w ^ M
                    row = {v | b: s * wedge(b, v) for b, s in f if not (b & v) and (v | b) in allowed}
                    if max(row) == w:
                        add_unit(row, piv, residual)
    diag = residual_snf(piv, residual)
    tors = tuple(t for t in diag if t > 1)
    return len(allowed) - len(piv) - len(diag), tors, allowed


def raw_ring(g, cap=None):
    d, mono, polys = compile_rels(g)
    p = [1]
    allowed = {0}
    torsion = []
    for q in range(1, min(d, cap or d) + 1):
        r, tors, allowed = degree_smith(q, d, mono, polys, allowed)
        p.append(r)
        torsion.extend((q, a) for a in tors)
        if not r and not tors:
            break
    return trim(p), tuple(torsion)


def cofactor(p, q):
    ck(q[0] == 1, "unit constant")
    r = []
    for i, a in enumerate(p):
        r.append(a - sum(q[j] * r[i-j] for j in range(1, min(i+1, len(q)))))
    r = trim(r)
    ck(times(r, q) == p, "integral polynomial division")
    return r


def removed_center(g):
    return induced(g, sum(1 << i for i, d in enumerate(g) if size(d) + 1 != len(g)))


def free_factor(g, blocks):
    # Poincare polynomial for the free product of the component RAAGs.
    base = clique_poly(g)
    r = (1,)
    for _ in range(len(blocks) - 1):
        r = times(r, base)
    return r


@lru_cache(None)
def examine(g):
    if not g:
        return (1,), (1,), "empty"
    blocks = comp(g, nodes(g))
    joins = comp(complement(g), nodes(g))
    if len(g) == 1:
        return (1,), (1,), "center"
    if len(blocks) > 1 or len(joins) > 1:
        prod = (1,)
        split = blocks if len(blocks) > 1 else joins
        for block in split:
            prod = times(prod, examine(canon(induced(g, block)))[0])
        if split is blocks:
            prod = times(prod, free_factor(g, blocks))
        return prod, cofactor(prod, clique_poly(removed_center(g))), "union" if split is blocks else "join"
    p = whitehead(g)
    target = times(p, clique_poly(g))
    actual, torsion = raw_ring(g)
    ck((actual, torsion) == (target, ()), "ring comparison: " + str((g, actual, target, torsion)))
    return target, p, "raw"


@lru_cache(None)
def crosscheck_core(g):
    p = whitehead(g)
    h = times(p, clique_poly(g))
    ck(raw_ring(g) == (h, ()), "supplemental literal Smith")
    return h, p


def census(nmax, precomputed=None):
    levels = [{()}]
    digest = hashlib.sha256()
    hist = collections.Counter()
    for n in range(nmax + 1):
        if n:
            if precomputed is None:
                levels.append({h for g in levels[-1] for h in extend(g)})
            else:
                levels.append(precomputed[n])
        gs = levels[n]
        ck(len(gs) == (1, 1, 2, 4, 11, 34, 156, 1044)[n], "unlabelled count")
        for g in sorted(gs):
            h, k, kind = examine(g)
            core = canon(removed_center(g))
            if kind != "raw" and sum(map(len, domains(core))) <= 18:
                ck(crosscheck_core(core) == (h, k), "literal core vs decomposition")
                hist[n, "extra", False] += 1
            w = bool(witness(g))
            hist[n, kind, w] += 1
            digest.update(repr((g, h, k, w, kind)).encode("ascii") + b"\n")
        print("order", n, "graphs", len(gs), "raw", sum(hist[n, "raw", w] for w in (0, 1)),
              "witness", sum(v for (i, t, w), v in hist.items() if i == n and w),
              "raw-witness", hist[n, "raw", True], "extra", hist[n, "extra", False], flush=True)
    print("census", digest.hexdigest(), flush=True)
    return digest.hexdigest()


def forest_model(factors):
    arrows = [(a, u, b) for a, g in enumerate(factors) for u in range(len(g))
              for b in range(len(factors)) if a != b]
    ids = {e: i for i, e in enumerate(arrows)}
    k = len(factors)

    @lru_cache(None)
    def reduce(m):
        es = list(bits(m))
        reach = [0] * k
        for p in es:
            a, u, b = arrows[p]
            reach[a] |= 1 << b
        for c in range(k):
            for a in range(k):
                if reach[a] & (1 << c):
                    reach[a] |= reach[c]
        if any(reach[a] & (1 << a) for a in range(k)):
            return {}
        for p, q in C(es, 2):
            a, u, c = arrows[p]
            b, v, h = arrows[q]
            if c != h:
                continue
            if a == b:
                if not (factors[a][u] & (1 << v)):
                    return {}
                continue
            rem = m ^ (1 << p) ^ (1 << q)
            orient = wedge((1 << p) | (1 << q), rem)
            result = {}
            for s, t in ((p, ids[b, v, a]), (ids[a, u, b], q)):
                pair = (1 << s) | (1 << t)
                coeff = orient * wedge(1 << s, 1 << t) * wedge(pair, rem)
                if coeff:
                    scaled_add(result, reduce(pair | rem), coeff)
            return result
        return {m: 1}
    return arrows, reduce


def test_forests():
    factors = (graph(2, [(0, 1)]), graph(1, []), graph(1, []), graph(1, []))
    arrows, normal = forest_model(factors)
    d = len(arrows)
    counts = []
    digest = hashlib.sha256()
    for q in range(5):
        count = 0
        for inds in C(range(d), q):
            m = sum(1 << i for i in inds)
            value = normal(m)
            ck(all(normal(j) == {j: 1} for j in value), "forest support")
            count += value == {m: 1}
            digest.update(repr(sorted(value.items())).encode("ascii") + b"\n")
        counts.append(count)
    ck(tuple(counts) == (1, 15, 78, 155, 78), "forest counts")
    sparse = (graph(3, [(0, 1)]), graph(1, []), graph(1, []))
    ab, reduce = forest_model(sparse)
    series = [0] * (len(ab) + 1)
    for m in range(1 << len(ab)):
        series[size(m)] += reduce(m) == {m: 1}
    ck(trim(series) == (1, 10, 27, 10, 1), "nonclique forest decorations")
    return digest.hexdigest()


def character_lifts():
    count = 0
    for n in range(1, 7):
        atoms = tuple(1 << i for i in range(n))
        for blocks in partition(atoms):
            for finer in partition(atoms):
                if not all(any(f & b == f for b in blocks) for f in finer):
                    continue
                for j in range(len(blocks) - 1):
                    h = tuple(int(i == j) - int(i == len(blocks) - 1) for i in range(len(blocks)))
                    vals = dict.fromkeys(finer, 0)
                    for b, t in zip(blocks, h):
                        chosen = next(f for f in finer if b & f)
                        vals[chosen] = t
                    ck(sum(vals.values()) == 0, "outer diagonal")
                    ck(tuple(sum(vals[f] for f in finer if f & b) for b in blocks) == h, "integral lift")
                count += 1
    ck(count > 2000, "coarsening coverage")
    return count


def fixture():
    e = graph(4, [])
    p = graph(5, [(0, 1)])
    g = graph(6, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 5)])
    ck(domains(g) == ((32,), (4, 8, 16), (34, 8, 16), (34, 4, 16), (34, 4, 8), (29,)), "components")
    ck(witness(g) == (1, 2, 3, 4), "four branches")
    ck(not witness(graph(4, [(0, 1)])), "negative branches")
    ck(clique_poly(p) == (1, 5, 1), "cliques")
    ck(times((1, 2, 4), (1, 3)) == (1, 5, 10, 12), "convolution")
    ck(cofactor((1, 5, 10, 12), (1, 3)) == (1, 2, 4), "division")
    ck(sorted(partition((1, 2, 4))) == sorted([(1, 2, 4), (3, 4), (2, 5), (1, 6), (7,)]), "partitions")
    ck(wedge(5, 2) == -1 and wedge(9, 6) == 1 and wedge(5, 1) == 0, "signs")
    ck(smith([[6, 0], [0, 10]]) == (2, 30), "coprime reductions")
    ck(smith([[4, 8, 0], [0, 6, 0], [4, 8, 0]]) == (2, 12), "rectangular relations")
    ck(smith([[0, 0, 0], [-3, 6, 3]]) == (3,), "nonunit invariants")
    ck(residual_snf({4: {4: 1, 2: -1}}, [{4: 2}, {1: 6}]) == (2, 6), "unit quotient")
    ck(whitehead(p) == (1, 10, 27, 10, 1), "five-vertex reference table")
    refs = ((e, (1, 12, 48, 64)), (p, (1, 15, 78, 155, 78, 15, 1)), (g, None))
    for x, expected in refs:
        h = times(whitehead(x), clique_poly(x))
        ck(raw_ring(x) == (h, ()), "raw vs poset")
        if expected:
            ck(h == expected, "known polynomial")
    ck(removed_center(graph(5, [(0, i) for i in range(1, 5)])) == e, "cone")
    ck(len(set(extend(graph(3, [])))) == 4, "vertex augmentation")
    ck(examine(canon(p))[0] == refs[1][1], "factor formula")
    ck(len(relations(e)[1]) == 6 and len(relations(e)[2]) == 12, "quadrics")
    c = relations(graph(3, []))
    ck(c == (6, [(0, 2), (1, 4), (3, 5)], [((1, 3, 1), (1, 2, -1), (0, 3, -1)),
                                              ((0, 5, 1), (0, 4, -1), (1, 5, -1)),
                                              ((2, 4, 1), (2, 5, -1), (3, 4, -1))]), "signed triangle")
    character_lifts()
    return test_forests()


def checks():
    ck(fixture() == "41a350e7b64dfe22764d6bc4359da8cdbe401c6f27b23fc58ed9340a99146b86", "signed forests")


# Physical substitutions are applied only to the function definitions above.
MUTATIONS = [
    ("return bool(a & b)", "return False"),
    ("if block & lo:", "if not block & lo:"),
    ("for m in range(1, 1 << (len(sub) - 1)):", "for m in range(1, 1):"),
    ("counts[rank] += 1", "counts[rank] += 2"),
    ("visit(chosen + (x,), rank + len(p) - 1)", "visit(chosen + (x,), rank + len(p))"),
    ("return tuple(counts[i] for i in range(max(counts) + 1))",
     "return tuple(counts[i] for i in range(max(counts)))"),
    ("p[size(m)] += 1", "p[size(m)] += 2"),
    ("r[i + j] += a * b", "r[i + j] -= a * b"),
    ("common &= g[i]", "common &= 0"),
    ("if any(g[i] & mask for i in a):", "if any(g[i] | mask for i in a):"),
    ("for a in C(range(len(g)), 4):", "for a in C(range(len(g)), 3):"),
    ("for j in range(len(rest)):", "for j in range(0):"),
    ("mono.append((x, y))", "mono.append((y, x))"),
    ("(s, t, 1), (s, y, -1), (x, t, -1)", "(s, t, -1), (s, y, -1), (x, t, -1)"),
    ("(s, t, 1), (s, y, -1), (x, t, -1)", "(s, t, 1), (s, y, 1), (x, t, -1)"),
    ("(s, t, 1), (s, y, -1), (x, t, -1)", "(s, t, 1), (s, y, -1), (x, t, 1)"),
    ("return -1 if inversions % 2 else 1", "return 1 if inversions % 2 else -1"),
    ("return -1 if inversions % 2 else 1", "return 1"),
    ("diag.append(abs(a[p][p]))", "diag.append(a[p][p] * a[p][p])"),
    ("diag.append(abs(a[p][p]))", "diag.append(1)"),
    ("if not r and not tors:", "if q == 2:"),
    ("for _ in range(len(blocks) - 1):", "for _ in range(len(blocks)):"),
    ("if not forbidden[i] & m:", "if True:"),
    ("len(allowed) - len(piv) - len(diag)", "len(allowed) + len(piv) - len(diag)"),
    ("if max(row) == w:", "if max(row) < w:"),
    ("return len(ids), mono, forks", "return len(ids), mono, []"),
    ("return d, mono, polys", "return d, [], polys"),
    ("t[k] = r.pop(k)", "t[k] = 2 * r.pop(k)"),
    ("r.append(a - sum(q[j]", "r.append(a + sum(q[j]"),
    ("orient = wedge((1 << p) | (1 << q), rem)", "orient = -wedge((1 << p) | (1 << q), rem)"),
    ("if any(reach[a] & (1 << a) for a in range(k)):", "if any(reach):"),
    ("if not (factors[a][u] & (1 << v)):", "if True:"),
    ("scaled_add(result, reduce(pair | rem), coeff)", "scaled_add(result, reduce(pair | rem), -coeff)"),
    ("for s, t in ((p, ids[b, v, a]), (ids[a, u, b], q)):", "for s, t in ((p, ids[b, v, a]),):"),
    ("vals[chosen] = t", "vals[chosen] = -t"),
    ("if not (factors[a][u] & (1 << v)):", "if False:"),
    ("if size(d) + 1 != len(g)", "if size(d) + 1 == len(g)"),
]


def mutations():
    prefix, suffix = open(__file__, "rb").read().decode("ascii").split("# Physical substitutions", 1)
    flags = []
    if sys.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    flags.extend(["-O"] * sys.flags.optimize)
    with tempfile.TemporaryDirectory() as sd:
        for num, (old, new) in enumerate(MUTATIONS, 1):
            ck(prefix.count(old) == 1, "unique mutation: " + old)
            path = os.path.join(sd, "case.py")
            with open(path, "wb") as f:
                f.write((prefix.replace(old, new, 1) + "# Physical substitutions" + suffix).encode("ascii"))
            p = subprocess.run([sys.executable] + flags + [path, "--fixture"], capture_output=True, timeout=50)
            ck(p.returncode == 3 and p.stdout.startswith(b"CHECK:") and not p.stderr, "survivor: " + old)
            print("mutation", num, p.stdout.decode("ascii").strip())
    print("physical mutations", len(MUTATIONS))


def main():
    if "--fixture" in sys.argv:
        try:
            checks()
        except ValueError as err:
            if str(err).startswith("CHECK:"):
                print(err)
                sys.exit(3)
            raise
        return
    checks()
    digest = census(7)
    ck(digest == "69db6b005a834f0e480e16e6a304848476f34466049830b0fe229979bb222dff", "census transcript")
    if "--mutations" in sys.argv:
        mutations()


if __name__ == "__main__":
    main()
