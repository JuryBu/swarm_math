"""Independent finite checks; invoke with no arguments, --smoke, or --mutate."""
import ast
from collections import defaultdict, deque
from itertools import combinations, permutations, product
from pathlib import Path
import subprocess
import sys
import tempfile


class Failure(Exception):
    pass


def check(ok, why):
    if not ok:
        raise Failure(why)


def size(s):
    return bin(s).count("1")


def inside(a, b):
    return a & b == a


def bits(s):
    while s:
        t = s & -s
        yield t.bit_length() - 1
        s ^= t


def rel(n, edges):
    r = [0] * n
    for a, b in edges:
        r[a] |= 1 << b
    for b in range(n):
        for a in range(n):
            if r[a] >> b & 1:
                r[a] |= r[b]
    check(all(not (r[a] >> a & 1) for a in range(n)), "strict order")
    return tuple(r)


def canon(r):
    # Sort invariant types; minimize over all relabelings within a type.
    n = len(r)
    colors = defaultdict(list)
    for i in range(n):
        colors[size(r[i]), sum(row >> i & 1 for row in r)].append(i)
    groups = [tuple(permutations(colors[k])) for k in sorted(colors)]
    best = None
    for split in product(*groups):
        perm = sum(split, ())
        mapping = {v: 1 << i for i, v in enumerate(perm)}
        code = tuple(sum(mapping[w] for w in bits(r[v])) for v in perm)
        if best is None or code < best:
            best = code
    return best


def extend(r):
    # One new maximum of its downset, incomparable to the rest.
    n = len(r)
    for low in range(1 << n):
        if any(r[v] & low and not (low >> v & 1) for v in range(n)):
            continue
        yield canon(tuple(r[v] | (((low >> v) & 1) << n) for v in range(n)) + (0,))


def chains(r):
    # Generate each nonempty chain from its unique minimum, then its successor.
    def descend(s, candidates):
        for v in bits(candidates):
            t = s | (1 << v)
            yield t
            yield from descend(t, r[v])
    return tuple(descend(0, (1 << len(r)) - 1))


def mins(seq):
    keep = []
    for t in sorted(set(seq), key=lambda k: (size(k), k)):
        if not any(inside(s, t) for s in keep):
            keep.append(t)
    return set(keep)


def adj(nodes, j):
    return {v: [w for w in nodes if w != v and size(v & w) >= j] for v in nodes}


def clusters(nodes, j):
    edges = adj(nodes, j)
    lookup = {}
    for start in nodes:
        if start in lookup:
            continue
        lookup[start] = start
        stack = [start]
        while stack:
            for w in edges[stack.pop()]:
                if w not in lookup:
                    lookup[w] = start
                    stack.append(w)
    return lookup


def graph(ch, u):
    # Use true maximal chains in the induced poset (not just old maximal chains).
    ch = [s for s in ch if inside(s, u)]
    maximal = []
    for s in sorted(ch, key=size, reverse=True):
        if not any(inside(s, t) for t in maximal):
            maximal.append(s)
    active = [s for s in maximal if size(s) >= 4]
    if not active:
        return 0, 0
    c, d = clusters(maximal, 3), clusters(maximal, 2)
    return len({c[t] for t in active}), len({d[t] for t in active})


class UF:
    def __init__(self, xs):
        self.p = {x: x for x in xs}

    def root(self, a):
        while a != self.p[a]:
            self.p[a] = self.p[self.p[a]]
            a = self.p[a]
        return a

    def link(self, a, b):
        a, b = self.root(a), self.root(b)
        if a != b:
            self.p[max(a, b)] = min(a, b)


def local(ch):
    def joined(j):
        obj = UF(s for s in ch if size(s) == j)
        for t in ch:
            if size(t) == j + 1:
                faces = [t ^ (1 << v) for v in bits(t)]
                for v in faces[1:]:
                    obj.link(faces[0], v)
        return obj
    u, v = joined(2), joined(3)
    p, e = set(), set()
    for t in ch:
        if size(t) == 4:
            a, b, c, _ = bits(t)
            p.add(u.root((1 << a) | (1 << b)))
            e.add(v.root((1 << a) | (1 << b) | (1 << c)))
    return len(e), len(p)


def supports(start, nbr):
    # Label antichains on nodes; keep alternate incomparable supports.
    labels = {x: set() for x in nbr}
    labels[start].add(start)
    todo = deque([(start, start)])
    while todo:
        x, s = todo.popleft()
        if s not in labels[x]:
            continue
        for y in nbr[x]:
            t = s | y
            old = labels[y]
            if not any(inside(w, t) for w in old):
                labels[y] = {w for w in old if not inside(t, w)} | {t}
                todo.append((y, t))
    return labels


def ribbon(ch):
    fours = [t for t in ch if size(t) == 4]
    nodes = [t for t in ch if size(t) in (3, 4)]
    if len(fours) < 2:
        return set()
    weak, strong = adj(nodes, 2), adj(nodes, 3)
    collected = set()
    for i, v in enumerate(fours[:-1]):
        ends = [y for y in fours[i + 1:] if size(y & v) < 3]
        if not ends:
            continue
        a, b = supports(v, weak), supports(v, strong)
        for y in ends:
            collected.update(s for s in a[y] if not any(inside(t, s) for t in b[y]))
    return mins(collected)


def direct(ch, n):
    ends = [s for s in ch if size(s) == 4]
    # Any failure must contain two distinct ends in different triple classes.
    pairs = {a | b for a, b in combinations(ends, 2) if size(a & b) < 3}
    candidates = set()
    full = (1 << n) - 1
    for v in pairs:
        rem = full ^ v
        h = rem
        while True:
            candidates.add(v | h)
            if not h:
                break
            h = (h - 1) & rem
    bad = set()
    for u in candidates:
        e, p = graph(ch, u)
        if e > p:
            bad.add(u)
    return mins(bad)


def fence(k):
    dirs = [1, 1] + [(-1) ** (v + 1) for v in range(k)]
    dirs.extend([-dirs[-1]] * 2)
    n = len(dirs) + 2
    edges = [(0, v) for v in range(1, n)]
    for i, sign in enumerate(dirs, 1):
        edges.append((i, i + 1) if sign == 1 else (i + 1, i))
    return rel(n, edges)


def samples():
    y = [(0, 1), (1, 2), (1, 3), (2, 4), (3, 5)]
    return [
        ("Y6", rel(6, y), 2, 1),
        ("Y6top", rel(7, y + [(4, 6), (5, 6)]), 1, 1),
        ("Y5", rel(5, y[:-1]), 1, 1),
        ("twoedges", rel(4, [(0, 1), (2, 3)]), 0, 0),
        ("Y6+edge", rel(8, y + [(6, 7)]), 2, 1),
    ]


def census():
    levels = {()}
    counts, minimal, failures, hosts = [], [], [], []
    for n in range(8):
        counts.append(len(levels))
        mb = fail = contains = 0
        for r in levels:
            ch = chains(r)
            full = (1 << n) - 1
            e, p = graph(ch, full)
            check((e, p) == local(ch), "graph/local")
            ant, truth = ribbon(ch), direct(ch, n)
            check(ant == truth, "all induced supports")
            mb += full in truth
            fail += e > p
            contains += bool(truth)
        minimal.append(mb)
        failures.append(fail)
        hosts.append(contains)
        if n < 7:
            levels = {t for r in levels for t in extend(r)}
    check(counts == [1, 1, 2, 5, 16, 63, 318, 2045], "order counts")
    check(minimal == [0, 0, 0, 0, 0, 0, 3, 4], "induced-minimal counts")
    print("orders", counts, "bad", failures, "minimal", minimal, "hosts-with-witness", hosts)

def raw(r, label, expect):
    # Unknowns S(i,j)^h. Multiplication by one matrix unit is a partial
    # injection of basis units into basis units, so each mixed equation
    # identifies two variables, or a variable with the zero sentinel -1.
    units = [(a, b) for a, row in enumerate(r) for b in bits(row)]
    loc = {z: i for i, z in enumerate(units)}
    d = len(units)
    ran = range(d)
    mul = [[loc[a, v] if b == u else -1 for u, v in units] for a, b in units]
    lpre, rpre = [{} for i in ran], [{} for i in ran]
    for i, j in product(ran, repeat=2):
        h = mul[i][j]
        if h >= 0:
            lpre[i][h] = j
            rpre[j][h] = i

    def tub(i, j, h):
        return (i * d + j) * d + h if min(i, j, h) >= 0 else -1

    def mat(i, h):
        return i * d + h if min(i, h) >= 0 else -1

    space = UF(range(-1, d ** 3))
    for i, j, k, h in product(ran, repeat=4):
        t = tub(i, j, rpre[k].get(h, -1))
        for v in (tub(mul[i][j], k, h), tub(i, mul[j][k], h), tub(j, k, lpre[i].get(h, -1))):
            space.link(t, v)
    cent = UF(range(-1, d * d))
    for i, j, h in product(ran, repeat=3):
        t = mat(mul[i][j], h)
        cent.link(t, mat(i, rpre[j].get(h, -1)))
        cent.link(t, mat(j, lpre[i].get(h, -1)))

    sq = set().union(*(set(row) for row in mul)) - {-1}
    ann = {i for i in ran if all(mul[i][j] < 0 and mul[j][i] < 0 for j in ran)}
    groups, images = defaultdict(set), defaultdict(set)
    invisible = set()
    for i, j, h in product(ran, repeat=3):
        v = tub(i, j, h)
        g = space.root(v)
        if g >= 0:
            groups[g].add(v)
        if i not in sq and j not in sq and h in ann:
            invisible.add(v)
        else:
            f = cent.root(mat(mul[i][j], h))
            if f >= 0:
                images[f].add(v)
    check(all(groups.get(x) == {x} for x in invisible), "raw annihilator independence")
    free = {g: vs for g, vs in groups.items() if g not in invisible}
    # Directly match supports of raw free and centroid columns, not just ranks.
    ch = chains(r)
    maximal = [s for s in ch if not any(s != t and inside(s, t) for t in ch)]
    for cut, actual in ((3, free), (2, images)):
        cc = clusters(maximal, cut)
        expected = defaultdict(set)
        for i, j in product(ran, repeat=2):
            h = mul[i][j]
            if h < 0 or tub(i, j, h) in invisible:
                continue
            a, b = units[i]
            c = units[j][1]
            tri = (1 << a) | (1 << b) | (1 << c)
            rep = next(s for s in maximal if inside(tri, s))
            expected[cc[rep]].add(tub(i, j, h))
        support = lambda dic: {frozenset(v) for v in dic.values()}
        check(support(expected) == support(actual), "raw column support")
    e, p = len(free), len(images)
    check((e, p) == expect, "raw quotient dimensions")

    # Expand the raw associator S(S(i,j),k)^h - S(i,S(j,k))^h in the
    # independent coordinates just solved above. Never impose associativity
    # on the annihilator-valued subspace before doing this calculation.
    nonzero = {2: 0, 3: 0}
    polynomials = []
    terms = {(i, j): [(h, space.root(tub(i, j, h))) for h in ran
                      if space.root(tub(i, j, h)) >= 0] for i, j in product(ran, repeat=2)}
    for i, j, k in product(ran, repeat=3):
        out = defaultdict(lambda: defaultdict(int))
        for u, x in terms[i, j]:
            for h, y in terms[u, k]:
                out[h][tuple(sorted((x, y)))] += 1
        for u, x in terms[j, k]:
            for h, y in terms[i, u]:
                out[h][tuple(sorted((x, y)))] -= 1
        for poly in out.values():
            mon = [(a, b, c) for (a, b), c in poly.items() if c]
            if not mon:
                continue
            check(all(a in invisible and b in invisible for a, b, _ in mon), "mixed associator")
            polynomials.append(mon)
            for q in nonzero:
                nonzero[q] += any(c % q for _, _, c in mon)

    # Enumerate scalar slices, not all q^dim(B) when the latter is huge.
    for q in (2, 3):
        proper = 0
        for weights in product(range(q), repeat=e):
            value = {v: a for a, vs in zip(weights, free.values()) for v in vs}
            proper += all(len({value[v] for v in vs}) == 1 for vs in images.values())
        check(proper == q ** p, "finite-field proper numerator")
        check((nonzero[q] > 0) == (label in ("twoedges", "Y6+edge")), "quadratic residual")
        if label == "Y6+edge":
            # Isolated edge t is in Ann but not in J^2; z is in Ann intersect J^2.
            t, a, z = loc[6, 7], loc[0, 1], loc[0, 4]
            b1, b2 = tub(t, t, t), tub(a, t, z)
            check({b1, b2} <= invisible, "nonlinear active fixture")
            def vanishes(nonzero_vars):
                return all(sum(c for x, y, c in f if x in nonzero_vars and y in nonzero_vars) % q == 0
                           for f in polynomials)
            check(vanishes({b1}) and vanishes({b2}) and not vanishes({b1, b2}), "active nonadditive")
        if label == "twoedges":
            # Directly evaluate every two-dimensional law, and a nonadditive witness.
            def assoc(w):
                for i, j, k, h in product(ran, repeat=4):
                    left = sum(w[tub(i, j, u)] * w[tub(u, k, h)] for u in ran)
                    right = sum(w[tub(j, k, u)] * w[tub(i, u, h)] for u in ran)
                    if (left - right) % q:
                        return False
                return True
            count = 0
            for w in product(range(q), repeat=d ** 3):
                ok = all(not sum(c * w[a] * w[b] for a, b, c in f) % q for f in polynomials)
                check(ok == assoc(w), "raw quadratic evaluation")
                count += ok
            a, b = [0] * 8, [0] * 8
            a[tub(0, 0, 1)] = 1
            b[tub(1, 1, 0)] = 1
            check(assoc(a) and assoc(b) and not assoc([x + y for x, y in zip(a, b)]), "nonadditive")
            print("all two-dimensional laws", q, count, "of", q ** 8)
    print("raw", label, d, len(invisible), e, p, nonzero[2], nonzero[3])


def smoke():
    single = rel(3, [(0, 1), (1, 2)])
    check(single == (6, 4, 0), "closure")
    ex = samples()
    for name, r, e, p in ex:
        ch = chains(r)
        full = (1 << len(r)) - 1
        check(graph(ch, full) == (e, p), "sample G")
        check(local(ch) == (e, p), "sample union-find")
        check(direct(ch, len(r)) == ribbon(ch), "sample support")
    for k in (0, 1, 3, 8):
        r = fence(k)
        ch = chains(r)
        check(len(r) == k + 6, "fence size")
        check(sum(size(t) == 4 for t in ch) == 2, "exactly two ends")
        check(not any(size(t) > 4 for t in ch), "fence height")
        check(local(ch) == (2, 1), "fence gap")
        check(ribbon(ch) == {(1 << len(r)) - 1}, "fence support")
    check(mins([1, 3, 6]) == {1, 6}, "antichain pruning")
    check(canon(single) == canon(rel(3, [(2, 1), (1, 0)])), "canonical relabeling")
    check(len(set(extend((2, 0)))) == 3, "downsets of chain")
    labels = supports(3, {3: [5, 9], 5: [3, 17], 9: [3, 17], 17: [5, 9]})
    check(labels[17] == {23, 27}, "retain incomparable supports")
    print("smoke OK")


def full_run():
    smoke()
    for label, r, e, p in samples():
        raw(r, label, (e, p))
    census()
    for k in range(9):
        r = fence(k)
        ch = chains(r)
        check(direct(ch, len(r)) == ribbon(ch) == {(1 << len(r)) - 1}, "full fence")
    print("fences n=6..14 checked on all relevant induced sets")

# Physical single-line mutants. Entries target the implementation above, not its pass/fail checks.
MUTANTS = (
    ("r[a] |= r[b]", "r[a] |= 0", "smoke"),
    ("if r[a] >> b & 1:", "if a == b:", "smoke"),
    ("if any(r[v] & low and", "if any(r[v] & low or", "smoke"),
    ("if not any(inside(s, t) for s in keep):", "if not any(inside(t, s) for s in keep):", "smoke"),
    ("size(v & w) >= j", "size(v & w) > j", "smoke"),
    ("if not any(inside(s, t) for t in maximal):", "if all(s == t for t in maximal):", "smoke"),
    ("active = [s for s in maximal if size(s) >= 4]", "active = [s for s in maximal if size(s) > 4]", "smoke"),
    ("clusters(maximal, 3), clusters(maximal, 2)", "clusters(maximal, 2), clusters(maximal, 2)", "smoke"),
    ("clusters(maximal, 3), clusters(maximal, 2)", "clusters(maximal, 3), clusters(maximal, 3)", "smoke"),
    ("if size(t) == j + 1:", "if size(t) == j + 1 and not (t & 1):", "smoke"),
    ("u, v = joined(2), joined(3)", "u, v = joined(2), UF(s for s in ch if size(s) == 3)", "smoke"),
    ("u, v = joined(2), joined(3)", "u, v = UF(s for s in ch if size(s) == 2), joined(3)", "smoke"),
    ("return len(e), len(p)", "return len(p), len(e)", "smoke"),
    ("labels[start].add(start)", "labels[start].add(0)", "smoke"),
    ("t = s | y", "t = x | y", "smoke"),
    ("if not any(inside(w, t) for w in old):", "if not old:", "smoke"),
    ("fours = [t for t in ch if size(t) == 4]", "fours = [t for t in ch if size(t) == 5]", "smoke"),
    ("if size(t) in (3, 4)]", "if size(t) == 4]", "smoke"),
    ("adj(nodes, 2), adj(nodes, 3)", "adj(nodes, 3), adj(nodes, 3)", "smoke"),
    ("adj(nodes, 2), adj(nodes, 3)", "adj(nodes, 2), adj(nodes, 2)", "smoke"),
    ("if size(y & v) < 3]", "if size(y & v) < 2]", "smoke"),
    ("if not any(inside(t, s) for t in b[y])", "if any(inside(t, s) for t in b[y])", "smoke"),
    ("if e > p:", "if e < p:", "smoke"),
    ("(-1) ** (v + 1)", "(-1) ** v", "smoke"),
    ("dirs.extend([-dirs[-1]] * 2)", "dirs.extend([dirs[-1]] * 2)", "smoke"),
    ("if sign == 1 else", "if sign >= -1 else", "smoke"),
    ("if i not in sq and j not in sq and h in ann:", "if (i not in sq or j not in sq) and h in ann:", "raw"),
    ("cent.link(t, mat(i, rpre[j].get(h, -1)))", "cent.link(t, -1)", "raw"),
    ("if f >= 0:", "if f > d * d:", "raw"),
    ("out[h][tuple(sorted((x, y)))] -= 1", "out[h][tuple(sorted((x, y)))] += 1", "raw"),
    ("if b == u else -1", "if b == u and a != 0 else -1", "raw"),
)


def check_source(path):
    data = path.read_bytes()
    check(data.isascii() and b"\r" not in data and data.endswith(b"\n"), "ASCII/LF")
    check(max(map(len, data.splitlines())) <= 115, "line length")
    tree = ast.parse(data)
    check(not any(isinstance(t, (ast.Div, ast.Assert)) for t in ast.walk(tree)), "syntax rules")
    check(all(isinstance(t.value, (str, int, bytes, type(None))) for t in ast.walk(tree)
              if isinstance(t, ast.Constant)), "constant types")


def invoke(path, opt, args):
    flags = ["-B", "-S"] + (["-O"] if opt else [])
    return subprocess.run([sys.executable] + flags + [str(path)] + args, capture_output=True, timeout=900)


def mutate():
    path = Path(__file__).resolve()
    check_source(path)
    results = [invoke(path, opt, []) for opt in (False, True)]
    check(all(v.returncode == 0 and not v.stderr for v in results), "parent baselines")
    check(results[0].stdout == results[1].stdout, "baseline bytes")
    head, tail = path.read_bytes().decode("ascii").split("# Physical single-line mutants.", 1)
    with tempfile.TemporaryDirectory() as tmp:
        physical = Path(tmp, "referee_child.py")
        for i, (old, new, mode) in enumerate(MUTANTS):
            check(head.count(old) == 1 and "\n" not in new, "single location " + str(i + 1))
            changed = head.replace(old, new) + "# Physical single-line mutants." + tail
            physical.write_bytes(changed.encode("ascii"))
            runs = [invoke(physical, opt, ["--" + mode]) for opt in (False, True)]
            check(all(v.returncode == 7 and not v.stderr for v in runs), "survived/crashed " + str(i + 1))
            check(runs[0].stdout == runs[1].stdout and b"REJECT " in runs[0].stdout, "mutation stdout")
            print("physical mutant", i + 1, runs[0].stdout.decode("ascii").splitlines()[-1])
    print("baseline and", len(MUTANTS), "physical mutant pairs: identical stdout, empty stderr")


def entry():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    args = sys.argv[1:]
    if not args:
        full_run()
    elif args == ["--smoke"]:
        smoke()
    elif args == ["--raw"]:
        name, r, e, p = samples()[0]
        raw(r, name, (e, p))
    elif args == ["--mutate"]:
        mutate()
    else:
        raise Failure("unknown argument")


if __name__ == "__main__":
    try:
        entry()
    except Failure as exc:
        print("REJECT", str(exc))
        sys.exit(7)

