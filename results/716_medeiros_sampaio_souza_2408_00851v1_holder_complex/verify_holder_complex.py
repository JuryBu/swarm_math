"""Finite exact regression tests for weighted loopless multigraph normal forms."""
import itertools as it
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", errors="strict", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", errors="strict", newline="\n")


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def edge(idx, a, b, w):
    need(a != b, "self-loop outside domain")
    return (idx, min(a, b), max(a, b), w)


def state(vertices, edges):
    return (tuple(sorted(vertices)), tuple(sorted(edges)))


def build(n, raw):
    need(n >= 0, "bad vertex count")
    need(all(0 <= x < n and 0 <= y < n for x, y, _ in raw), "bad endpoint")
    vs = [1 << i for i in range(n)]
    es = [edge(2 * i, vs[x], vs[y], w) for i, (x, y, w) in enumerate(raw)]
    return state(vs, es)


def cut_bfs(es, row):
    j, a, b, _ = row
    seen = {a}
    work = [a]
    while work:
        v = work.pop()
        for k, x, y, _ in es:
            if k == j:
                continue
            if x == v or y == v:
                z = y if x == v else x
                if z not in seen:
                    seen.add(z)
                    work.append(z)
    return b not in seen


def moves(g, t):
    _, es = g
    out = set()
    for row in es:
        _, a, b, w = row
        if w > t or cut_bfs(es, row):
            out.add((a, b))
    return sorted(out)


def step(g, pair, t):
    vs, es = g
    a, b = pair
    need(a > 0 and b > 0, "auxiliary moved")
    ab = a | b
    vertices = set(vs) - {a, b}
    vertices.add(ab)
    ans = []
    group = [r for r in es if (r[1], r[2]) == pair]
    heavy = any(r[3] > t for r in group)
    need(heavy or (len(group) == 1 and cut_bfs(es, group[0])), "illegal move")
    for j, x, y, w in es:
        if (x, y) == pair:
            if heavy and w <= t:
                aux = -(j + 1)
                vertices.add(aux)
                ans.append(edge(j, ab, aux, w))
                ans.append(edge(j + 1, ab, aux, w))
        else:
            xx = ab if x in pair else x
            yy = ab if y in pair else y
            ans.append(edge(j, xx, yy, w))
    return state(vertices, ans)


def bridges(g):
    vs, es = g
    adj = {v: [] for v in vs}
    for j, a, b, w in es:
        adj[a].append((b, j))
        adj[b].append((a, j))
    depth = {}
    low = {}
    cuts = set()

    def dfs(v, parent):
        depth[v] = len(depth)
        low[v] = depth[v]
        for z, j in adj[v]:
            if j == parent:
                continue
            if z in depth:
                low[v] = min(low[v], depth[z])
            else:
                dfs(z, j)
                low[v] = min(low[v], low[z])
                if low[z] > depth[v]:
                    cuts.add(j)

    for v in vs:
        if v not in depth:
            dfs(v, None)
    return cuts


def regions(vs, rows):
    sets = [{v} for v in vs]
    for a, b in rows:
        aa = next(x for x in sets if a in x)
        bb = next(x for x in sets if b in x)
        if aa != bb:
            sets.remove(bb)
            aa.update(bb)
    return sets


def predicted(g, t):
    vs, es = g
    cuts = bridges(g)
    equiv = regions(vs, [(a, b) for j, a, b, w in es if w > t or j in cuts])
    name = {x: sum(c) for c in equiv for x in c}
    ansv = set(name.values())
    anse = []
    for j, a, b, w in es:
        if w > t or j in cuts:
            continue
        x, y = name[a], name[b]
        if x != y:
            anse.append(edge(j, x, y, w))
        else:
            v = -1 - j
            ansv.add(v)
            anse.extend([edge(j, x, v, w), edge(j + 1, x, v, w)])
    return state(ansv, anse), len(vs) - len(equiv)


def rank(vs, rows):
    return len(rows) - len(vs) + len(regions(vs, rows))


def audit(n, raw, t=2):
    g = build(n, raw)
    ans, length = predicted(g, t)
    vs, es = g
    need(bridges(g) == {r[0] for r in es if cut_bfs(es, r)}, "bridge disagreement")
    allpairs = [(a, b) for _, a, b, _ in es]
    high = [(a, b) for _, a, b, w in es if w > t]
    outpairs = [(a, b) for _, a, b, _ in ans[1]]
    need(rank(ans[0], outpairs) == rank(vs, allpairs) - rank(vs, high), "rank formula")
    seen = set()
    stack = [(g, 0)]
    branches = 0
    while stack:
        h, d = stack.pop()
        if (h, d) in seen:
            continue
        seen.add((h, d))
        need(d <= length, "long path")
        m = moves(h, t)
        branches += len(m)
        if not m:
            need(h == ans and d == length, "wrong named terminal or length")
        for p in m:
            stack.append((step(h, p, t), d + 1))
    return len(seen), branches


def weighted_key(g):
    vs, es = g
    by = {}
    for v in vs:
        sig = tuple(sorted(w for _, a, b, w in es if v in (a, b)))
        by.setdefault(sig, []).append(v)
    blocks = [by[k] for k in sorted(by)]
    best = None
    for order in it.product(*(it.permutations(bl) for bl in blocks)):
        ix = {v: i for i, v in enumerate(it.chain.from_iterable(order))}
        key = tuple(sorted((min(ix[a], ix[b]), max(ix[a], ix[b]), w) for _, a, b, w in es))
        if best is None or key < best:
            best = key
    return (len(vs), best)


def scales():
    count = 0
    for xs in it.product(range(4), repeat=3):
        rows = [(a, b, w) for (a, b), w in zip(it.combinations(range(3), 2), xs) if w]
        for companions in ([], [(0, 1, 1), (0, 1, 2), (0, 1, 3)]):
            g = build(3, rows + companions)
            for b in (1, 2, 3):
                big, _ = predicted(g, b)
                vs, es = big
                ix = {v: i for i, v in enumerate(vs)}
                rebased = build(len(vs), [(ix[x], ix[y], w) for _, x, y, w in es])
                for c in range(1, b + 1):
                    two, _ = predicted(rebased, c)
                    one, _ = predicted(g, c)
                    need(weighted_key(two) == weighted_key(one), "threshold composition")
                    count += 1
    return count


def fixtures():
    try:
        build(2, [(0, 0, 1)])
    except ValueError:
        pass
    else:
        raise ValueError("loop accepted")
    raw = [(0, 1, 3), (0, 1, 4), (0, 1, 1), (0, 1, 2), (1, 2, 3),
           (0, 2, 2), (2, 3, 1), (3, 4, 1), (4, 5, 2), (5, 3, 1)]
    a, length = predicted(build(7, raw), 2)
    want = state([15, 16, 32, 64, -5, -7, -11],
                 [(4, -5, 15, 1), (5, -5, 15, 1), (6, -7, 15, 2), (7, -7, 15, 2),
                  (10, -11, 15, 2), (11, -11, 15, 2), (14, 15, 16, 1), (16, 16, 32, 2), (18, 15, 32, 1)])
    need(a == want and length == 3, "explicit terminal")
    need(moves(build(7, raw), 2) == [(1, 2), (2, 4), (4, 8)], "three initial moves")
    audit(7, raw)
    audit(0, [])
    audit(2, [(0, 1, 2), (0, 1, 1)])
    audit(4, [(0, 1, 3), (1, 2, 3), (0, 2, 4), (2, 3, 2)])
    audit(3, [(0, 1, 1), (1, 2, 1), (0, 2, 1)])
    audit(2, [(0, 1, 1)] * 5 + [(0, 1, 3)])
    return True


def topology_key(n, rows):
    # Canonical relabeling within degree classes; omit permutations of unused vertices.
    degree = [sum(i in p for p in rows) for i in range(n)]
    blocks = [[i for i in range(n) if degree[i] == k] for k in sorted(set(degree)) if k]
    best = None
    for groups in it.product(*(it.permutations(c) for c in blocks)):
        mapping = {v: i for i, v in enumerate(it.chain.from_iterable(groups))}
        key = tuple(sorted(tuple(sorted((mapping[x], mapping[y]))) for x, y in rows))
        if best is None or key < best:
            best = key
    return best


def topologies(n):
    # Every loopless multigraph with k edges loses one edge to one of our (k-1)-edge orbits.
    layer = {()}
    for _ in range(4):
        layer = {topology_key(n, h + (xy,)) for h in layer for xy in it.combinations(range(n), 2)}
        yield from sorted(layer)


def exhaustive():
    totals = []
    for n in range(3, 8):
        count = states = branches = 0
        pairs = list(it.combinations(range(n), 2))
        atoms = [(a, b, w) for a, b in pairs for w in (1, 2, 3)]
        def visit(edges):
            nonlocal count, states, branches
            s, e = audit(n, edges)
            count += 1
            states += s
            branches += e
        for k in range(3):
            for raw in it.combinations_with_replacement(atoms, k):
                visit(raw)
        for graph in topologies(n):
            for weights in it.product((1, 2, 3), repeat=len(graph)):
                visit([(a, b, w) for (a, b), w in zip(graph, weights)])
        if n == 4:
            for weights in it.product(range(4), repeat=len(pairs)):
                visit([(a, b, w) for (a, b), w in zip(pairs, weights) if w])
        if n == 3:
            bags = [x for k in range(3) for x in it.combinations_with_replacement((1, 2, 3), k)]
            for choice in it.product(bags, repeat=3):
                visit([(a, b, w) for (a, b), bag in zip(pairs, choice) for w in bag])
        for tpl in it.product((1, 3), repeat=n):
            cycle = [(i, (i + 1) % n, w) for i, w in enumerate(tpl)]
            visit(cycle)
            visit(cycle + [(0, 1, 2), (0, n - 1, 3)])
            visit(cycle + [(0, 2, 2), (0, 2, 1)])
        totals.append((n, count, states, branches))
    return totals


# Each triple changes one physical source line in the implementation, never the oracle fixture.
MUTANTS = (
    ('need(a != b, "self-loop outside domain")', 'need(True, "self-loop outside domain")'),
    ('return (idx, min(a, b), max(a, b), w)', 'return (idx, max(a, b), min(a, b), w)'),
    ('vs = [1 << i for i in range(n)]', 'vs = [2 << i for i in range(n)]'),
    ('edge(2 * i, vs[x], vs[y], w)', 'edge(i, vs[x], vs[y], w)'),
    ('if k == j:', 'if k != j:'),
    ('z = y if x == v else x', 'z = x if x == v else y'),
    ('return b not in seen', 'return b in seen'),
    ('if w > t or cut_bfs(es, row):', 'if w >= t or cut_bfs(es, row):'),
    ('out.add((a, b))', 'out.add((b, a))'),
    ('ab = a | b', 'ab = a & b'),
    ('vertices = set(vs) - {a, b}', 'vertices = set(vs) - {a}'),
    ('vertices.add(ab)', 'vertices.add(b)'),
    ('heavy = any(r[3] > t for r in group)', 'heavy = all(r[3] > t for r in group)'),
    ('if heavy and w <= t:', 'if heavy and w < t:'),
    ('aux = -(j + 1)', 'aux = -(j + 2)'),
    ('vertices.add(aux)', 'vertices.add(ab)'),
    ('ans.append(edge(j, ab, aux, w))', 'ans.append(edge(j, ab, aux, t))'),
    ('ans.append(edge(j + 1, ab, aux, w))', 'ans.append(edge(j, ab, aux, w))'),
    ('xx = ab if x in pair else x', 'xx = x'),
    ('yy = ab if y in pair else y', 'yy = y'),
    ('if j == parent:', 'if j != parent:'),
    ('low[v] = min(low[v], depth[z])', 'low[v] = max(low[v], depth[z])'),
    ('if low[z] > depth[v]:', 'if low[z] >= depth[v]:'),
    ('cuts.add(j)', 'cuts.add(v)'),
    ('if aa != bb:', 'if aa == bb:'),
    ('aa.update(bb)', 'aa.update(aa)'),
    ('if w > t or j in cuts])', 'if w > t and j in cuts])'),
    ('name = {x: sum(c) for c in equiv for x in c}', 'name = {x: min(c) for c in equiv for x in c}'),
    ('if w > t or j in cuts:', 'if w >= t or j in cuts:'),
    ('v = -1 - j', 'v = -2 - j'),
    ('anse.append(edge(j, x, y, w))', 'anse.append(edge(j, x, y, t))'),
    ('len(vs) - len(equiv)', 'len(vs) + len(equiv)'),
)


def mutations():
    src = Path(__file__).read_text(encoding="ascii")
    pos = src.index("# Each triple")
    original, tail = src[:pos], src[pos:]
    need(sys.version_info >= (3, 9), "Python 3.9+ required")
    with tempfile.TemporaryDirectory() as td:
        for a, b in MUTANTS:
            need(original.count(a) == 1 and "\n" not in a + b, "mutation anchor")
            candidate = original.replace(a, b) + tail
            need(sum(x != y for x, y in zip(src.splitlines(), candidate.splitlines())) == 1, "single line")
            compile(candidate, "<mutant>", "exec")
            script = Path(td).joinpath("probe.py")
            script.write_bytes(candidate.encode("ascii"))
            flags = ["-B", "-S"]
            if sys.flags.optimize:
                flags += ["-O"]
            run = subprocess.run([sys.executable] + flags + [str(script), "--fixture"], capture_output=True)
            need(run.returncode != 0, "surviving mutant " + a)
    print("PASS physical single-line mutants %d/%d" % (len(MUTANTS), len(MUTANTS)))


def main():
    if sys.argv[1:] == ["--mutate"]:
        mutations()
    elif sys.argv[1:] == ["--fixture"]:
        fixtures()
    else:
        need(not sys.argv[1:], "unknown arguments")
        fixtures()
        count = scales()
        print("Threshold compositions checked by weight-preserving relabeling:", count)
        rows = exhaustive()
        for n, count, states, branches in rows:
            print("n=%d inputs=%d states=%d branches=%d" % (n, count, states, branches))
        print("PASS named normal forms, weights, all histories, lengths, rank and loop boundary")


if __name__ == "__main__":
    main()
