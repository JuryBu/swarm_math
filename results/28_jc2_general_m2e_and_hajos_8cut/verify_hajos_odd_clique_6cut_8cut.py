"""Deterministic theorem replay and unique source mutations. Python 3.9, no extras."""
import ast
import hashlib
import itertools
import sys
from pathlib import Path
from types import SimpleNamespace

ENGINE = Path(__file__).with_name("engine_hajos_8cut_bags.py")


class CheckError(RuntimeError):
    pass


def need(ok, label):
    if not ok:
        raise CheckError(label)


def load(src):
    g = {"__name__": "hajos_8c_snapshot"}
    exec(compile(src, "engine", "exec"), g)
    return SimpleNamespace(**g)


def matchings(vertices):
    if not vertices:
        yield ()
        return
    i = vertices[0]
    for j in vertices[1:]:
        for pp in matchings(tuple(t for t in vertices if t not in (i, j))):
            yield ((i, j),) + pp


def tab(n, pairs):
    return tuple(next((j if u == i else u for u, j in pairs if u == i or j == i), -1) for i in range(n))


def comp(p, q):
    blocks = [{i} for i in range(len(p))]
    for a in (p, q):
        for i, j in enumerate(a):
            if j < 0:
                continue
            u = next(x for x in blocks if i in x)
            v = next(x for x in blocks if j in x)
            if u != v:
                u.update(v)
                blocks.remove(v)
    return sum(all(p[i] >= 0 and q[i] >= 0 for i in x) for x in blocks)


def geom(cy):
    return {tuple(sorted((c[i - 1], x))) for c in cy for i, x in enumerate(c)}


def geom_ok(g, cy):
    return geom(cy) == set(g) and sum(map(len, cy)) == len(g) and all(len(set(c)) == len(c) >= 3 for c in cy)


def verify_pm(a):
    pp = ((0, 3), (1, 2))
    need(a.pairmap(5, pp) == list(tab(5, pp)), "pairmap")
    need(a.forced([0, 1, 1, 2, 2, 3]) == [-1, 2, 1, 4, 3, -1], "zero path")
    fix = [-1, 2, 1, -1, -1, -1]
    need(a.contract(fix, [1, 0, 3, 2, 5, 4]) == {0: 3, 3: 0, 4: 5, 5: 4}, "contract")
    need(a.closed([-1, 2, 1, -1], [-1, 2, 1, -1]) == 1, "closed partial")
    for n in (4, 6):
        mats = [tab(n, p) for p in matchings(tuple(range(n)))]
        for m in mats:
            for t in mats:
                s = tab(n, a.common(dict(enumerate(m)), dict(enumerate(t))))
                need(min(s) >= 0 and comp(m, s) == comp(t, s) == 1, "common mate")
    swap = (0, 1, 2, 4, 3, 5)
    p0, q0, k0 = a.partners(list(range(6)), list(range(6)), swap)
    need(comp(q0, [i ^ 1 for i in range(6)]) == 1, "right base conjugation")
    l = [0, 1, 1, 2, 2, 3, 3, 4]
    f = (6, 7, 0, 4, 2, 3, 1, 5)
    for r, perm, expected in ((l, f, 3), (list(range(8)), f, 1), (l, (1, 3, 4, 0, 7, 5, 6, 2), None)):
        p, q, k = a.partners(l, r, perm)
        qq = [perm.index(q[j]) for j in perm]
        mm = [i ^ 1 for i in range(8)]
        need(comp(p, mm) == comp(q, mm) == 1 and comp(p, qq) == k and expected in (None, k), "skew labels")


def verify_walecki(a):
    for n in (7, 15, 21, 23):
        w = list(a.walecki(n))
        need(len(w) == (n - 1) // 2 and geom_ok(itertools_to_set(n), w), "Hamilton partition")
    left = [0, 1, 1, 2, 2, 3, 3, 4]
    f = (6, 7, 0, 4, 2, 3, 1, 5)
    p, q, k = a.partners(left, left, f)
    h = a.ordered(15, left, p)
    pure, seg = a.split_shore(15, left, h)
    need(len(pure) == 6 and list(p) == [seg[i][0] for i in range(8)], "open circle")
    need(all(len(c) == 15 for c in pure), "intact length")
    rev = a.split_shore(15, [0, 14, 3, 8, 7, 4], {})[1]
    need(all(path[0] == [0, 14, 3, 8, 7, 4][i] for i, (_, path) in rev.items()), "mixed direction")
    for i, (j, path) in seg.items():
        need((path[0], path[-1]) == (left[i], left[j]) and seg[j][1] == path[::-1], "segment orientation")
    g = itertools_to_set(15) - {(i, i + 1) for i in range(4)}
    need(a.cover(g | {(20, 21), (21, 22), (20, 22)}, pure + [[20, 21, 22]]) is False, "cover incomplete")
    need(not a.cover({(0, 1)}, [[0, 1]]), "length two")
    non_simple = [[0, 1, 2, 0, 3, 4]]
    need(not a.cover(geom(non_simple), non_simple), "repeated vertex without repeated edge")
    need(not a.cover({(0, 1), (1, 2), (0, 2)}, [[0, 1, 2]] * 2), "duplicate edges")
    need(a.cover({(0, 1), (1, 2), (0, 2)}, [[0, 1, 2]]), "triangle cover")
    need(a.physical([[0, 3, 1], [4, 2]], 5) == [0, 3, 3, 1, 4, 2], "physical labels")


def itertools_to_set(n):
    return set(itertools.combinations(range(n), 2))


def verify_patch(a):
    dd = a.templates()
    hist = sorted(x[0] for x in dd.values())
    need(hist == [1] + [2] * 13 + [3] * 9 + [4], "stable palette")
    path = [[0, 1, 2, 3, 4]]
    f = [6, 7, 0, 4, 2, 3, 1, 5]
    need(a.patch(f, dd) is not None, "patch")
    for n, m in ((15, 17), (21, 23)):
        res = a.forest(n, m, path, path, f)
        edges = itertools_to_set(n) | {(n + u, n + v) for u, v in itertools.combinations(range(m), 2)}
        for i in range(4):
            edges.remove((i, i + 1))
            edges.remove((n + i, n + i + 1))
        pp = (0, 1, 1, 2, 2, 3, 3, 4)
        edges.update((pp[i], n + pp[t]) for i, t in enumerate(f))
        need(res["method"] == "recolored" and res["bound_met"] and geom_ok(edges, res["cycles"]), "lift both shores")
    for width in (5, 6):
        coords = (0, 2, 1, width - 1, 3)
        p, colors = a.signature(coords)
        for n in (15, 23):
            phys = a.physical([coords], n)
            intact, seg = a.split_shore(n, phys, {})
            need(colors == (n - 1) // 2 - len(intact) and p == tuple(seg[i][0] for i in range(8)), "signature from graph")


def verify_bag(a):
    for h in (5, 6):
        n = 2 * h
        ports = [(0, 0), (2, 0), (0, 1), (0, 2), (0, 1), (0, 2)] + [(1, i) for i in range(n - 6)]
        pairs = [(i, i + 1, i) for i in range(0, n, 2)]
        bridges = [[(0, 0), (1, 1)], [(1, 2), (2, 0)]]
        rr = a.route_tree([n] * 3, bridges, ports, pairs)
        need(rr is not None and len(rr) == h, "routing success")
        need(rr[0] == [(0, 0), (1, 1), (1, 2), (2, 0)], "route direction")
        need(rr[1] == [(0, 1), (0, 2)] and len(rr[2]) == 3 and rr[2][1] not in ports, "parallel relay")
        for pp, (i, j, _) in zip(rr, pairs):
            need(pp[0] == ports[i] and pp[-1] == ports[j] and len(set(pp)) == len(pp), "bag path")
        edges = [tuple(sorted((x, y))) for pp in rr for x, y in zip(pp, pp[1:])]
        need(len(set(edges)) == len(edges), "edge disjoint")
        q = pairs[:]
        q[2] = (4, 5, 2)
        need(a.route_tree([n] * 3, bridges, ports, q) is None, "physical collision")
        ports2 = ports[:]
        ports2[3] = (2, 1)
        need(a.route_tree([n] * 3, bridges, ports2, pairs) is None, "bridge load")
        ports2 = [(0, i) for i in range(n)]
        found = a.bag_find([n], [], ports2, list(itertools.chain.from_iterable((i, i) for i in range(h))), itertools.combinations(range(n), 2))
        need(found is not None and [t[:2] for t in found["pairs"]] == [(i, i + 1) for i in range(0, n, 2)], "labelled completion")
    need(a.bag_find([4], [], [(0, i) for i in range(4)], [0, 1, 0, 1], [(0, 1), (2, 3)]) is None, "color respected")
    need(a.route_tree([4], [], [(0, 0), (0, 0), (0, 1), (0, 2)], [(0, 1, 0), (2, 3, 0)])[0] == [(0, 0)], "zero endpoint")


def verify_rank(a):
    for mask in range(16):
        cols = [v for i, v in enumerate((3, 5, 9, 14)) if mask & (1 << i)]
        truth = {0}
        for v in cols:
            truth |= {w ^ v for w in truth}
        for t in range(16):
            need(a.span64(cols, t) == (t in truth), "augmented span")
    need(list(a.bits(0b101100)) == [2, 3, 5], "set bits")
    for n in (4, 6):
        adj = [((1 << n) - 1) ^ (1 << i) for i in range(n)]
        expected = set(matchings(tuple(range(n))))
        res = list(a.port_matchings(adj))
        need(len(res) == len(expected) and set(res) == expected, "canon")
    need(not list(a.port_matchings([2, 5, 2, 16, 40, 16])), "two odd connected components")


def verify_graph(a):
    for h in (3, 4):
        edges, fixed, q, cy = a.star_case(h)
        v = 2 * h
        need(geom_ok(edges, cy) and len(cy) == h and len(edges) == 5 * h - 1, "star repair")
        need(all((v - 1) in p for p in fixed) and [tuple((w[0], w[-1])) for w in fixed][:2] == [(0, 1), (2, 3)], "frozen A")
        need(q[:2] == [(0, 2), (1, 3)], "frozen B")
        need(a.cap_cost(v, v, h, h, h, h) == (h, v - 1), "apex budget")
        res = a.exact_graph(2 * v, edges, h, 5000)
        need(res["status"] == "YES" and geom_ok(edges, res["cycles"]), "stream exact")
        need(a.exact_graph(2 * v, edges, h - 1, 100)["status"] == "NO", "degree lower bound")
        need(a.exact_graph(2 * v, edges, h, 1)["status"] == "UNKNOWN", "cutoff")
    need(a.graph_rows(3, [(0, 1), (1, 2), (0, 2)]) == [6, 5, 3], "bits symmetric")
    for ed in ([(0, 1)], [(0, 0)], [(0, 1), (0, 1)]):
        try:
            a.graph_rows(3, ed)
        except ValueError:
            continue
        raise CheckError("invalid graph accepted")
    # Figure-eight has deg4; two triangles connected by a path would not be even.
    r = a.solve(dict(mode="graph", n=5, edges=[(0, 1), (1, 2), (0, 2), (0, 3), (3, 4), (0, 4)]))
    need(r["status"] == "YES" and len(r["cycles"]) == 2, "graph driver")


def verify_pool(a):
    for rows in ([3, 1, 2], [6, 3, 4], [3, 5, 6], [7, 2, 1], [0, 1, 7]):
        for ok in range(8):
            for pending in range(8):
                hit = any(all(bin(w & r).count("1") % 2 for j, r in enumerate(rows) if (pending >> j) & 1)
                          for w in range(8) if (w & ~ok) == 0)
                need(a.affine64(rows, pending, ok) == hit, "aug-rank GF2")
    cs = [[0, 1, 2], [0, 3, 4]]
    edges = sorted(geom(cs))
    gg, rr, cc = a.pool_data(5, edges, cs)
    need(gg == edges and rr == [1, 1, 2, 2, 1, 2] and cc == [19, 44], "candidate incidences")
    for budget in (1, 2):
        result = a.cadical_pool(5, edges, budget, cs + [cs[0]], use_sat=False)
        need(result["status"] == ("YES" if budget == 2 else "UNKNOWN"), "pool finite scope")
        if budget == 2:
            need(geom_ok(edges, result["cycles"]), "pool witness")
    need(a.cadical_pool(5, edges, 3, cs[:1], use_sat=False)["status"] == "UNKNOWN", "missing candidate")
    # Non-laminar candidates: first branch dead; second and third cover all rows.
    need(a.pool_search([3, 5, 2, 4], [3, 5, 10], 2) == [1, 2], "disjoint exact cover")
    need(a.pool_search([13, 2, 4, 8], [1, 2, 5, 9], 4) is None, "GF2 overlap not exact cover")
    need(a.pool_search([1], [1], 1, limit=0) is None, "node limit")


def verify_batch(a):
    class Matrix:
        def __init__(self, rows):
            self.rows = [[255 if x < 0 else x for x in row] for row in rows]
            self.shape = len(rows), len(rows[0])
        def __getitem__(self, index):
            i, j = index
            return self.rows[i][j]
    def identity(**_):
        return lambda fn: fn
    run = a.make_kernel(int, identity, range)
    m = [1, 0, 3, 2, 5, 4]
    p = [-1, -1, 3, 2, 5, 4]
    q = [1, 0, -1, -1, 5, 4]
    for partial, arr in ((False, [(m, m), (m, [2, 3, 0, 1, 5, 4])]), (True, [(p, q), (p, p), ([-1] * 6, p)])):
        out = [0] * len(arr)
        run(Matrix([x for x, y in arr]), Matrix([y for x, y in arr]), out, partial)
        ref = a.solve(dict(mode="single_k" if partial else "components", samples=arr))
        need(out == ref, "batch integer kernel")


def small_graphs(a):
    n = 5
    ee = sorted(itertools_to_set(n))
    allc = []
    for k in range(3, n + 1):
        for c in itertools.permutations(range(n), k):
            if c[0] == min(c) and c[1] < c[-1]:
                allc.append(sum(1 << ee.index(e) for e in geom([c])))
    opt = {0: 0}
    for mask in range(1, 1 << len(ee)):
        js = [opt[mask ^ c] for c in allc if c & mask == c and mask ^ c in opt]
        if js:
            opt[mask] = 1 + min(js)
    total = 0
    for mask, cost in opt.items():
        ed = [e for j, e in enumerate(ee) if mask & (1 << j)]
        for b in range(4):
            result = a.exact_graph(n, ed, b, 100000)
            need(result["status"] == ("YES" if b >= cost else "NO"), "five-vertex independent optimum")
        total += 1
    need(total == 64, "all five-vertex even graphs")


def exhaustive(a):
    # Independent all legal matchings for three edges; no reliance on the minimum formula.
    m = tuple(i ^ 1 for i in range(6))
    mm = [tab(6, p) for p in matchings(tuple(range(6)))]
    dist = {(p, q): comp(p, q) for p in mm for q in mm}
    shapes = [(0, 1, 2, 3, 4, 5), (0, 1, 1, 2, 3, 4), (0, 1, 1, 2, 2, 3)]
    def options(l):
        return [p for p in mm if dist[m, p] == 1 and all(p[i] == j for i in range(6) for j in range(i + 1, 6) if l[i] == l[j])]
    h3 = [0, 0, 0]
    for l in shapes:
        for r in shapes:
            for f in itertools.permutations(range(6)):
                if len({(l[i], r[v]) for i, v in enumerate(f)}) < 6:
                    continue
                rq = [tuple(f.index(q[j]) for j in f) for q in options(r)]
                best = min(dist[p, q] for p in options(l) for q in rq)
                p, q, k = a.partners(l, r, f)
                need(k == best == dist[tuple(p), tuple(f.index(q[j]) for j in f)], "h=3 brute min")
                h3[k] += 1
    need(h3 == [0, 5808, 256], "h=3 counts")
    l = [0, 1, 1, 2, 2, 3, 3, 4]
    dd = a.templates()
    # Verify all 2520 directed palettes directly on the actual smallest claimed clique.
    for coords in itertools.permutations(range(7), 5):
        uns, seg = a.split_shore(15, a.physical([coords], 15), {})
        need(a.signature(coords) == (tuple(seg[i][0] for i in range(8)), 7 - len(uns)), "full palette")
    h4 = [0, 0, 0, 0]
    costs = {}
    for f in itertools.permutations(range(8)):
        r = [l[j] for j in f]
        if len(set(zip(l, r))) != 8:
            continue
        k = a.optimum(a.forced(l), a.forced(r))
        h4[k] += 1
        if k != 3:
            continue
        x, y = a.patch(f, dd)
        lp, rp = [a.complete_perm(21, x, range(5)), a.complete_perm(23, y, range(5))]
        cy = a.assemble(21, a.split_shore(21, l, lp), a.split_shore(23, l, rp), f)
        need(geom_ok(a.target(21, 23, l, l, f), cy) and len(cy) <= 21, "576 real covers")
        costs[len(cy)] = costs.get(len(cy), 0) + 1
    need(h4 == [0, 18432, 9984, 576], "labelled path/path census")
    for h in (5, 6):
        pp = [(i, i + 1) for i in range(0, 2 * h, 2)]
        adj = [(1 << (2 * h)) - 1 - (1 << i) for i in range(2 * h)]
        total = sum(1 for _ in a.port_matchings(adj))
        need(total == (945 if h == 5 else 10395), "full port universe")
    for h in (5, 7, 9):
        l = [j for i in range(h) for j in (i, i + 1)]
        f = list(range(2 * h))
        for j in range(1, 2 * h - 1, 4):
            f[j + 1], f[j + 2] = f[j + 2], f[j + 1]
        p, q, k = a.partners(l, l, f)
        need(k == (h + 1) // 2 and len({(l[i], l[v]) for i, v in enumerate(f)}) == 2 * h, "unbounded frozen gap")
    return costs


SUITES = {"pair": verify_pm, "walecki": verify_walecki, "patch": verify_patch, "bag": verify_bag, "rank": verify_rank, "graph": verify_graph, "pool": verify_pool, "batch": verify_batch}
# Every old anchor is sought in the engine, never in this verifier. No nonterminating mutants.
MUTATIONS = {
    "pair": [
        ("a[i], a[j] = j, i", "a[i], a[j] = i, j"),
        ("if len(g) == 2", "if len(g) > 2"),
        ("out[x] = y", "out[x] = x"),
        ("count += int(full)", "count += int(not full)"),
        ("r[x], r[y] = y, x", "r[x], r[y] = x, y"),
        ("return z + (1 if mixed else 2)", "return z + (2 if mixed else 1)"),
        ("any(v == -1 for v in", "all(v == -1 for v in"),
        ("out.append((x, m[x]))", "out.append((x, x))"),
        ("out.append((x, y))", "out.append((y, y))"),
        ("mr = [inv[j ^ 1] for j in f]", "mr = [i ^ 1 for i in range(n)]"),
        ("[f[s[inv[j]]] for j in range(n)]", "[s[inv[j]] for j in range(n)]"),
    ],
    "walecki": [
        ("for i in range(m):\n        c =", "for i in range(m - 1):\n        c ="),
        ("(i + d) % (2 * m)", "(i + d + 1) % (2 * m)"),
        ("c.append((i - m) % (2 * m))", "c.append(i)"),
        ("seq.append(phys[start])", "seq.append(phys[j])"),
        ("seq.extend(extra)", "seq.extend(extra[:1])"),
        ("cut[a, b], cut[b, a] = (i, i + 1), (i + 1, i)", "cut[a, b], cut[b, a] = (i, i + 1), (i, i + 1)"),
        ("pure.append(c)", "pure.append(c[:-1])"),
        ("(j - i - 1) % n + 1", "(j - i) % n + 1"),
        ("(a, path[::-1])", "(a, path[:])"),
        ("if len(c) < 3 or len(set(c)) != len(c):", "if len(c) < 3:"),
        ("if e in seen:\n                return False", "if e not in seen:\n                return False"),
        ("return seen == g", "return seen <= g"),
        ("out.extend((a, b))", "out.extend((b, a))"),
    ],
    "patch": [
        ("c = (a + b + 1) // 2", "c = (a + b) // 2"),
        ("else -2 * d - 1", "else -2 * d + 1"),
        ("hits.sort()", "hits.sort(key=lambda hit: hit[1])"),
        ("pairs.append((a, hits[(j + 1) % len(hits)][1]))", "pairs.append((a, hits[j][1]))"),
        ("permutations(range(width), 5)", "permutations(range(width - 2), 5)"),
        ("score = 3", "score = 8"),
        ("q[j] = f[p[i]]", "q[i] = f[p[i]]"),
        ("best = lc, hit[1]", "best = hit[1], lc"),
        ("mapping = dict(zip(coords, real))", "mapping = dict(zip(reversed(coords), real))"),
        ("walk.extend(n + t for t in path)", "walk.extend(n + t for t in reversed(path))"),
        ("ans.append(walk)", "ans.append(walk[:-1])"),
        ("return g | {(n + u, n + v) for u, v in h} | ext", "return g | {(n + u, n + v) for u, v in h}"),
        ('method = "recolored"', 'method = "single"'),
    ],
    "bag": [
        ("if k in occupied:", "if k not in occupied:"),
        ("for u, l, v, r in reversed(chain):", "for u, l, v, r in chain:"),
        ("x = r\n        seg[b]", "x = l\n        seg[b]"),
        ("if seen.intersection(touched):", "if len(seen.intersection(touched)) > 2:"),
        ("if v not in endpoints)", "if v in endpoints)"),
        ("if key in held:", "if key not in held:"),
        ("if u != v:\n                if key", "if u == v:\n                if key"),
        ("pieces[idx, b] = [(b, w) for w in path]", "pieces[idx, b] = [(b, w) for w in reversed(path)]"),
        ("if colors[i] == colors[j]:", "if colors[i] != colors[j]:"),
        ("if paths is not None:", "if paths is None:"),
    ],
    "rank": [
        ("j = w.bit_length() - 1\n            if not basis[j]:\n                basis[j] = w",
         "j = w.bit_length() - 1\n            if not basis[j]:\n                basis[j] = 1 << j"),
        ("target_mask ^= basis[j]", "target_mask ^= 1 << j"),
        ("if not basis[j]:\n            return False", "if not basis[j]:\n            return True"),
        ("if not mask:\n            yield tuple(prefix)", "if not mask:\n            yield tuple(reversed(prefix))"),
        ("prefix.append((i, j))", "prefix.append((j, i))"),
        ("if use_rank and not span64", "if use_rank and span64"),
        ("yield b.bit_length() - 1", "yield b.bit_length()"),
    ],
    "pool": [
        ("rows[k] |= 1 << i", "rows[k] |= 1 << k"),
        ("col |= 1 << k", "col |= 1 << i"),
        ("(rows[k] & available) | rhs", "(rows[k] | available) | rhs"),
        ("if w == rhs:", "if w == 0:"),
        ("clash[i] |= rows[e]", "clash[i] |= 1 << i"),
        ("if b <= 0 or left[0] <= 0:", "if b < 0 or left[0] <= 0:"),
        ("tail = visit(g ^ cols[i]", "tail = visit(g | cols[i]"),
        ("return [i] + tail", "return tail"),
    ],
    "batch": [
        ("count = 1 if mixed else 2", "count = 2 if mixed else 1"),
        ("mixed = mixed or (side != start)", "mixed = mixed or (side == start)"),
        ("out[row] = count", "out[row] = count - 1"),
    ],
    "graph": [
        ("da + db - 2 * h + k", "da + db - h + k"),
        ("(a + b - 1) // 2", "(a + b) // 2"),
        ("center = size - 1", "center = size - 2"),
        ("q = [(0, 2), (1, 3)] + p[2:]", "q = p[:]"),
        ("path(i, j) + [size + j, size + i]", "path(i, j) + [size + i, size + j]"),
        ("adj[v] |= 1 << u\n    if any", "adj[v] |= 1 << v\n    if any"),
        ('if any(bin(w).count("1") % 2 for w in adj):', 'if all(bin(w).count("1") % 2 for w in adj):'),
        ("max(deg) > 2 * room", "max(deg) >= 2 * room"),
        ("if left[0] <= 0:", "if left[0] < -10000:"),
        ("if search(room - 1):", "if search(room - 2):"),
        ("if len(path) >= 3 and", "if len(path) >= 5 and"),
        ("if not max(deg):\n            return True", "if not max(deg):\n            return False"),
    ],
}


def negative(src):
    anchors = set()
    count = 0
    for name, pairs in MUTATIONS.items():
        for old, new in pairs:
            need(src.count(old) == 1 and old not in anchors and old != new, "unique source anchor: " + old)
            anchors.add(old)
            tree = ast.parse(src)
            line = src[:src.index(old)].count("\n") + 1
            defs = [d.name for d in ast.walk(tree) if isinstance(d, ast.FunctionDef) and d.lineno <= line <= d.end_lineno]
            need(defs and not any(x.startswith(("test_", "verify_", "check_")) for x in defs), "production location")
            mutant = load(src.replace(old, new))
            try:
                SUITES[name](mutant)
            except (CheckError, ValueError, RuntimeError):
                count += 1
                continue
            raise CheckError("survived " + old)
    return count


def hygiene():
    for file in (ENGINE, Path(__file__)):
        raw = file.read_bytes()
        need(b"\r" not in raw and not raw.startswith(b"\xef\xbb\xbf") and max(map(len, raw.splitlines())) <= 240, "source bytes")
        t = ast.parse(raw.decode("utf-8"), feature_version=(3, 9))
        for n in ast.walk(t):
            need(not isinstance(n, ast.Assert) and type(n).__name__ != "Match", "language")
            need(not isinstance(n, ast.Constant) or not isinstance(n.value, float), "no float")
            need(not isinstance(n, ast.Attribute) or n.attr != "bit_count", "3.9 API")
            if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Pow):
                need(not isinstance(n.right, ast.UnaryOp) or not isinstance(n.right.op, ast.USub), "negative power")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    hygiene()
    src = ENGINE.read_text(encoding="utf-8", errors="replace")
    a = load(src)
    for suite in SUITES.values():
        suite(a)
    small_graphs(a)
    costs = exhaustive(a)
    need(costs == {17: 6, 18: 76, 19: 230, 20: 258, 21: 6}, "best cost histogram")
    count = negative(src)
    print("H3 all labelled: 5808/256 at k=1/2")
    print("H4 path/path: 18432/9984/576; stable palette 2520 -> 24")
    print("K21/K23: 576 exact edge covers, 17:6 18:76 19:230 20:258 21:6")
    print("10/12 ports: 945/10395; 6/8-cut frozen star: 12/16 vertices, repair 3/4 cycles")
    print("engine_sha256=" + hashlib.sha256(src.encode("utf-8")).hexdigest())
    print("PASS source mutations=" + str(count))


if __name__ == "__main__":
    main()
