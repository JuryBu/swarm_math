"""Independent finite checks. Source hygiene and source mutants inspect this script only."""
import argparse
import ast
import itertools
import json
import sys
from pathlib import Path


SHAPES = {
    "triangle": (3, ((0, 1), (0, 2), (1, 2))),
    "star": (4, ((0, 1), (0, 2), (0, 3))),
    "path": (4, ((0, 1), (1, 2), (2, 3))),
    "fork": (5, ((0, 1), (1, 2), (3, 4))),
    "matching": (6, ((0, 1), (2, 3), (4, 5))),
    "four": (4, ((0, 1), (2, 3))),
}


def demand(truth, why):
    if not truth:
        raise ValueError(why)


def incident(e, f):
    return bool(set(e).intersection(f))


def proper(es, cs, d):
    return len(es) == len(cs) and all(type(x) is int and 0 <= x < d for x in cs) and all(
        cs[i] != cs[j] or not incident(es[i], es[j]) for i in range(len(es)) for j in range(i))


def profiles(x, es, d):
    ans = set()
    for cs in itertools.product(range(d), repeat=len(es)):
        if proper(es, cs, d):
            ports = [x - 1 - 2 * cs.count(c) for c in range(d)]
            if min(ports) >= 0:
                ans.add(tuple(sorted(ports, reverse=True)))
    return ans


def bound(m, p, s):
    return p - s + (m - p) // 2


def union_cases(x, cap, width, q):
    return {(m, p, s) for m in range(cap + 1) for p in range(m + 1) for s in range(1, m + 2)
            if p <= width * s and q + x - 1 <= bound(m, p, s)}


def colors(n, es, d):
    seen = [set() for _ in range(n)]
    cs = []

    def extend(i):
        if i == len(es):
            yield tuple(cs)
            return
        a, b = es[i]
        for c in range(d):
            if c in seen[a] or c in seen[b]:
                continue
            seen[a].add(c)
            seen[b].add(c)
            cs.append(c)
            yield from extend(i + 1)
            cs.pop()
            seen[a].remove(c)
            seen[b].remove(c)

    yield from extend(0)


def cut_lock(n, edges, d, i, j):
    full = [sum(v in e for e in edges) == d for v in range(n)]
    left = set(range(n))
    while left:
        w = left.pop()
        comp, stack = {w}, [w]
        while stack:
            z = stack.pop()
            for k, (a, b) in enumerate(edges):
                if k in (i, j) or z not in (a, b):
                    continue
                t = a if z == b else b
                if t not in comp:
                    comp.add(t)
                    left.remove(t)
                    stack.append(t)
        cross = [k for k, (a, b) in enumerate(edges) if (a in comp) != (b in comp)]
        if set(cross) == {i, j} and all(full[v] for v in comp):
            return True
    return False


def residual(n, es, tags, cs, pivot):
    # es indexes outer edges, then tagged leaves; chosen matching has exactly the specified pivot tags.
    marks = [None] * len(es)
    vertices = [set() for _ in range(n)]
    for j, (a, b) in enumerate(es):
        vertices[a].add(j)
        vertices[b].add(j)
    for j, c in zip(tags, cs):
        marks[j] = c
    forced = {j for j in tags if marks[j] == pivot}
    occupied = [v for j in forced for v in es[j]]
    if len(occupied) != len(set(occupied)):
        return False
    must = {v for v in range(n) if len(vertices[v]) == 3}
    pick = [j for j in range(len(es)) if marks[j] is None]
    for mask in range(1 << len(pick)):
        chosen = forced | {j for t, j in enumerate(pick) if mask & (1 << t)}
        endpoints = [v for j in chosen for v in es[j]]
        if len(endpoints) != len(set(endpoints)) or not must.issubset(endpoints):
            continue
        rem = set(range(len(es))) - chosen
        okay = True
        while rem and okay:
            root = min(rem)
            parity = {root: 0}
            rem.remove(root)
            todo = [root]
            allowed = {0, 1}
            alt = sorted(set(range(3)) - {pivot})
            while todo and okay:
                j = todo.pop()
                if marks[j] is not None:
                    allowed.intersection_update({alt.index(marks[j]) ^ parity[j]})
                nbr = (vertices[es[j][0]] | vertices[es[j][1]]) - chosen - {j}
                for k in nbr:
                    if k not in parity:
                        parity[k] = 1 - parity[j]
                        rem.remove(k)
                        todo.append(k)
                    elif parity[k] == parity[j]:
                        okay = False
                if not allowed:
                    okay = False
        if okay:
            return True
    return False


def merged_triangle(n, es, ports):
    # All real ports run from separate T leaves to I; represent collapsed T by n.
    return list(es) + [(n, u) for u in ports]


def actual_triangle(n, es, ports):
    return list(es) + [(n + j, u) for j, u in enumerate(ports)] + [(n, n + 1), (n, n + 2), (n + 1, n + 2)]


def bridge(es, j):
    u, v = es[j]
    seen = {u}
    todo = [u]
    while todo:
        z = todo.pop()
        for k, (a, b) in enumerate(es):
            if k != j and z in (a, b):
                t = a if z == b else b
                if t not in seen:
                    seen.add(t)
                    todo.append(t)
    return v not in seen


def restored(n, es, i, j):
    # Marked crossed edges are A-U and D-V. Restored center B attaches to A,V; C to D,U.
    a, u = es[i]
    d, v = es[j]
    return [e for k, e in enumerate(es) if k not in (i, j)] + [(a, n), (n, v), (d, n + 1), (n + 1, u), (n, n + 1)]


def check_graph_proof(obj, majority=True):
    n, d, es = obj["n"], obj["delta"], obj["edges"]
    demand(type(n) is int and n > 1 and type(d) is int and d > 0, "cert dimensions")
    demand(all(len(e) == 2 and all(type(v) is int for v in e) and 0 <= e[0] < e[1] < n for e in es), "bad edge")
    demand(es == sorted(es) and len({tuple(e) for e in es}) == len(es), "bad edge order / repetition")
    deg = [sum(v in e for e in es) for v in range(n)]
    demand(max(deg) == d, "cert delta")
    known = {0}
    for _ in range(n):
        for e in es:
            if known.intersection(e):
                known.update(e)
    demand(len(known) == n, "cert disconnected")
    group = obj["I"]
    demand(all(type(x) is int and 0 <= x < n for x in group) and len(set(group)) == len(group), "invalid I")
    demand(all(len(set(group).intersection(e)) < 2 for e in es), "not independent")
    demand(not majority or 2 * len(group) > n, "no majority")
    deck = obj["deletions"]
    demand(len(deck) == len(es), "missing deletion")
    demand(all(proper(es[:i] + es[i + 1:], col, d) for i, col in enumerate(deck)), "bad deletion colors")
    start = {j: c for c, j in enumerate(j for j, e in enumerate(es) if 0 in e)}

    def rec(node, partial):
        demand(isinstance(node, list) and len(node) == 2, "bad proof node")
        k, kids = node
        demand(type(k) is int and 0 <= k < len(es) and k not in partial and isinstance(kids, list), "bad branch index")
        options = [c for c in range(d) if all(not incident(es[k], es[j]) or c != v for j, v in partial.items())]
        demand(len(options) == len(kids), "missing proof branch")
        for c, child in zip(options, kids):
            nxt = dict(partial)
            nxt[k] = c
            rec(child, nxt)

    rec(obj["unc"], start)


def focused():
    target = [
        {(0, 0, 0)}, {(1, 1, 1)}, {(1, 1, 1)}, {(4, 2, 0), (2, 2, 2)},
        {(5, 3, 1), (3, 3, 3)}, {(3, 3, 1, 1)}]
    for (name, (x, es)), expected in zip(SHAPES.items(), target):
        demand(profiles(x, es, 4 if name == "four" else 3) == expected, "signed port profiles " + name)
    demand(bound(6, 3, 1) == 3 and bound(6, 4, 2) == 3, "floor/nullity")
    demand(not union_cases(5, 6, 3, 1), "fork small components")
    demand(union_cases(6, 9, 3, 1) == {(9, 9, 3)}, "matching small components")
    e = [(0, 2), (0, 2), (0, 3), (1, 2)]
    demand(cut_lock(4, e, 3, 2, 3), "parallel balanced lock")
    demand(not cut_lock(4, e[:1] + e[2:], 3, 1, 2), "slack destroys lock")
    demand(not cut_lock(4, e, 3, 0, 2), "incident edges not locked")
    g = restored(4, e, 2, 3)
    demand(bridge(g, len(g) - 1), "middle cut")
    demand(g[-5:] == [(0, 4), (4, 2), (1, 5), (5, 3), (4, 5)], "cross orientation")
    demand(not bridge([(0, 1), (1, 2), (0, 2)], 1), "cycle edge not bridge")
    es = [(0, 1), (0, 2)]
    demand(not residual(3, es, [0, 1], (1, 1), 1), "duplicate pivot")
    demand(not residual(3, es, [0, 1], (2, 2), 1), "identical rare pair")
    demand(residual(3, es, [0, 1], (2, 0), 1), "distinct rare pair")
    trip = [(0, 1), (0, 2), (0, 3)]
    demand(residual(4, trip, [2], (1,), 0), "cover every full vertex")
    demand(not residual(4, trip, [0, 1, 2], (1, 2, 2), 0), "uncovered full point")
    demand(list(colors(3, es, 2)) == [(0, 1), (1, 0)], "direct oracle")
    demand(proper(es, [0, 1], 2) and not proper(es, [1, 1], 2), "edge conflicts")
    demand(not proper(es, [0, 2], 2) and not proper(es, [0], 2), "color and array bounds")
    pos = dict(n=3, delta=2, edges=[[0, 1], [0, 2], [1, 2]], I=[0], deletions=[[0, 1], [0, 1], [0, 1]], unc=[2, []])
    check_graph_proof(pos, False)
    corruptions = [
        (dict(I=[0, 1]), False), (dict(I=[0, 0]), False), (dict(I=[4]), False), ({}, True),
        (dict(delta=3), False), (dict(n=4), False), (dict(deletions=pos["deletions"][:2]), False),
        (dict(deletions=[[0, 0]] * 3), False), (dict(unc=[0, []]), False), (dict(unc=[2, [[0, []]]]), False)]
    for change, mode in corruptions:
        try:
            check_graph_proof(dict(pos, **change), mode)
        except ValueError:
            continue
        raise ValueError("bad certificate accepted " + str(change))


def opposite_box():
    count, single, splits = 0, 0, 0
    for a, b in [(2, 2), (3, 2), (3, 3)]:
        n = a + b
        base = list(itertools.product(range(a), range(a, n)))
        for mask in range(1 << len(base)):
            h = [e for i, e in enumerate(base) if mask & (1 << i)]
            for l in [None] + list(itertools.combinations(range(a), 2)):
                for r in itertools.combinations(range(a, n), 2):
                    faults = ([l] if l is not None else []) + [r]
                    es = h + faults
                    deg = [sum(v in e for e in es) for v in range(n)]
                    if max(deg) > 3 or min(deg) < 2:
                        continue
                    reached = {0}
                    for _ in range(n):
                        for e in es:
                            if reached.intersection(e):
                                reached.update(e)
                    if len(reached) != n or any(bridge(es, j) for j in range(len(es))):
                        continue
                    if l is None and len(es) > 3 * (n // 2):
                        continue
                    got = next((cs for cs in colors(n, es, 3) if len(set(cs[-len(faults):])) == 1), None)
                    demand(got is not None, "simultaneous matching through two opposite faults")
                    if l is None:
                        single += 1
                    else:
                        count += 1
    # Quotients by original cross-edge components; loops count once in the three-edge budget.
    for k in [2, 3, 4]:
        pairs = list(itertools.combinations_with_replacement(range(k), 2))
        for q in itertools.combinations_with_replacement(pairs, 3):
            reached = {0}
            for _ in range(k):
                for e in q:
                    if reached.intersection(e):
                        reached.update(e)
            if len(reached) != k or any(bridge(q, j) for j in range(3)):
                continue
            best = min(sum(((t >> i) & 1) == ((t >> j) & 1) for i, j in q) for t in range(1 << k))
            demand(best <= 1, "disconnected cross-remainder quotient")
            splits += 1
    return count, single, splits


def finite():
    pairs, locks, lifts, tri, queries, blocked = 0, 0, 0, 0, 0, 0
    for a, b in [(2, 2), (2, 3), (3, 3)]:
        base = list(itertools.product(range(a), range(a, a + b)))
        for mask in range(1, 1 << len(base)):
            es = [e for j, e in enumerate(base) if mask & (1 << j)]
            # One enumeration serves every pair of marked edges.
            patterns = list(colors(a + b, es, 3))
            demand(patterns, "bipartite coloring")
            for i, j in itertools.combinations(range(len(es)), 2):
                equal = all(cs[i] == cs[j] for cs in patterns)
                demand(equal == cut_lock(a + b, es, 3, i, j), "forced equality iff full 2-cut")
                pairs += 1
                locks += equal
                if es[i][0] != es[j][0]:
                    g = restored(a + b, es, i, j)
                    if equal:
                        demand(bridge(g, len(g) - 1), "restored locked P4")
                    else:
                        orig = next(cs for cs in patterns if cs[i] != cs[j])
                        col = [c for k, c in enumerate(orig) if k not in (i, j)]
                        x, y = orig[i], orig[j]
                        col += [x, y, y, x, 3 - x - y]
                        demand(proper(g, col, 3), "restored P4 coloring")
                    lifts += 1
            if a == 2 and b == 2:
                for k in range(4):
                    for pts in itertools.product(range(a), repeat=k):
                        h = merged_triangle(a + b, es, pts)
                        if any(sum(v in e for e in h) > 3 for v in range(a + b + 1)):
                            continue
                        g = actual_triangle(a + b, es, pts)
                        demand(next(colors(a + b + 3, g, 3), None) is not None, "triangle reinsertion")
                        tri += 1
    fixtures = [
        (4, [(0, 2), (0, 2), (0, 3), (1, 2)]),
        (8, [(a, b) for a in range(3) for b in range(3, 6) if (a, b) != (0, 3)] + [(0, 7), (6, 3)])]
    for n, es in fixtures:
        patterns = list(colors(n, es, 3))
        for i, j in itertools.combinations(range(len(es)), 2):
            equal = all(cs[i] == cs[j] for cs in patterns)
            demand(equal == cut_lock(n, es, 3, i, j), "saturated component fixtures")
            pairs += 1
            locks += equal
            if es[i][0] != es[j][0]:
                g = restored(n, es, i, j)
                if equal:
                    demand(bridge(g, len(g) - 1), "saturated component creates middle bridge")
                else:
                    demand(next(colors(n + 2, g, 3), None) is not None, "unlocked fixture")
                lifts += 1
    for a, b in [(1, 0), (2, 1), (3, 1), (2, 2)]:
        base = list(itertools.product(range(a), range(a, a + b)))
        for mask in range(1 << len(base)):
            inn = [e for j, e in enumerate(base) if mask & (1 << j)]
            for k in range(1, 5):
                for pts in itertools.combinations_with_replacement(range(a), k):
                    es = inn + [(u, a + b + j) for j, u in enumerate(pts)]
                    n = a + b + k
                    if any(sum(v in e for e in es) > 3 for v in range(n)):
                        continue
                    tags = list(range(len(inn), len(es)))
                    allowed = {cs[-k:] for cs in colors(n, es, 3)}
                    for pat in itertools.product(range(3), repeat=k):
                        ok = pat in allowed
                        for c in range(3):
                            demand(residual(n, es, tags, pat, c) == ok, "matching/parity transfer disagrees")
                            queries += 1
                        blocked += not ok
    return pairs, locks, lifts, tri, queries, blocked


MUTATIONS = [
    ("x - 1 - 2 * cs.count(c)", "x - 2 - 2 * cs.count(c)"),
    ("2 * cs.count(c)", "cs.count(c)"),
    ("if min(ports) >= 0:", "if min(ports) > 0:"),
    ("p - s + (m - p) // 2", "p + s + (m - p) // 2"),
    ("(m - p) // 2", "(m - p + 1) // 2"),
    ("p <= width * s", "p >= width * s"),
    ("q + x - 1 <= bound", "q + x <= bound"),
    ("sum(v in e for e in edges) == d", "sum(v in e for e in edges) < d"),
    ("set(cross) == {i, j}", "set(cross) == {i}"),
    ("and all(full[v] for v in comp)", "and any(v in comp for v in comp)"),
    ("if k != j and z in (a, b):", "if z in (a, b):"),
    ("(a, n), (n, v), (d, n + 1), (n + 1, u)", "(a, n), (n, u), (d, n + 1), (n + 1, v)"),
    ("len(options) == len(kids)", "len(options) <= len(kids)"),
    ("and k not in partial", "and k in partial"),
    ("not majority or 2 * len(group) > n", "True or 2 * len(group) > n"),
    ("len(deck) == len(es)", "len(deck) <= len(es)"),
    ("max(deg) == d", "max(deg) < d"),
    ("len(known) == n", "len(known) <= n"),
    ("len(set(group)) == len(group)", "len(set(group)) <= len(group)"),
    ("len(set(group).intersection(e)) < 2", "len(set(group).intersection(e)) <= 2"),
    ("c != v for j, v in partial.items()", "True for j, v in partial.items()"),
    ("cs[i] != cs[j] or not incident", "cs[i] == cs[j] or not incident"),
    ("0 <= x < d for x in cs", "0 <= x <= d for x in cs"),
    ("alt.index(marks[j]) ^ parity[j]", "alt.index(marks[j])"),
    ("if c in seen[a] or c in seen[b]:", "if c in seen[a] and c in seen[b]:"),
]


def mutations(source):
    # Only code preceding this literal is mutated; neither test expectations nor mutation targets rewrite themselves.
    core = source.split("\nMUTATIONS = [", 1)[0]
    for i, (old, new) in enumerate(MUTATIONS):
        demand(core.count(old) == 1, "bad mutation anchor %d" % i)
        namespace = {"__name__": "_mutation_"}
        exec(compile(core.replace(old, new), "<subject-%d>" % i, "exec"), namespace)
        try:
            namespace["focused"]()
        except (ValueError, KeyError, IndexError):
            continue
        raise ValueError("live mutant %d: %s" % (i, old))
    return len(MUTATIONS)


def hygiene(src):
    demand(src.endswith(b"\n") and b"\r" not in src and not src.startswith(bytes((239, 187, 191))), "encoding/newline")
    demand(max(map(len, src.splitlines())) <= 240, "source line width")
    source = src.decode("utf-8")
    tree = ast.parse(source, feature_version=(3, 9))
    taboo = {"bit_count", "pairwise"}
    for t in ast.walk(tree):
        demand(not isinstance(t, ast.Assert) and type(t).__name__ != "Match", "syntax policy")
        demand(not isinstance(t, ast.Attribute) or t.attr not in taboo, "post-3.9 API")
        demand(not isinstance(t, ast.Constant) or not isinstance(t.value, float), "floating constant")
        demand(not isinstance(t, ast.BinOp) or not isinstance(t.op, ast.Pow) or not isinstance(t.right, ast.UnaryOp), "negative power")
        demand(not isinstance(t, ast.Call) or not isinstance(t.func, ast.Name) or t.func.id != "float", "float call")
    return source


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cert", help="optional user-selected certificate JSON; never auto-discovered")
    args = ap.parse_args()
    source = hygiene(Path(__file__).read_bytes())
    focused()
    nc = mutations(source)
    p, l, r, t, q, b = finite()
    two, one, splits = opposite_box()
    print("PASS opposite-faults=%d single-fault=%d quotient-types=%d" % (two, one, splits))
    print("PASS marked-pairs=%d forced=%d P4-lifts=%d K3-fixtures=%d transfer-queries=%d blocked-patterns=%d" % (p, l, r, t, q, b))
    print("PASS signed-profiles=6 source-mutations=%d independent-cert-controls=11" % nc)
    if args.cert:
        with open(args.cert, encoding="utf-8") as f:
            check_graph_proof(json.load(f))
        print("VERIFIED_WITNESS")


if __name__ == "__main__":
    main()
