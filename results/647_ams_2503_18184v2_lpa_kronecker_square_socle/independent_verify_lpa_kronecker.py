"""Independent exact finite graph and CK stage tests. Standard library only."""

import sys
from collections import Counter
from functools import lru_cache
from itertools import product
from math import gcd

sys.stdout.reconfigure(encoding="ascii", newline="\n")
sys.stderr.reconfigure(encoding="ascii", newline="\n")
counts = Counter()


def check(test, tag):
    if not test:
        raise ValueError(tag)


def span(n):
    return frozenset(range(n))


def induced(g, keep):
    order = sorted(keep)
    ren = {v: k for k, v in enumerate(order)}
    return tuple(tuple(ren[t] for t in g[v] if t in ren) for v in order)


def closed(g, h):
    for v, row in enumerate(g):
        if v in h and any(w not in h for w in row):
            return False
        if v not in h and row and all(w in h for w in row):
            return False
    return True


def hull(g, seed):
    h = set(seed)
    while True:
        b = h | {t for v in h for t in g[v]}
        b.update(v for v, row in enumerate(g) if row and all(t in h for t in row))
        if b == h:
            return frozenset(h)
        h = b


def reaches(g, v):
    frontier = {v}
    seen = set()
    while frontier:
        seen.update(frontier)
        frontier = {w for u in frontier for w in g[u]} - seen
    return seen


def cycle_sites(g):
    reach = [reaches(g, v) for v in range(len(g))]
    return {v for v, row in enumerate(g) if any(v in reach[t] for t in row)}


def lines(g):
    # A line point in a finite graph follows exactly one route to a sink.
    good = set()
    for v in range(len(g)):
        u = v
        visited = set()
        while u not in visited:
            visited.add(u)
            if not g[u]:
                good.add(v)
                break
            if len(g[u]) != 1:
                break
            u = g[u][0]
    return good


def layers(g):
    remaining = span(len(g))
    removed = []
    while remaining:
        sub = induced(g, remaining)
        drop = hull(sub, lines(sub))
        if not drop:
            break
        orig = sorted(remaining)
        part = frozenset(orig[t] for t in drop)
        remaining -= part
        removed.append(part)
    return tuple(removed)


@lru_cache(maxsize=2048)
def finite(g):
    vset = span(len(g))
    cyc = cycle_sites(g)
    reach = [reaches(g, v) for v in range(len(g))]
    d = frozenset(v for v in vset if not reach[v] & cyc)
    bad = cyc | {v for v in vset if len(g[v]) > 1}
    check(lines(g) == {v for v in vset if not reach[v] & bad}, "line definition")
    ll = layers(g)
    check(ll == ((d,) if d else ()), "socle stages and height")
    check(hull(g, {v for v in vset if not g[v]}) == d and closed(g, d), "sink hull")
    if len(g) <= 3:
        choices = [frozenset(v for v in vset if v in s) for s in subsets(vset)]
        ideals = [h for h in choices if closed(g, h)]
        for s in choices:
            meet = vset.intersection(*(h for h in ideals if s <= h))
            check(meet == hull(g, s), "least HS set")
            counts["hulls"] += 1
    return d


def subsets(vset):
    order = sorted(vset)
    for mask in range(1 << len(order)):
        yield {v for k, v in enumerate(order) if mask & (1 << k)}


def tensor(g, f):
    m = len(f)
    return tuple(tuple(x * m + y for x in grow for y in frow) for grow in g for frow in f)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def outer(x, y):
    return tuple(a * b for a in x for b in y)


@lru_cache(maxsize=2048)
def paths(g, k):
    h = (1,) * len(g)
    if k:
        acc = [0] * len(g)
        for v, x in enumerate(paths(g, k - 1)):
            for t in g[v]:
                acc[t] += x
        h = tuple(acc)
    return h


@lru_cache(maxsize=2048)
def exit_cycle(g):
    return any(len(g[v]) > 1 for v in cycle_sites(g))


def grade(g, degree):
    if exit_cycle(g):
        return "aleph0"
    n = len(g)
    return dot(paths(g, n), paths(g, n + abs(degree)))


def times_card(a, b):
    if a == 0 or b == 0:
        return 0
    if a == "aleph0" or b == "aleph0":
        return "aleph0"
    return a * b


def lcm(a, b):
    return next(k for k in range(a, a * b + 1, a) if not k % b)


def cycle_period(g):
    period = 1
    for v in cycle_sites(g):
        if exit_cycle(g):
            break
        u = g[v][0]
        size = 1
        while u != v:
            u = g[u][0]
            size += 1
        period = lcm(period, size)
    return period


def compare(g, f):
    a, b = finite(g), finite(f)
    p = tensor(g, f)
    j = frozenset(x * len(f) + y for x in range(len(g)) for y in range(len(f)) if x in a or y in b)
    check(closed(p, j) and j == finite(p), "two factor kernel")
    left = induced(p, span(len(p)) - j)
    c = induced(g, span(len(g)) - a)
    e = induced(f, span(len(f)) - b)
    check(all(c) and all(e) and all(left), "sinkless complements")
    check(len(left) == len(c) * len(e), "vertex tensor")
    for row, (x, y) in zip(left, product(range(len(c)), range(len(e)))):
        # One-step intertwiner on every elementary input. Hence all powers agree.
        check(tuple(Counter(row)[v] for v in range(len(left))) ==
              outer(tuple(Counter(c[x])[i] for i in range(len(c))),
                    tuple(Counter(e[y])[i] for i in range(len(e)))), "CK transfer")
    for k in range(5):
        check(paths(left, k) == outer(paths(c, k), paths(e, k)), "path endpoints")
        for h in range(5):
            dl = dot(paths(left, k), paths(left, h))
            dr = dot(paths(c, k), paths(c, h)) * dot(paths(e, k), paths(e, h))
            check(dl == dr, "synchronized matrix units")
            nxt = dot(paths(left, k + 1), paths(left, h + 1))
            check(nxt >= dl, "CK injective inclusion")
            counts["bigrades"] += 1
    mod = lcm(cycle_period(c), cycle_period(e))
    for k in range(max(4, mod + 1)):
        check(grade(left, k) == times_card(grade(c, k), grade(e, k)), "complete graded dimension")
        counts["grade_cases"] += 1
    counts["pairs"] += 1


def graphs(n, top):
    for values in product(range(top + 1), repeat=n * n):
        yield tuple(tuple(t for t in range(n) for _ in range(values[v * n + t])) for v in range(n))


def circuit(n):
    return tuple(((i + 1) % n,) for i in range(n))


def disjoint(g, f):
    return g + tuple(tuple(v + len(g) for v in row) for row in f)


def tower_tests():
    # No terminal cap: tail targets are returned even outside the observation window.
    u = -1
    width = 17
    for m in (2, 3, 4):
        def nexts(x):
            return ([u] * m + [0]) if x == u else [x + 1]

        def incoming(x):
            if x == u:
                return [u] * m
            return [x - 1] if x else [u]

        def tail(v):
            return v[0] >= 0 and v[1] >= 0

        for x in range(u, width):
            check(len(incoming(x)) == (m if x == u else 1), "local in-degree")
            check(len(nexts(x)) == (m + 1 if x == u else 1), "local out-degree")
            for y in range(u, width):
                edges = Counter(product(nexts(x), nexts(y)))
                sub = Counter({v: w for v, w in edges.items() if not tail(v)})
                if tail((x, y)):
                    check(edges == {(x + 1, y + 1): 1} and not sub, "tail ideal")
                elif x == y == u:
                    check(sub == {(u, u): m * m, (u, 0): m, (0, u): m}, "core row")
                    check(edges[(0, 0)] == 1, "exit exit edge")
                else:
                    target = (u, y + 1) if x == u else (x + 1, u)
                    check(sub == {target: m} and sum(edges.values()) == m + 1, "mixed row")
                if not tail((x, y)):
                    check(sum(sub.values()) >= m, "quotient all bifurcate")
                    mixed = (x == u) != (y == u)
                    if mixed:
                        check(all((i == u) != (j == u) for i, j in sub), "mixed hereditary")
                    else:
                        check((u, u) in sub and bool(sub), "mixed saturated and proper")
                counts["infinite_rows"] += 1
        for j in range(width):
            check(Counter(product([j + 1], [0] * m)) == {(j + 1, 0): m}, "rose times pure ray")
        rose = ((0,) * (m * m),)
        check(exit_cycle(rose) and all(closed(rose, s) for s in subsets({0})), "one vertex simplicity")
        check(len(list(subsets({0}))) == 2, "no middle vertex set")
        for g in graphs(2, 2):
            q = tensor(g, ((0,) * m,))
            check(finite(q) == finite(g), "rose test finite")
            counts["rose_finite"] += 1


def words(g, length):
    items = [(v, v, ()) for v in range(len(g))]
    for _ in range(length):
        items = [(s, t, a + ((v, i),)) for s, v, a in items for i, t in enumerate(g[v])]
    return items


def physical_ck():
    # Distinct parallel arrows remain distinct letters in every word.
    examples = (((0, 0),), ((1, 2), (1,), (2,)), ((1,), (1, 2), (2,)), circuit(3), ())
    for g in examples:
        w = [words(g, k) for k in range(4)]
        for p, q in product(range(4), repeat=2):
            mon = {(s, a, t, b) for s, v, a in w[p] for t, z, b in w[q] if v == z}
            check(len(mon) == dot(paths(g, p), paths(g, q)), "physical units")
            banned = set()
            if min(p, q):
                old = {(s, a, t, b, v) for s, v, a in w[p - 1] for t, z, b in w[q - 1] if v == z}
                used = set()
                for s, a, t, b, v in old:
                    expansion = {(s, a + ((v, i),), t, b + ((v, i),)) for i in range(len(g[v]))}
                    check(bool(expansion) and expansion <= mon and not used & expansion, "actual CK2")
                    used.update(expansion)
                for s, a, t, b in mon:
                    if a[-1] == b[-1] and a[-1][1] == 0:
                        banned.add((s, a, t, b))
                check(len(banned) == len(old), "one special terminal edge per CK relation")
            olddim = dot(paths(g, p - 1), paths(g, q - 1)) if min(p, q) else 0
            check(len(mon - banned) + olddim == len(mon), "CK normal basis ranks")
            counts["physical_stages"] += 1
    for g, f in product(examples, repeat=2):
        pq = tensor(g, f)
        for k in range(3):
            projected = set()
            for start, end, a in words(pq, k):
                i, j = divmod(start, len(f))
                x, y = i, j
                lft, rgt = [], []
                for _, key in a:
                    h, t = divmod(key, len(f[y]))
                    lft.append((x, h))
                    rgt.append((y, t))
                    x, y = g[x][h], f[y][t]
                check(end == x * len(f) + y, "paired path endpoint")
                projected.add(((i, x, tuple(lft)), (j, y, tuple(rgt))))
            check(projected == set(product(words(g, k), words(f, k))), "physical synchronized words")
            counts["physical_path_lifts"] += 1


def main():
    physical_ck()
    small = [g for n in range(3) for g in graphs(n, 2)]
    for g, f in product(small, repeat=2):
        compare(g, f)
    binary = list(graphs(3, 1))
    for g in binary:
        compare(g, g)
    diamond = ((1, 2), (3,), (3,), ())
    star = ((1, 2), (), ())
    check(0 not in lines(star) and 0 in finite(star), "first ordinary socle at split")
    check(0 not in lines(diamond) and 0 in finite(diamond), "diamond")
    for g, f in product((diamond, star, disjoint(circuit(2), circuit(3))), repeat=2):
        compare(g, f)
    for m, n in ((2, 3), (2, 4), (3, 6)):
        p = tensor(circuit(m), circuit(n))
        circles = {frozenset(reaches(p, v)) for v in range(len(p))}
        check(len(circles) == gcd(m, n) and {len(x) for x in circles} == {lcm(m, n)}, "periods")
        compare(circuit(m), circuit(n))
    tower_tests()
    print("exhaustive ordered pairs: graphs with 0..2 vertices and edge multiplicities 0..2")
    print("exhaustive binary 3-vertex squares:", len(binary))
    for k in sorted(counts):
        print(k, counts[k])
    print("PASS: finite graph, CK stages, full graded dimensions and infinite-row checks")


if __name__ == "__main__":
    main()
