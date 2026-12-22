# -*- coding: utf-8 -*-
"""Standalone exact cycle-splice and connected detachment verifier (CPython 3.9)."""
import ast
import hashlib
import itertools
from math import factorial
import sys
from collections import Counter, defaultdict, deque
from pathlib import Path


class CheckError(RuntimeError):
    pass


def demand(ok, why):
    if not ok:
        raise CheckError(why)


# BEGIN CORE
def edge(a, b):
    demand(a != b, "loop in physical graph")
    return (a, b) if a < b else (b, a)


def links(seq, cyclic):
    pairs = list(zip(seq, seq[1:]))
    if cyclic and seq:
        pairs.append((seq[-1], seq[0]))
    return [edge(a, b) for a, b in pairs]


def strips(v, es):
    """Degree <=2: path components, including isolates, and closed components."""
    adj = [set() for _ in range(v)]
    for x, y in es:
        adj[x].add(y)
        adj[y].add(x)
    demand(all(len(row) <= 2 for row in adj), "seed degree")
    todo = set(range(v))
    paths, loops = [], []
    for start in sorted(todo, key=lambda i: (len(adj[i]) == 2, i)):
        if start not in todo:
            continue
        row = [start]
        todo.remove(start)
        while adj[row[-1]] & todo:
            nxt = min(adj[row[-1]] & todo)
            row.append(nxt)
            todo.remove(nxt)
        if len(row) > 2 and row[0] in adj[row[-1]]:
            loops.append(row)
        else:
            paths.append(row)
    return paths, loops


def holes(es):
    """Elementary simple-cycle stripping, ordered by the smallest available edge."""
    unused = set(es)
    answer = []
    while unused:
        a = min(unused)[0]
        walk = [a]
        while True:
            x = walk[-1]
            cand = sorted(b if a == x else a for a, b in unused if x in (a, b) and (len(walk) == 1 or walk[-2] not in (a, b)))
            demand(cand, "not even")
            y = cand[0]
            if y in walk:
                cyc = walk[walk.index(y):]
                break
            walk.append(y)
        old = len(unused)
        unused.difference_update(links(cyc, True))
        demand(old - len(unused) == len(cyc) >= 3, "hole not a simple cycle")
        answer.append(cyc)
    return answer


def seed(n, v, prescribed):
    m = (n - 1) // 2
    demand(n == 2 * m + 1 and 1 <= v < n, "outline order")
    colors = [set(row) for row in prescribed]
    occupied = set().union(*colors)
    demand(sum(map(len, colors)) == len(occupied), "prescription collision")
    a = (v + 1) // 2
    for c in range(a):
        row = []
        for j in range(a):
            row += [(c + j) % (2 * a), (c - j - 1) % (2 * a)]
        kept = {e for e in links(row, False) if max(e) < v and e not in occupied}
        if kept:
            colors.append(kept)
    demand(len(colors) <= m, "seed palette")
    colors += [set() for _ in range(m - len(colors))]
    full = set(itertools.combinations(range(v), 2))
    demand(set().union(*colors) == full and sum(map(len, colors)) == len(full), "colored kernel")
    petals, fixed = [], []
    for cell in colors:
        paths, circles = strips(v, cell)
        num = n - 2 * v + len(cell)
        demand(num >= 0 and len(paths) + num == n - v, "outline loops")
        petals.append(paths + [[] for _ in range(num)])
        fixed.append(circles)
    return petals, fixed


def choices(petals, z, s):
    """Integral flow; compressed, identical empty petals per color are interchangeable."""
    m = len(petals)
    cap = []
    adj = defaultdict(list)
    # Each arc has its reverse at index xor 1. Node keys are tuples.
    eds = []
    S, T = ("S",), ("T",)
    specs = []
    for c, row in enumerate(petals):
        demand(len(row) == s, "petal count")
        co = ("c", c)
        specs.append((S, co, 2))
        empty = []
        for i, p in enumerate(row):
            if not p:
                empty.append(i)
                continue
            pet = ("p", c, i)
            specs.append((co, pet, 1))
            for j in sorted({p[0], p[-1]}):
                specs.append((pet, ("v", j), 1))
        if empty:
            specs.append((co, ("v", -1), min(2, len(empty))))
    for j in range(-1, z):
        specs.append((("v", j), T, s - 1 if j == -1 else 1))
    for x, y, amount in specs:
        i = len(cap)
        adj[x].append(i)
        adj[y].append(i + 1)
        cap.extend((amount, 0))
        eds.extend((y, x))
    total = 0
    while total < 2 * m:
        q = deque([S])
        parent = {S: -1}
        while q and T not in parent:
            x = q.popleft()
            for i in adj[x]:
                y = eds[i]
                if cap[i] and y not in parent:
                    parent[y] = i
                    q.append(y)
        demand(T in parent, "fractional split did not lift")
        x = T
        while x != S:
            i = parent[x]
            cap[i] -= 1
            cap[i ^ 1] += 1
            x = eds[i ^ 1]
        total += 1
    out = [[] for _ in petals]
    for k, (x, y, bound) in enumerate(specs):
        val = cap[2 * k + 1]
        if x[0] == "p" and val:
            out[x[1]].append((x[2], y[1]))
        if x[0] == "c" and y == ("v", -1) and val:
            empties = [i for i, p in enumerate(petals[x[1]]) if not p]
            out[x[1]].extend((i, -1) for i in empties[:val])
    demand(all(len(pair) == 2 and pair[0][0] != pair[1][0] for pair in out), "two distinct petals")
    return out


def extend(n, v, prescribed):
    petals, fixed = seed(n, v, prescribed)
    for z in range(v, n - 1):
        uses = choices(petals, z, n - z)
        for c, ((i, x), (j, y)) in enumerate(uses):
            row = petals[c]
            a, b = row[i], row[j]
            if a and a[-1] != x:
                a = a[::-1]
            if b and b[0] != y:
                b = b[::-1]
            demand((not a or a[-1] == x) and (not b or b[0] == y), "split endpoint")
            petals[c] = [p for k, p in enumerate(row) if k not in (i, j)] + [a + [z] + b]
    result = [circles + [[n - 1] + row[0]] for circles, row in zip(fixed, petals)]
    for j, circles in enumerate(result):
        demand(sorted(x for cyc in circles for x in cyc) == list(range(n)), "not a spanning 2-factor")
        demand(all(len(cyc) >= 3 for cyc in circles), "short factor component")
        if j < len(prescribed):
            demand(set(prescribed[j]) <= {e for cyc in circles for e in links(cyc, True)}, "lost seed")
    cover = Counter(e for circles in result for cyc in circles for e in links(cyc, True))
    demand(cover == Counter(itertools.combinations(range(n), 2)), "detachment is not the prescribed clique")
    return result


def necklaces(d, e):
    rem = set(range(len(d)))
    ans = []
    while rem:
        x = min(rem)
        row = []
        while x in rem:
            row.append(x)
            rem.remove(x)
            x = d[x] if len(row) % 2 else e[x]
        demand(x == row[0] and len(row) % 2 == 0, "not two matchings")
        ans.append(row)
    return ans


def reflected(row, d, e, left, right):
    k = len(row)
    answer = []
    for t in range(k // 2):
        p = {x: row[(2 * t + 1 - i) % k] for i, x in enumerate(row)}
        legal = True
        for mate, phys in ((d, left), (e, right)):
            for x in row:
                y = p[x]
                if mate[x] == y:
                    continue
                if phys[x] == phys[mate[y]]:
                    legal = False
        if legal:
            answer.append(p)
    return answer


def segments(full, blades):
    """Return complementary directed paths with the actual label of each endpoint."""
    cut = {edge(a, b): ((a, i), (b, j)) for a, b, i, j in blades}
    seen = []
    for k, x in enumerate(full):
        y = full[(k + 1) % len(full)]
        ends = cut.get(edge(x, y))
        if ends is not None:
            by = dict(ends)
            seen.append((k, by[x], by[y]))
    demand(len(seen) == len(blades), "missing blade")
    out = []
    for w, (k, _, a) in enumerate(seen):
        j, b, _ = seen[(w + 1) % len(seen)]
        steps = (j - k - 1) % len(full)
        seq = [full[(k + 1 + u) % len(full)] for u in range(steps + 1)]
        out.append((a, b, seq))
    return out


def orbit_jobs(row, mate, phys, p, nxt):
    jobs = []
    todo = set(row)
    while todo:
        x = min(todo)
        y = mate[x]
        u, v = p[x], p[y]
        blades = [(phys[x], phys[y], x, y)]
        if u == y:
            path = [phys[x], phys[y]]
        else:
            blades.append((phys[u], phys[v], u, v))
            if phys[y] == phys[v]:
                path = [phys[x], phys[y], phys[u]]
            elif phys[x] == phys[u]:
                path = [phys[y], phys[x], phys[v]]
            else:
                path = [phys[y], phys[x], nxt, phys[u], phys[v]]
                nxt += 1
        demand(len(set(path)) == len(path), "bad reflection seed")
        todo.difference_update((x, y, u, v))
        jobs.append(("cut", path, blades))
    return jobs, nxt


def returning(row, mate, phys, provider, nxt):
    actual = {edge(phys[x], phys[mate[x]]) for x in row}
    small = {}
    pivots = {}
    for i in row:
        j = provider[i]
        if i >= j:
            continue
        x, y = phys[i], phys[j]
        if x == y:
            small[(i, j)] = [x]
        else:
            small[(i, j)] = [x, nxt, y]
            actual.update(links(small[(i, j)], False))
            pivots[nxt] = (i, j)
            nxt += 1
    jobs = []
    for cyc in holes(actual):
        candidates = [w for w in cyc if w in pivots]
        if candidates:
            w = min(candidates)
            a, b = pivots[w]
            k = cyc.index(w)
            path = cyc[k + 1:] + cyc[:k]
            if path[0] != phys[a]:
                path = path[::-1]
            demand(path[0] == phys[a] and path[-1] == phys[b], "long return orientation")
            del small[(a, b)]
            jobs.append(("long", path, (a, b)))
        else:
            jobs.append(("hole", cyc, None))
    return jobs, small, nxt


def complement(cyc, line):
    pos = cyc.index(line[0])
    for sign in (1, -1):
        if [cyc[(pos + sign * j) % len(cyc)] for j in range(len(line))] == line:
            return [cyc[(pos - sign * j) % len(cyc)] for j in range(len(cyc) - len(line) + 2)]
    raise CheckError("marked path not consecutive")


def build(orders, items, use_axes):
    # items: supplier bag, receiver bag, physical points left/right per crossing, right mate.
    jobs = [[] for _ in orders]
    paths = [dict() for _ in orders]
    nxt = [0 for _ in orders]
    deleted = [set() for _ in orders]
    offsets = [sum(orders[:i]) for i in range(len(orders))]
    target = set()
    tally = Counter()
    for l, r, a, b, e in items:
        nxt[l] = max(nxt[l], max(a) + 1)
        nxt[r] = max(nxt[r], max(b) + 1)
    for k, (l, r, a, b, e) in enumerate(items):
        demand(l != r and len(a) == len(b) == len(e) and len(a) % 2 == 0, "interface sizes")
        d = [x ^ 1 for x in range(len(a))]
        for bag, phys, mate in ((l, a, d), (r, b, e)):
            demand(all(mate[mate[x]] == x != mate[x] for x in range(len(mate))), "mate is not fixed-point-free")
            for x, y in enumerate(mate):
                if x < y:
                    ed = edge(phys[x], phys[y])
                    demand(ed not in deleted[bag], "same knife twice")
                    deleted[bag].add(ed)
        for x, y in zip(a, b):
            cross = edge(offsets[l] + x, offsets[r] + y)
            demand(cross not in target, "repeated crossing")
            target.add(cross)
        for row in necklaces(d, e):
            axes = reflected(row, d, e, a, b)
            tally["components"] += 1
            if use_axes and axes:
                p = axes[0]
                tally["reflect"] += 1
                for bag, mate, phys in ((l, d, a), (r, e, b)):
                    js, nxt[bag] = orbit_jobs(row, mate, phys, p, nxt[bag])
                    jobs[bag].extend((k,) + j for j in js)
            else:
                for x in row:
                    if x < d[x]:
                        y = d[x]
                        jobs[l].append((k, "cut", [a[x], a[y]], [(a[x], a[y], x, y)]))
                js, sm, nxt[r] = returning(row, e, b, d, nxt[r])
                jobs[r].extend((k,) + j for j in js)
                for (x, y), path in sm.items():
                    paths[r][(k, x, y)] = path
                tally["long"] += sum(j[0] == "long" for j in js)
                tally["holes"] += sum(j[0] == "hole" for j in js)
    cycles = []
    for i, n in enumerate(orders):
        v = max(1, nxt[i])
        prescribed = [links(line, kind == "hole") for _, kind, line, _ in jobs[i]]
        for ed in itertools.combinations(range(n), 2):
            if ed not in deleted[i]:
                target.add(edge(ed[0] + offsets[i], ed[1] + offsets[i]))
        for t, fc in enumerate(extend(n, v, prescribed)):
            extra = []
            if t >= len(jobs[i]):
                extra = fc
            else:
                k, kind, line, code = jobs[i][t]
                if kind == "hole":
                    extra = [c for c in fc if set(c) != set(line)]
                    demand(len(extra) == 1, "missing complementary cycle")
                else:
                    demand(len(fc) == 1, "path seed not Hamiltonian")
                    if kind == "long":
                        rows = [(code[0], code[1], complement(fc[0], line))]
                    else:
                        rows = segments(fc[0], code)
                    for x, y, seq in rows:
                        key = (k, min(x, y), max(x, y))
                        demand(key not in paths[i], "duplicate segment")
                        paths[i][key] = seq if x < y else seq[::-1]
            cycles += [[x + offsets[i] for x in c] for c in extra]
    for k, (l, r, a, b, _) in enumerate(items):
        lp = {key for key in paths[l] if key[0] == k}
        rp = {key for key in paths[r] if key[0] == k}
        demand(lp == rp and 2 * len(lp) == len(a), "unequal physical segment matchings")
        for key in sorted(lp):
            _, x, y = key
            u, w = paths[l][key], paths[r][key]
            demand((u[0], u[-1], w[0], w[-1]) == (a[x], a[y], b[x], b[y]), "bad segment ports")
            cycles.append([v + offsets[l] for v in u] + [v + offsets[r] for v in w[::-1]])
    demand(all(len(set(c)) == len(c) >= 3 for c in cycles), "nonsimple output cycle")
    demand(Counter(e for c in cycles for e in links(c, True)) == Counter(target), "physical edges differ")
    demand(len(cycles) == sum(n // 2 for n in orders) - tally["reflect"] - tally["long"], "incorrect saving")
    return cycles, len(target), tuple(tally[k] for k in ("components", "reflect", "long", "holes"))

def window_paths(path, m):
    blades = [(x, y, 2 * i, 2 * i + 1) for i, (x, y) in enumerate(zip(path, path[1:]))]
    saved, route = [], {}
    for c in range(m):
        cyc = [2 * m]
        for j in range(m):
            cyc += [(c + j) % (2 * m), (c - j - 1) % (2 * m)]
        used = set(links(cyc, True))
        b = [v for v in blades if edge(v[0], v[1]) in used]
        if b:
            for x, y, p in segments(cyc, b):
                route[edge(x, y)] = p if x < y else p[::-1]
        else:
            saved.append(cyc)
    demand(len(route) == len(blades), "window cut count")
    return saved, route


def stabilizer(p, red):
    tally = Counter()
    n = 2 * len(p)
    for mask in range(1 << len(red)):
        take = [e for j, e in enumerate(red) if mask & (1 << j)]
        adj = [set() for _ in range(n)]
        # Parallel edges in p and take affect edge count and make a two-vertex closed component.
        deg = [0] * n
        for x, y in list(p) + take:
            adj[x].add(y)
            adj[y].add(x)
            deg[x] += 1
            deg[y] += 1
        seen = set()
        typ = []
        for a in range(n):
            if a in seen:
                continue
            q = [a]
            seen.add(a)
            comp = []
            while q:
                u = q.pop()
                comp.append(u)
                for w in sorted(adj[u] - seen):
                    seen.add(w)
                    q.append(w)
            typ.append((len(comp), all(deg[w] == 2 for w in comp)))
        tally[(len(take), tuple(sorted(typ)))] += 1
    result = 0
    for (k, typ), cnt in tally.items():
        aut = 1
        for (size, closed), mult in Counter(typ).items():
            aut *= factorial(mult) * (size if closed else 2) ** mult
        result += (-1 if k % 2 else 1) * cnt * cnt * aut
    return result


def window_graph(path, f, m, r):
    left, u = window_paths(path, m)
    right, w = window_paths(path, r)
    shift = 2 * m + 1
    ans = left + [[x + shift for x in c] for c in right]
    for (i, j), seg in sorted(u.items()):
        a, b = f[i], f[j]
        demand(edge(a, b) in w, "outside supported stabilizer")
        rightseg = w[edge(a, b)] if b < a else w[edge(a, b)][::-1]
        ans.append(seg + [x + shift for x in rightseg])
    cuts = set(links(path, False))
    desired = Counter(itertools.combinations(range(shift), 2)) + Counter(itertools.combinations(range(shift, shift + 2 * r + 1), 2))
    labels = [x for u, v in zip(path, path[1:]) for x in (u, v)]
    for a, b in cuts:
        del desired[(a, b)]
        del desired[(a + shift, b + shift)]
    for x, j in zip(labels, f):
        desired[(x, shift + labels[j])] += 1
    demand(all(v == 1 for v in desired.values()), "nonsimple interface")
    demand(all(len(c) == len(set(c)) >= 3 for c in ans), "window nonsimple cycle")
    demand(Counter(e for c in ans for e in links(c, True)) == desired, "window physical edge mismatch")
    return [len(c) for c in ans]

def object_splice(orders, bundles):
    colors = []
    owner = []
    offsets = [sum(orders[:i]) for i in range(len(orders))]
    for i, n in enumerate(orders):
        m = n // 2
        for c in range(m):
            cyc = [n - 1]
            for j in range(m):
                cyc += [(c + j) % (2 * m), (c - j - 1) % (2 * m)]
            colors.append([x + offsets[i] for x in cyc])
            owner.append({i})
    expected = set(e for cyc in colors for e in links(cyc, True))
    for i, j, (u, v), (w, x) in bundles:
        a, b, d, f = u + offsets[i], v + offsets[i], w + offsets[j], x + offsets[j]
        cc = [k for k, cyc in enumerate(colors) if edge(a, b) in links(cyc, True)]
        dd = [k for k, cyc in enumerate(colors) if edge(d, f) in links(cyc, True)]
        demand(len(cc) == len(dd) == 1, "missing bundle knife")
        k, l = cc[0], dd[0]
        demand(not owner[k] & owner[l], "circle-object component repeats a bag")
        p = complement(colors[k], [a, b])
        q = complement(colors[l], [f, d])
        colors[k], colors[l] = p + q, []
        owner[k], owner[l] = owner[k] | owner[l], set()
        expected.difference_update((edge(a, b), edge(d, f)))
        cross = {edge(a, d), edge(b, f)}
        demand(not cross & expected and len(cross) == 2, "duplicate localized bundle")
        expected.update(cross)
    out = [cyc for cyc in colors if cyc]
    demand(all(len(set(cyc)) == len(cyc) >= 3 for cyc in out), "object splice repeats a vertex")
    demand(Counter(e for cyc in out for e in links(cyc, True)) == Counter(expected), "object physical edges")
    return len(out), len(expected)

def mono(f, red, blue):
    inv = {y: i for i, y in enumerate(f)}
    right = {edge(inv[a], inv[b]) for a, b in blue}
    if set(red) & right:
        return 0
    chains, closed = strips(len(f), set(red) | right)
    return len(closed) + (1 if any(len(c) % 2 for c in chains) else 2)
# END CORE


def fixture(l, r, a, b, perm):
    return (l, r, a, [b[x] for x in perm], [perm.index(x ^ 1) for x in perm])


def examples():
    path4 = [0, 1, 1, 2, 2, 3, 4, 5]
    path5 = [0, 1, 1, 2, 2, 3, 3, 4, 4, 5]
    path9 = [i + k for i in range(9) for k in (0, 1)]
    tri = [0, 1, 1, 2, 2, 0]
    a = fixture(0, 1, path4, path4, [7, 0, 5, 6, 2, 1, 3, 4])
    b = fixture(0, 1, path5, path5, [6, 0, 2, 1, 9, 4, 8, 3, 5, 7])
    c = fixture(0, 1, path9, path9, [7, 5, 12, 13, 1, 10, 3, 15, 14, 0, 17, 9, 8, 4, 11, 2, 16, 6])
    d = fixture(0, 1, tri, tri, [0, 1, 3, 2, 5, 4])
    star = [fixture(i, 0, [0, 1], [0, i], [0, 1]) for i in (1, 2, 3, 4)]
    cactus = [fixture(i, (i + 1) % 3, [0, 1], [1, 2], [1, 0]) for i in range(3)]
    cactus += [fixture(0, 3, [0, 2], [0, 1], [0, 1]), fixture(3, 4, [0, 2], [0, 1], [0, 1]), fixture(4, 0, [0, 2], [2, 3], [0, 1])]
    return [([13, 15], [a], True), ([19, 21], [b], True), ([37, 55], [c], False), ([17, 19], [d], False),
            ([19, 5, 5, 5, 5], star, False), ([17, 11, 11, 11, 11], cactus, False)]


WINDOW = [7, 6, 0, 9, 4, 2, 5, 1, 8, 3]
PERM = [6, 16, 12, 11, 15, 2, 17, 1, 0, 3, 13, 8, 10, 7, 9, 4, 14, 5]
MATCH = ((0, 7), (1, 6), (2, 9), (3, 12), (4, 15), (5, 14), (8, 13), (10, 11), (16, 17))


def test_small():
    demand(edge(3, 1) == (1, 3) and edge(2, 3) == (2, 3), "edge key")
    try:
        edge(2, 2)
    except CheckError:
        pass
    else:
        raise CheckError("accepted loop")
    demand(links([2, 0, 1], True) == [(0, 2), (0, 1), (1, 2)] and links([1], False) == [], "walk edges")
    es = [(0, 1), (1, 2), (0, 2), (3, 4)]
    lines, circs = strips(6, es)
    demand(lines == [[3, 4], [5]] and circs == [[0, 1, 2]], "degree-two pieces")
    cs = holes(set(es[:3] + [(0, 3), (3, 4), (0, 4)]))
    demand(cs == [[0, 1, 2], [0, 3, 4]], "figure-eight")
    fac = extend(9, 3, [es[:3]])
    demand(len(fac[0]) == 2 and len(fac) == 4, "frozen cycle")
    dd = [1, 0, 3, 2, 5, 4]
    ee = [5, 2, 1, 4, 3, 0]
    demand(necklaces(dd, ee) == [[0, 1, 2, 3, 4, 5]], "ordered components")
    demand(necklaces(dd, dd) == [[0, 1], [2, 3], [4, 5]], "double edges")
    u, w = examples()[:2]
    for args, ns, stat in ((u, (12, 183), (1, 1, 0, 0)), (w, (17, 381), (1, 0, 2, 0))):
        l, r, a, b, e = args[1][0]
        d = [i ^ 1 for i in range(len(a))]
        row, = necklaces(d, e)
        got = reflected(row, d, e, a, b)
        want = 3 if len(a) == 8 else 0
        demand(len(got) == want and all(all(p[p[x]] == x != p[x] for x in row) for p in got), "exact axis count")
        cycles, count, t = build(*args)
        demand((len(cycles), count) == ns and t == stat, "physical fixture")
    a2 = [0, 1, 1, 2, 3, 4, 4, 5, 6, 7]
    f2 = fixture(0, 1, a2, a2, [5, 3, 4, 9, 0, 7, 1, 8, 6, 2])
    c2, ec2, st2 = build([21, 23], [f2], True)
    demand((len(c2), ec2, st2) == (20, 463, (1, 1, 0, 0)), "two separate hinged pairs plus independent knife")
    bad = (0, 1, [0, 1, 0, 2], [1, 0, 2, 0], [3, 2, 1, 0])
    cb, eb, stb = build([9, 11], [bad], True)
    demand((len(cb), eb, stb) == (7, 91, (1, 0, 2, 0)), "simple four-label saturated axis obstruction")
    red9 = [(2 * j - 1, 2 * j) for j in range(1, 9)]
    demand(mono(PERM, red9, red9) == 5 and mono(list(range(18)), red9, red9) == 0, "monochrome controls")
    demand(complement([0, 1, 2, 3, 4], [2, 1, 0]) == [2, 3, 4, 0], "complement direction")
    demand(segments([0, 1, 2, 3, 4], [(0, 1, 0, 1), (1, 2, 2, 3)]) == [(1, 2, [1]), (3, 0, [2, 3, 4, 0])], "zero segment")
    for m in range(5, 11):
        saved, pieces = window_paths(WINDOW, m)
        demand(m - len(saved) == 5 and tuple(sorted(pieces)) == MATCH, "six exact windows")
    demand(window_graph(WINDOW, PERM, 5, 5) == [11, 15, 9, 13, 18, 9, 9, 13, 13], "minimum order")
    p = ((0, 2), (1, 4), (3, 5))
    red = [(1, 2), (3, 4)]
    count = 0
    for f in itertools.permutations(range(6)):
        same = {tuple(sorted((f[x], f[y]))) for x, y in p} == set(p)
        ok = all(tuple(sorted((f[x], f[y]))) not in red for x, y in red)
        count += int(same and ok)
    demand(stabilizer(p, red) == count, "direct stabilizer control")
    for breaks in (0, 1, 2):
        ring = [(i, (i + 1) % 3, (0, 3), (4, int((i + 1) % 3 < breaks))) for i in range(3)]
        if breaks == 2:
            demand(object_splice([5, 5, 5], ring) == (3, 30), "two distinct seams")
        else:
            try:
                object_splice([5, 5, 5], ring)
            except CheckError:
                pass
            else:
                raise CheckError("object guard ignored repeated bag")
    tree = [(0, 1, (0, 3), (0, 1)), (0, 2, (3, 1), (0, 1)), (0, 3, (1, 2), (0, 1))]
    demand(object_splice([5, 3, 3, 3], tree) == (2, 19), "all-order tree")
    actual = ([17, 19], [(0, 1, list(range(8)), [0, 0, 1, 1, 2, 2, 3, 4], [2, 5, 0, 4, 3, 1, 7, 6])], False)
    cycles, count, t = build(*actual)
    demand(t[-1] >= 1 and t[-2] >= 1, "unreturned cyclic hole control")


CHANGES = {
    'edge': [
        ('demand(a !' '= b, "loop',
         'demand(a >= 0 a' 'nd b >= 0, "loop'),
        ('(a, b) if ' 'a < b else',
         '(a, b) if ' 'a > b else'),
    ],
    'links': [
        ('list(zip(se' 'q, seq[1:]))',
         'list(zip(seq[' '1:], seq[2:]))'),
        ('if cyclic' ' and seq:',
         'if False and c' 'yclic and seq:'),
    ],
    'strips': [
        ('loops.ap' 'pend(row)',
         'paths.ap' 'pend(row)'),
        ('paths.append(r' 'ow)\n    return',
         'paths.append(row' '[:-1])\n    return'),
    ],
    'holes': [
        ('answer.ap' 'pend(cyc)',
         'answer.appe' 'nd(cyc[:-1])'),
        ('walk[walk.' 'index(y):]',
         'walk[walk.in' 'dex(y) + 1:]'),
    ],
    'seed': [
        ('n - 2 * v ' '+ len(cell)',
         'n - v + ' 'len(cell)'),
        ('max(e) < v and e' ' not in occupied',
         'max(e) < v - 1 and' ' e not in occupied'),
    ],
    'choices': [
        ('specs.append' '((S, co, 2))',
         'specs.append' '((S, co, 1))'),
        ('s - 1 if j ' '== -1 else 1',
         's - 2 if j ' '== -1 else 1'),
    ],
    'extend': [
        ('[a + [' 'z] + b]',
         '[a ' '+ b]'),
        ('[[n - 1] ' '+ row[0]]',
         '[row' '[0]]'),
    ],
    'necklaces': [
        ('ans.app' 'end(row)',
         'ans.append' '(row[:-1])'),
        ('d[x] if len(row' ') % 2 else e[x]',
         'd[x] if len(row' ') % 2 else d[x]'),
    ],
    'reflected': [
        ('range(k' ' // 2):',
         'range(k /' '/ 2 - 1):'),
        ('phys[x] == p' 'hys[mate[y]]',
         'phys[x] != p' 'hys[mate[y]]'),
    ],
    'segments': [
        ('(j - k - 1)' ' % len(full)',
         '(j - k) %' ' len(full)'),
        ('seen.append((k,' ' by[x], by[y]))',
         'seen.append((k,' ' by[y], by[x]))'),
    ],
    'orbit_jobs': [
        ('path = [phys[y], phys[x]' ', nxt, phys[u], phys[v]]',
         'path = [phys[y], phys[x]' ', nxt, phys[v], phys[u]]'),
        ('jobs.append(("cut' '", path, blades))',
         'jobs.append(("cut",' ' path, blades[:1]))'),
    ],
    'returning': [
        ('jobs.append(("lon' 'g", path, (a, b)))',
         'jobs.append(("lon' 'g", path, (b, a)))'),
        ('jobs.append(("ho' 'le", cyc, None))',
         'jobs.append(("hole", ' 'cyc[::-1][1:], None))'),
    ],
    'complement': [
        ('len(cyc) - l' 'en(line) + 2',
         'len(cyc) - l' 'en(line) + 1'),
        ('pos - s' 'ign * j',
         'pos + s' 'ign * j'),
    ],
    'mono': [
        ('if set(red' ') & right:',
         'if not set(r' 'ed) & right:'),
        ('return len(cl' 'osed) + (1 if',
         'return' ' (1 if'),
    ],
    'object_splice': [
        ('colors[k], color' 's[l] = p + q, []',
         'colors[k], colors[' 'l] = p + q[:-1], []'),
        ('cross = {edge(a,' ' d), edge(b, f)}',
         'cross = {edge(a,' ' f), edge(b, d)}'),
    ],
    'window_paths': [
        ('(c - j - 1) % (2 *' ' m)]\n        used =',
         '(c - j - 2) % (2 *' ' m)]\n        used ='),
        ('saved.ap' 'pend(cyc)',
         'saved.ex' 'tend([])'),
    ],
    'stabilizer': [
        ('* cnt * ' 'cnt * aut',
         '* cnt' ' * aut'),
        ('(size if cl' 'osed else 2)',
         '(size if cl' 'osed else 1)'),
    ],
    'window_graph': [
        ('if b < ' 'a else w',
         'if b > ' 'a else w'),
        ('desired[(x, shift ' '+ labels[j])] += 1',
         'desired[(x, shift ' '+ labels[j])] += 2'),
    ],
    'build': [
        ('tally["ref' 'lect"] += 1',
         'tally["ref' 'lect"] += 2'),
        ('if use_axe' 's and axes:',
         'if use_axes and axe' 's and len(row) == 2:'),
    ],
}


def mutation_suite():
    raw = Path(__file__).read_bytes()
    demand(raw[:3] != bytes((239, 187, 191)) and b"\r" not in raw and max(map(len, raw.splitlines())) <= 240, "source hygiene")
    src = raw.decode("utf-8")
    tree = ast.parse(src)
    for t in ast.walk(tree):
        demand(type(t).__name__ not in {"Div", "Assert", "Match"}, "nonportable syntax")
        demand(not (isinstance(t, ast.Constant) and isinstance(t.value, float)), "float")
        demand(not (isinstance(t, ast.Attribute) and t.attr == "bit_count"), "new API")
        demand(not (isinstance(t, ast.BinOp) and isinstance(t.op, ast.Pow) and isinstance(t.right, ast.UnaryOp)), "signed power")
    core = src[src.index("# BEGIN CORE"):src.index("# END CORE")]
    funcs = {t.name: ast.get_source_segment(core, t) for t in ast.walk(ast.parse(core)) if isinstance(t, ast.FunctionDef)}
    boiler = {"demand", "fixture", "examples", "test_small", "mutation_suite", "main"}
    demand(set(funcs) == set(CHANGES) and {t.name for t in ast.walk(tree) if isinstance(t, ast.FunctionDef)} == set(funcs) | boiler, "AST scope")
    killed = 0
    for name, changes in CHANGES.items():
        demand(len(set(changes)) >= 2, "too few mutations")
        for old, new in changes:
            demand(src.count(old) == 1 and core.count(old) == 1 and funcs[name].count(old) == 1 and old != new, "nonunique anchor " + name)
            ns = dict(globals())
            exec(compile(core.replace(old, new, 1), "<mutated-core>", "exec"), ns)
            exec(compile(ast.get_source_segment(src, next(t for t in tree.body if isinstance(t, ast.FunctionDef) and t.name == "test_small")), "<semantic-suite>", "exec"), ns)
            try:
                ns["test_small"]()
            except CheckError:
                killed += 1
            else:
                raise CheckError("mutant survived: " + name + ": " + old)
    return len(funcs), killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    test_small()
    rows = []
    for orders, config, axes in examples():
        cycles, ec, stats = build(orders, config, axes)
        rows.append((len(cycles), ec, stats, tuple(tuple(c) for c in cycles)))
    totals = [(ct, ec, stats) for ct, ec, stats, _ in rows]
    expected = [(12, 183, (1, 1, 0, 0)), (17, 381, (1, 0, 2, 0)), (40, 2151, (3, 0, 5, 0)),
                (14, 307, (3, 0, 3, 0)), (13, 211, (4, 0, 4, 0)), (22, 356, (6, 0, 6, 0))]
    demand(totals == expected, "full regression")
    simple = stabilizer(MATCH, [(2 * j - 1, 2 * j) for j in range(1, 9)])
    demand(simple == 118950658 and len(window_graph(WINDOW, PERM, 15, 21)) == 35, "full stabilizer and wide example")
    count, rejected = mutation_suite()
    print("stage | exact detachment + genuine reflections + long returns")
    print("Physical cycles/edges: " + " ".join("%d:%d" % (r[0], r[1]) for r in rows))
    print("18-cut double path: %d simple labeled stabilizer interfaces, all admissible orders" % simple)
    print("Full directed cycle transcript SHA256: " + hashlib.sha256(repr(rows).encode("ascii")).hexdigest())
    print("Production functions: %d; unique semantic mutants rejected: %d" % (count, rejected))


if __name__ == "__main__":
    main()
