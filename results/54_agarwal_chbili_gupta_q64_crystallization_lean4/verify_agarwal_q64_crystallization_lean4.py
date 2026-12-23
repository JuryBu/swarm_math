import ast
import sys
from pathlib import Path


class CheckError(RuntimeError):
    pass


def require(ok, topic):
    if not ok:
        raise CheckError(topic)


# Mathematical functions.
def small_graph():
    t = [[0] * 16 for _ in range(4)]
    patterns = (((0, 1), ((0, 1, 2, 3, 4, 5), (6, 7, 8, 9), (10, 11, 12, 13, 14, 15))),
                ((3, 2), ((6, 5, 11, 1, 13, 3), (4, 7, 15, 9), (14, 8, 10, 0, 12, 2))))
    for colors, cycles in patterns:
        for row in cycles:
            for i, x in enumerate(row):
                y = row[(i + 1) % len(row)]
                c = colors[i % 2]
                t[c][x], t[c][y] = y, x
    return tuple(map(tuple, t))


def large_graph():
    rows = [[] for _ in range(4)]
    for x in range(20):
        i, r, t = x // 4, x % 2, x // 2 % 2
        moves = (((i + 2 * r - 1) % 5, 1 - r, t), (i, 1 - r, t),
                 ((i + 2 - 4 * t) % 5, r, 1 - t), (i, r, 1 - t))
        for c, (j, a, b) in enumerate(moves):
            rows[c].append(4 * j + 2 * b + a)
    return tuple(map(tuple, rows))


def components(g, colors):
    waiting = set(range(len(g[0])))
    blocks = []
    while waiting:
        active = [min(waiting)]
        reached = set(active)
        while active:
            x = active.pop()
            for c in colors:
                y = g[c][x]
                if y not in reached:
                    active.append(y)
                    reached.add(y)
        blocks.append(frozenset(reached))
        waiting.difference_update(reached)
    return tuple(blocks)


def evaluate(g, w, x):
    for c in w:
        x = g[c][x]
    return x


def group(g):
    start = tuple(range(len(g[0])))
    active = [start]
    seen = {start}
    while active:
        a = active.pop()
        for c in g:
            b = tuple(c[i] for i in a)
            if b not in seen:
                active.append(b)
                seen.add(b)
    return seen


def insert(g, colors, b):
    u = len(g[0])
    v = u + 1
    out = []
    for c, old in enumerate(g):
        row = list(old) + [v, u]
        if c in colors:
            a = old[b]
            row[b], row[u], row[a], row[v] = u, b, v, a
        out.append(tuple(row))
    return tuple(out)


def cancel(g, colors, b):
    v = len(g[0]) - 1
    out = []
    for c, new in enumerate(g):
        old = list(new[:-2])
        if c in colors:
            a = new[v]
            old[b], old[a] = a, b
        out.append(tuple(old))
    return tuple(out)


def pump(g, sizes, b):
    record = []
    for q in sizes:
        before = len(g[0])
        steps = [(1, 3)] + [(2, 3)] * (q - 1)
        for pair in steps:
            u = len(g[0])
            nxt = insert(g, pair, b)
            record.append((g, nxt, pair, b))
            g, b = nxt, u + 1
        new = frozenset(range(before, len(g[0])))
        require(new in components(g, (0, 2)), "new ring")
    return g, record


# Independent specifications and semantic tests.
def check(core):
    first = core["small_graph"]()
    second = core["large_graph"]()
    comp = core["components"]
    walk = core["evaluate"]
    words = [[], [1, 2, 4, 3], [3, 4, 2, 1], [1, 4, 2, 3], [2, 3, 1, 4],
             [1, 2, 1, 3, 4, 2], [2, 1, 4, 2, 3, 4], [1, 2, 1, 4, 3, 1]]
    for g in (first, second):
        n = len(g[0])
        require(len(g) == 4 and all(len(r) == n for r in g), "shape")
        require(all(0 <= y < n and x != y and r[y] == x for r in g for x, y in enumerate(r)), "matching")
        for e in range(4):
            keep = tuple(i for i in range(4) if i != e)
            require(comp(g, keep) == (frozenset(range(n)),), "deleted color")
            pairs = [len(comp(g, (a, b))) for a in keep for b in keep if a < b]
            require(sum(pairs) - n // 2 == 2, "link")
    require(first[0][0] == 1 and first[3][6] == 5, "phase")
    require(second[0][0] == 17 and second[2][0] == 10, "coordinates")
    ws = [[c - 1 for c in w] for w in words]
    require([walk(first, w, 0) for w in ws] == [0] * 8, "fixed words")
    require([walk(first, w, 1) for w in ws] == [1, 3, 5, 7, 9, 10, 12, 14], "distinct images")
    forms = {tuple(4 * ((x // 4 + (a if x % 2 == 0 else -a) + (b if x // 2 % 2 == 0 else -b)) % 5)
                   + ((x % 2) ^ r) + 2 * ((x // 2 % 2) ^ t) for x in range(20))
             for a in range(5) for b in range(5) for r in (0, 1) for t in (0, 1)}
    require(len(forms) == 100 and core["group"](second) == forms, "two factors")
    for n in (3, 4, 6):
        g = tuple((1, 0) for _ in range(n + 1))
        for _ in range(2):
            g = core["insert"](g, (0, 1), 0)
        require(g[1][0] != g[3][0] and len(g[0]) == 6, "preparation")
        sizes = (1, 2, 3, 5, 7)
        out, record = core["pump"](g, sizes, 0)
        require(len(record) == sum(sizes) and len(out[0]) == 6 + 2 * sum(sizes), "schedule length")
        for old, new, pair, p in record:
            u = len(old[0])
            require(old[pair[0]][p] != old[pair[1]][p], "pivot")
            require(core["cancel"](new, pair, p) == old, "inverse")
            for c, row in enumerate(new):
                require(all(row[y] == x and x != y for x, y in enumerate(row)), "insertion matching")
                if c not in pair:
                    require(row == old[c] + (u + 1, u), "closed color")
                else:
                    a = old[c][p]
                    require((row[p], row[u], row[u + 1], row[a]) == (u, p, a, u + 1), "open color")
            colors = list(range(n + 1))
            for e in colors:
                require(len(comp(new, tuple(c for c in colors if c != e))) == 1, "contraction")
            require(frozenset((u, p)) in comp(new, pair), "separation")
        offset = 6
        for q in sizes:
            block = frozenset(range(offset, offset + 2 * q))
            require(block in comp(out, (0, 2)), "permanent ring")
            orbit = set()
            x = offset
            for _ in range(q):
                orbit.add(x)
                x = walk(out, (2, 0), x)
            require(x == offset and len(orbit) == q, "period")
            offset += 2 * q
    return (16, 128, 20, 100)

MUTATIONS = (
    ('small_graph', '28332c2032292c202828362c2035', '28322c2033292c202828362c2035'),
    ('small_graph', '28302c2031292c202828302c2031', '28312c2030292c202828302c2031'),
    ('large_graph', '69202b2032202a2072202d2031', '69202b2031202d2032202a2072'),
    ('large_graph', '69202b2032202d2034202a2074', '69202b2034202a2074202d2032'),
    ('components', '666f72206320696e20636f6c6f72733a', '666f72206320696e20636f6c6f72735b3a315d3a'),
    ('components', '72657475726e207475706c6528626c6f636b7329', '72657475726e207475706c6528626c6f636b7329202b207475706c6528626c6f636b7329'),
    ('evaluate', '666f72206320696e20773a', '666f72206320696e2072657665727365642877293a'),
    ('evaluate', '78203d20675b635d5b785d', '78203d20675b2863202b2031292025206c656e2867295d5b785d'),
    ('group', '666f72206320696e20673a', '666f72206320696e20675b3a325d3a'),
    ('group', '7475706c652872616e6765286c656e28675b305d292929', '7475706c652872657665727365642872616e6765286c656e28675b305d29292929'),
    ('insert', '6966206320696e20636f6c6f72733a0a20202020202020202020202061203d206f6c645b625d', '69662063206e6f7420696e20636f6c6f72733a0a20202020202020202020202061203d206f6c645b625d'),
    ('insert', '752c20622c20762c2061', '762c20612c20752c2062'),
    ('cancel', '61203d206e65775b765d', '61203d206e65775b76202d20315d2025206c656e286f6c6429'),
    ('cancel', '6f6c645b625d2c206f6c645b615d203d20612c2062', '6f6c645b625d2c206f6c645b615d203d20622c2061'),
    ('pump', '2871202d203129', '71'),
    ('pump', '672c2062203d206e78742c2075202b2031', '672c2062203d206e78742c2075'),
)


def test_changes(source):
    chunk = source.split("# Mathematical functions.\n", 1)[1].split("# Independent specifications", 1)[0]
    tree = ast.parse(chunk)
    spans = {n.name: ast.get_source_segment(chunk, n) for n in tree.body if isinstance(n, ast.FunctionDef)}
    counts = dict.fromkeys(spans, 0)
    for owner, old_hex, new_hex in MUTATIONS:
        old = bytes.fromhex(old_hex).decode("ascii")
        new = bytes.fromhex(new_hex).decode("ascii")
        body = spans[owner]
        require(source.count(old) == 1 and body.count(old) == 1 and chunk.count(body) == 1, "physical edit")
        bad = chunk.replace(body, body.replace(old, new))
        ns = {"require": require}
        exec(compile(bad, "<variant>", "exec"), ns)
        try:
            check(ns)
        except CheckError:
            counts[owner] += 1
        else:
            raise CheckError("surviving change: " + owner)
    require(all(n >= 2 for n in counts.values()), "coverage")
    return len(counts), sum(counts.values())


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    source = Path(__file__).read_bytes().decode("utf-8")
    require(check(globals()) == (16, 128, 20, 100), "comparison")
    functions, changes = test_changes(source)
    print("Small model: 16 vertices, group size at least 128.")
    print("Large model: 20 vertices, group size exactly 100.")
    print("Schedules: 3 dimensions, 54 scheduled insertions plus 6 preparatory moves.")
    print("Mathematical functions: %d; rejected semantic changes: %d." % (functions, changes))


if __name__ == "__main__":
    main()
