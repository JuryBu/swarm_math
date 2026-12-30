"""Offline, exact checks for maximal vertex indegrees. Run with --mutate for fault injection."""

import hashlib
import itertools
import random
import subprocess
import sys
import tempfile
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def check(test, label):
    if not test:
        raise Failure(label)


def pairs(n):
    return list(itertools.combinations(range(n), 2))


def matrix(n, f):
    t = [[0] * n for _ in range(n)]
    for a, b in pairs(n):
        t[a][b] = t[b][a] = f(a, b)
    return tuple(map(tuple, t))


def valid(t, squared=False):
    n = len(t)
    if not n or any(len(r) != n for r in t):
        return False
    for i, row in enumerate(t):
        if row[i] != 0 or any(row[j] <= 0 for j in range(n) if j != i):
            return False
        if len(set(row)) != n:
            return False
        if any(row[j] != t[j][i] for j in range(n)):
            return False
    for a, b, c in itertools.combinations(range(n), 3):
        x, y, z = sorted([t[a][b], t[b][c], t[a][c]])
        slack = z - (x + y)
        if not squared and slack > 0:
            return False
        if squared and slack > 0 and slack * slack > 4 * x * y:
            return False
    return True


def lp_rank(n, order):
    m = len(order)
    check(sorted(order) == pairs(n), "rank domain")
    ranks = {e: i for i, e in enumerate(order)}
    base = 4 * n * m + 1
    t = matrix(n, lambda a, b: base + ranks[a, b])
    check((n - 1) * (2 * base * m + m * m) < base * base, "Euclidean margin")
    values = [t[a][b] for a, b in order]
    check(all(y - x >= 1 for x, y in zip(values, values[1:])), "LP order margin")
    check(valid(t), "LP feasibility")
    return t


def root_star(t, v):
    n = len(t)
    adj = [0] * n
    for x, y in pairs(n):
        if v not in (x, y) and t[x][y] > min(t[v][x], t[v][y]):
            adj[x] |= 1 << y
            adj[y] |= 1 << x

    @lru_cache(None)
    def choose(mask):
        if mask == 0:
            return ()
        bit = mask & -mask
        x = bit.bit_length() - 1
        left = mask ^ bit
        take = (x,) + choose(left & adj[x])
        skip = choose(left)
        return take if len(take) >= len(skip) else skip

    points = choose(((1 << n) - 1) ^ (1 << v))
    order = tuple(sorted(points, key=lambda x: t[v][x], reverse=True))
    for i, x in enumerate(order):
        check(all(t[x][v] < t[x][y] for y in order[:i]), "star order")
    return len(points)


def brute(t):
    n = len(t)
    best = [0] * n
    for p in itertools.permutations(range(n)):
        count = [0] * n
        for i in range(1, n):
            x = p[i]
            y = min(p[:i], key=t[x].__getitem__)
            count[y] += 1
        best = [max(a, b) for a, b in zip(best, count)]
    return tuple(best)


def degrees(t):
    return tuple(root_star(t, v) for v in range(len(t)))


def drop(t, u):
    return tuple(tuple(x for j, x in enumerate(row) if j != u) for i, row in enumerate(t) if i != u)


def mass(d, scale):
    return sum(1 << (scale - k) for k in d)


def local(t, d):
    n = len(t)
    a, b = min(pairs(n), key=lambda e: t[e[0]][e[1]])
    s = mass(d, n)
    totals = 0
    for loser, winner in [(a, b), (b, a)]:
        sm = degrees(drop(t, loser))
        remaining = [v for v in range(n) if v != loser]
        for v, old in zip(remaining, sm):
            check(d[v] >= old + int(v == winner), "extension")
        totals += mass(sm, n)
    check(2 * s <= totals, "arithmetic mean")
    return (a, b, s, totals)


def probe():
    t = matrix(3, lambda i, j: {(0, 1): 3, (0, 2): 4, (1, 2): 5}[i, j])
    check(valid(t), "3-4-5 distance")
    one = ((0,),)
    check(valid(one) and degrees(one) == (0,), "single point")
    check(not valid(()) and not valid(((0, 1),)), "empty or nonsquare")
    check(not valid(((1, 2), (2, 0))), "diagonal")
    check(not valid(((0, -1), (-1, 0))), "negative")
    check(not valid(((0, 1), (2, 0))), "asymmetry")
    def tri(a, b, c):
        return ((0, a, b), (a, 0, c), (b, c, 0))
    check(not valid(tri(2, 2, 3)), "tie")
    check(valid(tri(2, 3, 5)) and not valid(tri(2, 3, 6)), "ordinary triangle")
    check(valid(tri(4, 9, 25), True) and not valid(tri(4, 9, 26), True), "squared triangle")
    check(valid(tri(9, 16, 4), True), "negative radical slack")
    check(brute(t) == degrees(t) == (2, 2, 1), "triangle degrees")
    check(local(t, degrees(t)) == (0, 1, 8, 16), "closest pair triangle")
    check(mass((1, 3, 3), 3) == 6, "mass")
    order = [(0, 1), (2, 3), (0, 2), (1, 3), (1, 2), (0, 3)]
    z = lp_rank(4, order)
    check([z[a][b] for a, b in order] == list(range(97, 103)), "LP certificate")
    check(drop(z, 1) == ((0, 99, 102), (99, 0, 98), (102, 98, 0)), "delete")
    for i in range(8):
        perm = pairs(5)
        random.Random(731 + i).shuffle(perm)
        w = lp_rank(5, perm)
        d = degrees(w)
        check(d == brute(w), "permutations")
        local(w, d)


def hierarchy(n, rng):
    cl = [[v] for v in range(n)]
    depth = {}
    t = 0
    while len(cl) > 1:
        rng.shuffle(cl)
        a, b = cl.pop(), cl.pop()
        t += 1
        for i in a:
            for j in b:
                depth[tuple(sorted((i, j)))] = t
        cl.append(a + b)
    return depth


def family(n, name, seed):
    rng = random.Random(seed)
    e = pairs(n)
    if name == "simplex":
        rng.shuffle(e)
        return lp_rank(n, e), False
    if name == "ultra-refined":
        depth = hierarchy(n, rng)
        rng.shuffle(e)
        off = {p: i for i, p in enumerate(e)}
        m = len(e) + 1
        return matrix(n, lambda i, j: (n + depth[i, j]) * m + off[i, j]), False
    if name == "line":
        while True:
            p = rng.sample(range(1 << 19), n)
            t = matrix(n, lambda i, j: abs(p[i] - p[j]))
            if valid(t):
                return t, False
    if name == "plane":
        while True:
            p = [(rng.randrange(1 << 12), rng.randrange(1 << 12)) for _ in range(n)]
            t = matrix(n, lambda i, j: sum((a - b) ** 2 for a, b in zip(p[i], p[j])))
            if valid(t, True):
                return t, True
    if name == "tree":
        weights = list(range(n - 1))
        rng.shuffle(weights)
        paths = [0]
        for i in range(1, n):
            paths.append(paths[rng.randrange(i)] ^ (1 << weights[i - 1]))
        return matrix(n, lambda i, j: paths[i] ^ paths[j]), False
    raise Failure("unknown family")


def sat_level(t, root, k):
    ids = [i for i in range(len(t)) if i != root]
    bad = [(a, b) for a, b in itertools.combinations(ids, 2)
           if t[a][b] < t[root][a] and t[a][b] < t[root][b]]
    for cand in itertools.combinations(ids, k):
        chosen = set(cand)
        if all(a not in chosen or b not in chosen for a, b in bad):
            return True
    return False


def census4():
    edges = pairs(4)
    hist = {}
    for p in itertools.permutations(edges):
        t = lp_rank(4, p)
        d = degrees(t)
        check(d == brute(t), "all four point permutations")
        val = mass(d, 3)
        hist[val] = hist.get(val, 0) + 1
    return hist


def census5():
    # For a triple only its shortest edge affects the compatibility tests for its three roots.
    edges = pairs(5)
    triples = [tuple(edges.index(e) for e in itertools.combinations(c, 2))
               for c in itertools.combinations(range(5), 3)]
    hist = {}
    for digits in itertools.product(range(3), repeat=len(triples)):
        before = [0] * len(edges)
        for k, t in zip(digits, triples):
            low = t[k]
            for j in t:
                if j != low:
                    before[j] |= 1 << low
        used = 0
        order = []
        while len(order) < len(edges):
            u = next((j for j, pred in enumerate(before) if not ((1 << j) & used) and not (pred & ~used)), -1)
            if u < 0:
                break
            order.append(edges[u])
            used |= 1 << u
        if len(order) == len(edges):
            t = lp_rank(5, order)
            val = mass(degrees(t), 4)
            check(val <= 16, "five point sum")
            hist[val] = hist.get(val, 0) + 1
    return hist


def main():
    probe()
    h = census4()
    print("four points: denominator 8; numerators/counts:", sorted(h.items()))
    check(h == {6: 192, 7: 192, 8: 336}, "four point census")
    five = census5()
    check(five == {10: 180, 11: 1680, 12: 1980, 13: 2040, 14: 1200, 15: 240, 16: 105}, "five point census")
    print("five points: feasible shortest-side assignments, denominator 16:", sorted(five.items()))
    records = hashlib.sha256()
    for name in ("line", "plane", "tree", "ultra-refined", "simplex"):
        rows = []
        for n in range(4, 15):
            equal = 0
            for seed in range(16):
                t, sq = family(n, name, 1000 * n + seed)
                check(valid(t, sq), "geometry")
                d = degrees(t)
                if name == "simplex":
                    for v, dv in enumerate(d):
                        check(sat_level(t, v, dv) and not sat_level(t, v, dv + 1), "cardinality SAT")
                if n <= 6:
                    check(d == brute(t), "family permutation oracle")
                _, _, s, total = local(t, d)
                check(s <= 1 << n, "sum")
                equal += int(s == 1 << n)
                record = (name, n, seed, d, s, total)
                records.update((repr(record) + "\n").encode("ascii"))
            rows.append(equal)
        print(name + ": equality counts among 16 at each n=4,...,14:", *rows)
    expected = "494e3321aad743f045f56d6aa28dfbf5b86fb57625eee7604c36b791b36f5c34"
    check(records.hexdigest() == expected, "family digest")
    print("880 exact family records:", records.hexdigest())


def mutations():
    return [
        ("if not n or any(len(r) != n for r in t):", "if any(len(r) != n for r in t):"),
        ("if row[i] != 0 or any(row[j] <= 0 for j in range(n) if j != i):",
         "if any(row[j] <= 0 for j in range(n) if j != i):"),
        ("if row[i] != 0 or any(row[j] <= 0 for j in range(n) if j != i):", "if row[i] != 0:"),
        ("if len(set(row)) != n:", "if len(set(row)) > n:"),
        ("if any(row[j] != t[j][i] for j in range(n)):", "if any(row[j] != t[i][j] for j in range(n)):"),
        ("slack = z - (x + y)", "slack = z - (x - y)"),
        ("if not squared and slack > 0:", "if not squared and slack >= 0:"),
        ("if squared and slack > 0 and slack * slack > 4 * x * y:",
         "if squared and slack > 0 and slack * slack >= 4 * x * y:"),
        ("if squared and slack > 0 and slack * slack > 4 * x * y:",
         "if squared and slack > 0 and slack * slack > 5 * x * y:"),
        ("base = 4 * n * m + 1", "base = n + 1"),
        ("t = matrix(n, lambda a, b: base + ranks[a, b])", "t = matrix(n, lambda a, b: base + m - ranks[a, b])"),
        ("if v not in (x, y) and t[x][y] > min(t[v][x], t[v][y]):",
         "if v not in (x, y) and t[x][y] > max(t[v][x], t[v][y]):"),
        ("if v not in (x, y) and t[x][y] > min(t[v][x], t[v][y]):",
         "if v not in (x, y) and t[x][y] < min(t[v][x], t[v][y]):"),
        ("adj[x] |= 1 << y", "adj[x] |= 1 << x"),
        ("take = (x,) + choose(left & adj[x])", "take = (x,) + choose(left)"),
        ("take = (x,) + choose(left & adj[x])", "take = (x,)"),
        ("return take if len(take) >= len(skip) else skip", "return take"),
        ("return take if len(take) >= len(skip) else skip", "return skip"),
        ("order = tuple(sorted(points, key=lambda x: t[v][x], reverse=True))",
         "order = tuple(sorted(points, key=lambda x: t[v][x]))"),
        ("y = min(p[:i], key=t[x].__getitem__)", "y = max(p[:i], key=t[x].__getitem__)"),
        ("count[y] += 1", "count[x] += 1"),
        ("count[y] += 1", "count[y] += 2"),
        ("return sum(1 << (scale - k) for k in d)", "return sum(1 << (scale + k) for k in d)"),
        ("a, b = min(pairs(n), key=lambda e: t[e[0]][e[1]])", "a, b = max(pairs(n), key=lambda e: t[e[0]][e[1]])"),
        ("totals += mass(sm, n)", "totals += mass(sm, n + 1)"),
    ]


def flag_tuple():
    f = sys.flags
    return (int(f.dont_write_bytecode), int(f.no_site), int(f.optimize))


def mutate():
    src = Path(__file__).read_bytes().decode("ascii").splitlines()
    flags = flag_tuple()
    args = (["-B"] if flags[0] else []) + (["-S"] if flags[1] else []) + ["-O"] * flags[2]
    def launch(path):
        return subprocess.run([sys.executable] + args + [str(path), "--probe"], capture_output=True, timeout=30)
    prefix = ("FLAGS " + repr(flags) + "\n").encode("ascii")
    base = launch(Path(__file__))
    check(base.returncode == 0 and base.stdout == prefix + b"OK\n" and not base.stderr, "baseline child")
    with tempfile.TemporaryDirectory(prefix="onn-indegree-mutations-") as temp:
        for k, (old, new) in enumerate(mutations()):
            spots = [i for i, line in enumerate(src) if line.lstrip() == old]
            check(len(spots) == 1, "mutation source " + str(k))
            i = spots[0]
            lines = src[:]
            lines[i] = src[i][:-len(old)] + new
            path = Path(temp).joinpath("variant_" + str(k) + ".py")
            path.write_bytes(("\n".join(lines) + "\n").encode("ascii"))
            r = launch(path)
            check(r.returncode == 7 and not r.stderr and r.stdout.startswith(prefix + b"REJECT "),
                  "surviving or invalid variant " + str(k + 1) + ": " + repr(r.stdout + r.stderr))
    print("Single-line mathematical/metric variants rejected:", len(mutations()))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--probe"]:
            print("FLAGS", flag_tuple())
            probe()
            print("OK")
        elif sys.argv[1:] == ["--mutate"]:
            mutate()
        elif not sys.argv[1:]:
            main()
        else:
            raise Failure("arguments")
    except Failure as err:
        print("REJECT", err)
        sys.exit(7)
