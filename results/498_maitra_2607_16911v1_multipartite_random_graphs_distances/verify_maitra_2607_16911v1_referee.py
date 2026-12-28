"""Finite exact audit. Run with --mutate for destructive tests on TEMPORARY COPIES ONLY."""
import ast
import collections
import itertools
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Rejected(Exception):
    pass


def ck(value, tag):
    if not value:
        raise Rejected(tag)


def masks(n):
    return range(1 << n)


def members(mask, n):
    return [i for i in range(n) if mask & (1 << i)]


def flow(rows, b):
    # Integer residual network. Work in units of 1/(a*b).
    a = len(rows)
    t = a + b + 1
    cap = [[0] * (t + 1) for _ in range(t + 1)]
    for i, nbr in enumerate(rows, 1):
        cap[0][i] = b
        for j in members(nbr, b):
            cap[i][1 + a + j] = a * b
    for j in range(b):
        cap[1 + a + j][t] = a
    done = 0
    while True:
        prev = {0: None}
        queue = collections.deque([0])
        while queue and t not in prev:
            x = queue.popleft()
            for y, c in enumerate(cap[x]):
                if c > 0 and y not in prev:
                    prev[y] = x
                    queue.append(y)
        if t not in prev:
            return Q(done, a * b)
        path = []
        y = t
        while prev[y] is not None:
            path.append((prev[y], y))
            y = prev[y]
        delta = min(cap[x][y] for x, y in path)
        for x, y in path:
            cap[x][y] -= delta
            cap[y][x] += delta
        done += delta


def cut(rows, b):
    a = len(rows)
    loss = Q(0)
    for s in masks(a):
        nbr = 0
        for i in members(s, a):
            nbr |= rows[i]
        miss = Q(len(members(s, a)), a) - Q(len(members(nbr, b)), b)
        loss = max(loss, miss)
    return 1 - loss


def test_flow():
    counts = 0
    for a, b in ((1, 3), (2, 2), (2, 3), (3, 2), (3, 3)):
        for rows in itertools.product(masks(b), repeat=a):
            f = flow(rows, b)
            ck(f == cut(rows, b) and 0 <= f <= 1, "flowcut")
            counts += 1
    ck(counts == 664, "flowsize")
    return counts


def allfib(n, edges):
    fs = collections.defaultdict(list)
    for g in masks(len(edges)):
        deg = [0] * n
        for e in members(g, len(edges)):
            x, y = edges[e]
            deg[x] += 1
            deg[y] += 1
        fs[tuple(deg)].append(g)
    return fs


def rel(left, right):
    return [sum(1 << j for j, h in enumerate(right) if g & h == g) for g in left]


def matching(xs):
    if not xs:
        yield frozenset()
        return
    x = xs[0]
    for i in range(1, len(xs)):
        for rest in matching(xs[1:i] + xs[i + 1:]):
            yield rest | {(x, xs[i])}


def test_fib():
    totals = [0, 0]
    for kind in range(2):
        if kind == 0:
            n = 4
            edges = list(itertools.combinations(range(n), 2))
            lower = (1, 1, 0, 0)
            upper = (1, 1, 2, 0)
        else:
            n = 4
            edges = list(itertools.product(range(2), range(2, 4)))
            lower = (1, 0, 1, 0)
            upper = (1, 2, 1, 2)
        fs = allfib(n, edges)
        ck(tuple(y - x for x, y in zip(lower, upper)) not in fs, "notgraph")
        ck(flow(rel(fs[lower], fs[upper]), len(fs[upper])) == 0, "zeroflow")
        for key, left in fs.items():
            for j, (x, y) in enumerate(edges):
                more = list(key)
                more[x] += 1
                more[y] += 1
                if tuple(more) not in fs:
                    continue
                right = fs[tuple(more)]
                good = [g for g in left if not g & (1 << j)]
                used = {h for h in right if h & (1 << j)}
                ck({g | (1 << j) for g in good} == used, "bijection")
                rows = rel(left, right)
                m = len(good)
                p = Q(m, max(len(left), len(right)))
                ck(p == flow(rows, len(right)) == cut(rows, len(right)), "single")
                ck((p == 1) == (m == len(left) == len(right)), "certain")
                totals[kind] += 1
    for m in range(1, 6):
        arr = list(matching(tuple(range(2 * m))))
        yes = sum((0, 1) in g for g in arr)
        ck(len(set(arr)) == math.prod(range(1, 2 * m, 2)), "matchcount")
        ck(Q(yes, len(arr)) == Q(1, 2 * m - 1), "matchprob")
        perm = list(itertools.permutations(range(m)))
        hit = sum(p[0] == 0 for p in perm)
        ck(len(perm) == math.factorial(m) and Q(hit, len(perm)) == Q(1, m), "permprob")
        ck(all(len(g) == m and len(set(itertools.chain.from_iterable(g))) == 2 * m for g in arr), "diff")
        ck(all(len(g - {(0, 1)}) == m - 1 for g in arr if (0, 1) in g), "rest")
        ck(any(set(p[1:]) == set(range(1, m)) for p in perm if p[0] == 0), "birest")
    edges = list(itertools.combinations(range(6), 2))
    # Only the two relevant fibers; avoid saving the entire dictionary.
    fs = allfib(6, edges)
    left = fs[(4, 0, 2, 2, 2, 2)]
    right = fs[(5, 1, 2, 2, 2, 2)]
    ck(len(left) == len(right) == 3 and flow(rel(left, right), 3) == 1, "six")
    # Published nonpacking examples: a nested pair would give disjoint factors.
    for family, lo, inc in (
        (fs, (3, 1, 2, 2, 0, 0), (1, 3, 0, 0, 2, 2)),
        (allfib(6, list(itertools.product(range(3), range(3, 6)))),
         (2, 0, 1, 1, 2, 0), (1, 2, 0, 2, 0, 1)),
    ):
        hi = tuple(x + y for x, y in zip(lo, inc))
        ck(family[lo] and family[inc] and family[hi], "oldfibers")
        ck(all((g & h) != 0 for g in family[lo] for h in family[inc]), "oldpacking")
        ck(flow(rel(family[lo], family[hi]), len(family[hi])) == 0, "oldtransport")
    ck(totals == [180, 32], "singlecoverage")
    return tuple(totals)


def fall(n, h):
    return math.prod(range(n - h + 1, n + 1))


def den(l, h, diag):
    if diag:
        return math.prod(l - 1 - 2 * i for i in range(h))
    return fall(l, h)


def test_deplete():
    count = 0
    for m in range(1, 73):
        for h in range(m + 1):
            v = fall(m, h)
            ck(v * math.factorial(m - h) == math.factorial(m), "fall")
            # Exact top-h geometric-mean comparison; e bound itself is analytic.
            ck(v ** m >= math.factorial(m) ** h, "geomean")
            # Stronger rational finite certificates m/e > m/(11/4) since e < 11/4.
            ck(11 ** h * v >= (4 * m) ** h, "rational")
            for diag in (False, True):
                l = 2 * m if diag else m
                d = den(l, h, diag)
                whole = math.prod(range(1, l, 2)) if diag else math.factorial(l)
                free = math.prod(range(1, l - 2 * h, 2)) if diag else math.factorial(l - h)
                ck(d * free == whole and 6 ** h * d >= l ** h, "prescribed")
                if diag:
                    ck(d >= v, "diagfall")
                count += 1
    return count


def pooldata(types, edges):
    n = len(types)
    k = 1 + max(types)
    ds = [[0] * k for _ in range(n)]
    for x, y in edges:
        ds[x][types[y]] += 1
        ds[y][types[x]] += 1
    l = [[sum(ds[x][j] for x in range(n) if types[x] == i) for j in range(k)] for i in range(k)]
    return ds, l


def outcomes(types, ds, l):
    # Enumerate labelled stubs, but project each outcome to a multiset of vertex pairs.
    pools = []
    for i in range(len(l)):
        for j in range(i, len(l)):
            left = [x for x, t in enumerate(types) if t == i for _ in range(ds[x][j])]
            right = [y for y, t in enumerate(types) if t == j for _ in range(ds[y][i])]
            if i == j:
                pp = [[(left[u], left[v]) for u, v in g] for g in matching(tuple(range(len(left))))]
            else:
                pp = [list(zip(left, p)) for p in itertools.permutations(right)]
            pools.append(pp)
    return itertools.product(*pools)


def measured(types, ds, l):
    freq = collections.Counter()
    ns = len(types)
    total = simple = near = near_simple = paths_short = 0
    multiplicity = collections.Counter()
    for pools in outcomes(types, ds, l):
        adj = [[] for _ in types]
        edges = [tuple(sorted(e)) for e in itertools.chain.from_iterable(pools)]
        is_simple = len(edges) == len(set(edges)) and all(x != y for x, y in edges)
        if is_simple:
            multiplicity[tuple(sorted(edges))] += 1
        simple += is_simple
        for x, y in edges:
            adj[x].append(y)
            adj[y].append(x)
        close = 0
        for x in range(ns):
            nbr = set(adj[x])
            seen = nbr | {y for z in nbr for y in adj[z]}
            close += len(seen - {x})
        near += close
        near_simple += close * is_simple
        def walk(p):
            if len(p) > 1:
                freq[tuple(types[x] for x in p)] += 1
            if len(p) < 5:
                for y in adj[p[-1]]:
                    if y not in p:
                        walk(p + [y])
        for x in range(ns):
            walk([x])
        total += 1
    nordered = ns * (ns - 1)
    cm = Q(near, total * nordered)
    cond = Q(near_simple, simple * nordered) if simple else Q(0)
    paths_short = sum(v for w, v in freq.items() if 2 <= len(w) <= 3)
    ck(cm <= Q(paths_short, total * nordered) and cond * Q(simple, total) <= cm, "rootpair")
    aut = math.prod(math.factorial(d) for dv in ds for d in dv)
    ck(set(multiplicity.values()) == {aut}, "uniformsimple")
    return freq, total, simple


def specification(p, types, ds, l):
    w = [types[x] for x in p]
    hs = collections.Counter(tuple(sorted((i, j))) for i, j in zip(w, w[1:]))
    d = 1
    for (i, j), h in hs.items():
        if h > (l[i][j] // 2 if i == j else l[i][j]):
            return Q(0)
        d *= den(l[i][j], h, i == j)
    num = 1
    for h, x in enumerate(p):
        need = collections.Counter()
        if h:
            need[w[h - 1]] += 1
        if h + 1 < len(p):
            need[w[h + 1]] += 1
        for col, amt in need.items():
            if ds[x][col] < amt:
                return Q(0)
            num *= fall(ds[x][col], amt)
    return Q(num, d)


def bound(w, types, ds, l, c):
    t = len(w) - 1
    ls = [l[i][j] for i, j in zip(w, w[1:])]
    if not all(ls):
        return Q(0), Q(0)
    fac = []
    for h in range(1, t):
        i, j, k = w[h - 1:h + 2]
        f = sum(ds[x][i] * (ds[x][k] - (i == k)) for x, col in enumerate(types) if col == j)
        ck(0 <= f and f * f <= c * c * ls[h - 1] * ls[h], "cs")
        alt = sum(1 for x, col in enumerate(types) if col == j for u in range(ds[x][i])
                  for v in range(ds[x][k]) if (i, u) != (k, v))
        ck(f == alt, "distinctstubs")
        fac.append(f)
    val = Q(6 ** t * ls[0] * ls[-1] * math.prod(fac), math.prod(ls))
    # Compute squared endpoint expression independently by unreduced factor multiplication.
    raw = Q((6 ** t * ls[0] * ls[-1]) ** 2, math.prod(ls) ** 2)
    for a, b in zip(ls, ls[1:]):
        raw *= c * c * a * b
    end = (6 ** t * c ** (t - 1)) ** 2 * ls[0] * ls[-1]
    ck(raw == end and val * val <= end, "telescope")
    ck(val * math.prod(ls) == 6 ** t * ls[0] * ls[-1] * math.prod(fac), "wordbound")
    return val, raw


def test_paths():
    data = [
        ((0, 0, 0, 1, 1), ((0, 1), (1, 2), (0, 3), (0, 4), (1, 4), (2, 3), (3, 4))),
        ((0, 0, 1, 1, 2, 2), ((0, 2), (1, 2), (0, 3), (2, 4), (3, 5), (0, 1), (4, 5))),
    ]
    summary = []
    for types, edges in data:
        ds, l = pooldata(types, edges)
        k = len(l)
        ck(sum(map(sum, l)) == 2 * len(edges), "pooltotal")
        c = max(Q(sum(ds[x][j] ** 2 for x, z in enumerate(types) if z == i), l[i][j])
                for i in range(k) for j in range(k) if l[i][j])
        freq, total, simple = measured(types, ds, l)
        ck(0 < simple < total, "simple")
        actual = collections.defaultdict(Q)
        for t in range(1, 5):
            for p in itertools.permutations(range(len(types)), t + 1):
                actual[tuple(types[x] for x in p)] += specification(p, types, ds, l)
            for w in itertools.product(range(k), repeat=t + 1):
                val, end = bound(w, types, ds, l, c)
                ck(actual[w] == Q(freq[w], total) <= val, "firstmoment")
        ck(sum(v for w, v in freq.items() if len(w) == 2) <= total * 2 * len(edges), "loops")
        summary.append((total, simple, sum(freq.values())))
    return tuple(summary)


def test_core():
    for s in range(2, 17):
        ds = [2 ** (j + 1) for j in range(1, s + 1)]
        ws = [4 ** (s - j) for j in range(1, s + 1)]
        w = sum(ws)
        s1 = sum(x * y for x, y in zip(ws, ds))
        s2 = sum(x * y * y for x, y in zip(ws, ds))
        ck(3 * w == 4 ** s - 1, "W")
        ck(s1 == 2 * (4 ** s - 2 ** s), "S1")
        ck(s2 == 4 * s * 4 ** s, "S2")
        nu = Q(s2 - s1, s1)
        ps = [Q(x * y, s1) for x, y in zip(ws, ds)]
        ck(sum(ps) == 1 and sum(p * (d - 1) for p, d in zip(ps, ds)) == nu > 2 * s - 1, "sizebias")
        for j, p in enumerate(ps, 1):
            ck(p == Q(2 ** (s - j), 2 ** s - 1), "tail")
        for n in ((1 << (s * s + 100 * s)), (1 << (s * s + 100 * s)) + 9191):
            b = n // ((1 << (3 * s)) * w)
            m = b * w
            ck(n <= (2 << (3 * s)) * m and (1 << (3 * s)) * m <= n, "floor")
            ck(b * s2 * (1 << s) <= 4 * n, "vanish")
            r = 8 * s + 4
            ck((1 << (2 * r)) * (1 << s) < n, "collision")
            ck((1 << (r - 2)) * m >= (1 << (5 * s + 1)) * n, "contact")
            for x, d in zip(ws, ds):
                g = b * x
                # Difference residues: disjoint consecutive positive and negative ranges, no wrap/loop.
                ck(d % 2 == 0 and g > d and 0 < d // 2 < g - d // 2 < g, "cyclic")
    for g in range(5, 32):
        for d in range(4, g, 2):
            hood = {(v, (v + t) % g) for v in range(g) for t in range(-(d // 2), d // 2 + 1) if t}
            ck(len(hood) == g * d and all((y, x) in hood and x != y for x, y in hood), "residues")
    # Conditional no-contact law for uniformly sampled labels, including impossible avoidance.
    for n in range(2, 15):
        for m in range(1, n + 1):
            for h in range(1, n + 1):
                p = Q(math.comb(n - m, h), math.comb(n, h))
                ck(p == Q(math.comb(n - h, m), math.comb(n, m)) <= Q(n - m, n) ** h, "hypergeom")
    return 15


TESTS = {"flow": test_flow, "fib": test_fib, "deplete": test_deplete, "paths": test_paths, "core": test_core}

# Mutation manifest: replace exactly ONE expression in the executable prefix on a real temp-file copy.
# Only a normal, tagged mathematical rejection counts: not a syntax error, signal, crash or timeout.
MUT = [
    ("flow", "cap[0][i] = b", "cap[0][i] = a"),
    ("flow", "cap[i][1 + a + j] = a * b", "cap[i][1 + a + j] = 1"),
    ("flow", "cap[1 + a + j][t] = a", "cap[1 + a + j][t] = b"),
    ("flow", "Q(done, a * b)", "Q(done, a + b)"),
    ("flow", "done += delta", "done += 1"),
    ("flow", "nbr |= rows[i]", "nbr &= rows[i]"),
    ("flow", "Q(len(members(s, a)), a)", "Q(len(members(s, a)), b)"),
    ("flow", "Q(len(members(nbr, b)), b)", "Q(len(members(nbr, b)), a)"),
    ("flow", "max(loss, miss)", "min(loss, miss)"),
    ("flow", "return 1 - loss", "return 1 + loss"),
    ("fib", "if g & h == g", "if g & h == h"),
    ("fib", "1 << j for j, h", "1 << (j + 1) for j, h"),
    ("fib", "more[x] += 1", "more[x] += 0"),
    ("fib", "more[y] += 1", "more[y] += 0"),
    ("fib", "if not g & (1 << j)", "if g & (1 << j)"),
    ("fib", "if h & (1 << j)}", "if not h & (1 << j)}"),
    ("fib", "Q(m, max(len(left), len(right)))", "Q(m, min(len(left), len(right)))"),
    ("fib", "yield rest | {(x, xs[i])}", "yield rest | {(xs[i], x)}"),
    ("fib", "sum((0, 1) in g", "sum((0, 0) in g"),
    ("fib", "sum(p[0] == 0 for p in perm)", "sum(p[0] != 0 for p in perm)"),
    ("deplete", "range(n - h + 1, n + 1)", "range(n - h + 1, n)"),
    ("deplete", "l - 1 - 2 * i", "l + 1 - 2 * i"),
    ("deplete", "return fall(l, h)", "return fall(l + 1, h)"),
    ("deplete", "l = 2 * m if diag else m", "l = m + 1 if diag else m"),
    ("deplete", "l - 2 * h, 2", "l - h, 2"),
    ("deplete", "math.factorial(l - h)", "math.factorial(l - h + 1)"),
    ("paths", "ds[y][types[x]] += 1", "ds[y][types[x]] += 0"),
    ("paths", "simple += is_simple", "simple += 0"),
    ("paths", "adj[x].append(y)", "adj[x].append(x)"),
    ("paths", "if len(p) < 5:", "if len(p) < 4:"),
    ("paths", "if y not in p:", "if y != p[-1]:"),
    ("paths", "if len(p) > 1:", "if len(p) > 2:"),
    ("paths", "num *= fall(ds[x][col], amt)", "num *= ds[x][col] ** amt"),
    ("paths", "d *= den(l[i][j], h, i == j)", "d *= l[i][j] ** h"),
    ("paths", "num = 1", "num = 2"),
    ("paths", "ds[x][k] - (i == k)", "ds[x][k] + (i == k)"),
    ("paths", "val = Q(6 ** t", "val = Q(5 ** t"),
    ("paths", "raw *= c * c * a * b", "raw *= c * a * b"),
    ("paths", "c ** (t - 1)", "c ** t"),
    ("core", "2 ** (j + 1) for j", "2 ** j for j"),
    ("core", "4 ** (s - j) for j", "2 ** (s - j) for j"),
    ("core", "w = sum(ws)", "w = max(ws)"),
    ("core", "nu = Q(s2 - s1, s1)", "nu = Q(s2, s1)"),
    ("core", "Q(x * y, s1) for x", "Q(x, w) for x"),
    ("core", "b = n // ((1 << (3 * s)) * w)", "b = n // ((1 << s) * w)"),
    ("core", "m = b * w", "m = b"),
    ("core", "r = 8 * s + 4", "r = 3 * s"),
    ("core", "if t}", "if t >= 0}"),
    ("core", "math.comb(n - m, h), math.comb(n, h)", "math.comb(n, h), math.comb(n, h)"),
]


def mutate():
    src = Path(__file__).read_bytes()
    prefix, suffix = src.split(b"# Mutation manifest:", 1)
    with tempfile.TemporaryDirectory() as tmp:
        child = Path(tmp, "candidate.py")
        opts = ["-B", "-S"] + (["-O"] if not __debug__ else [])
        for i, (group, old, new) in enumerate(MUT, 1):
            old, new = old.encode("ascii"), new.encode("ascii")
            ck(prefix.count(old) == 1 and old != new, "locator" + str(i))
            altered = prefix.replace(old, new, 1) + b"# Mutation manifest:" + suffix
            ck(sum(a != b for a, b in zip(src.splitlines(), altered.splitlines())) == 1, "singleline")
            child.write_bytes(altered)
            ck(child.read_bytes() == altered, "readback")
            p = subprocess.run([sys.executable] + opts + [str(child), "--case", group],
                               capture_output=True, timeout=45, cwd=tmp)
            ck(p.returncode == 3 and not p.stderr and p.stdout.startswith(b"REJECT ")
               and p.stdout.endswith(b"\n"), "survivor_or_unclean_" + str(i))
    print("physical one-line mathematical mutants rejected:", len(MUT))


def main():
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    elif len(sys.argv) == 3 and sys.argv[1] == "--case":
        print(TESTS[sys.argv[2]]())
    elif len(sys.argv) == 1:
        raw = Path(__file__).read_bytes()
        ck(all(b < 128 for b in raw) and b"\r" not in raw and raw.endswith(b"\n"), "sourcebytes")
        ck(not raw.startswith(b"#!") and max(map(len, raw.splitlines())) <= 115, "sourceformat")
        tr = ast.parse(raw)
        ck(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tr)), "sourceast")
        ck(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tr)), "float")
        for name, test in TESTS.items():
            print(name, test())
        print("Finite exact checks only; no asymptotic theorem or priority certification.")
    else:
        raise Rejected("usage")


if __name__ == "__main__":
    try:
        main()
    except Rejected as err:
        print("REJECT", err)
        sys.exit(3)
