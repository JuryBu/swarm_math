"""Independent finite tests for the binary reflection-guitar recognition formula. Offline, stdlib."""
import ast
import collections
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile


class Discrepancy(Exception):
    pass


def same(a, b, why):
    if a != b:
        raise Discrepancy(why)


def maps(n):
    return itertools.product(range(n), repeat=n)


def comp(f, g):
    return tuple(f[x] for x in g)


def inv(f):
    same(sorted(f), list(range(len(f))), "bijection required for inverse")
    return tuple(f.index(i) for i in range(len(f)))


def word(*fs):
    g = tuple(range(len(fs[0])))
    for f in reversed(fs):
        g = comp(f, g)
    return g


def act(r, n, i):
    x = range(n)
    def move(a, b, c):
        if i == 0:
            return r[n*a+b]*n+c
        return a*n*n+r[n*b+c]
    return tuple(move(*v) for v in itertools.product(x, repeat=3))


def braid(r, n):
    p, q = act(r, n, 0), act(r, n, 1)
    return word(p, q, p) == word(q, p, q)


def actions(r, n):
    return (tuple(tuple(r[n*a+b]//n for b in range(n)) for a in range(n)),
            tuple(tuple(r[n*a+b] % n for a in range(n)) for b in range(n)))


def reflects(r, m):
    n = len(m)
    k = tuple(a*n+m[b] for a, b in itertools.product(range(n), repeat=2))
    return word(k, r, k, r) == word(r, k, r, k)


def brute(r, A):
    n = len(A)
    ans = []
    for m in maps(n):
        if all(all(r[i*n+m[j]] % n == A[j][i] for i in range(n)) for j in range(n)) and reflects(r, m):
            ans.append(m)
    return ans


def domains(d, A):
    return tuple(tuple(i for i, c in enumerate(d) if c == t) for t in A)


def colors(rel):
    if not rel:
        return ()
    if len({x for x, y in rel}) == len(rel) == len({y for x, y in rel}):
        return (dict(rel),)
    groups = collections.defaultdict(dict)
    for x, y in rel:
        rank1 = sum(1 for a, b in rel if a == x and b < y)
        rank2 = sum(1 for a, b in rel if b == y and a < x)
        groups[rank1, rank2][x] = y
    return tuple(groups.values())


def roots(E, edges):
    # Pick tree in breadth-first order, with directional transports stored only on its edges.
    n = len(E)
    adj = [[] for _ in E]
    for i, j, g in edges:
        adj[i].append((j, g))
        adj[j].append((i, {y: x for x, y in g.items()}))
    visited = set()
    total = 1
    for o in range(n):
        if o in visited:
            continue
        bfs = [o]
        visited.add(o)
        links = []
        for i in bfs:
            for j, g in adj[i]:
                if j not in visited:
                    links.append((i, j, g))
                    visited.add(j)
                    bfs.append(j)
        local = [(i, j, g) for i, j, g in edges if i in bfs]
        ok = 0
        for t in E[o]:
            value = {o: t}
            for i, j, g in links:
                v = g.get(value[i])
                if v not in E[j]:
                    break
                value[j] = v
            else:
                if all(g.get(value[i]) == value[j] for i, j, g in local):
                    ok += 1
        total *= ok
    return total


def graph(r, A):
    n = len(A)
    X = range(n)
    s, d = actions(r, n)
    parts = []
    for B in domains(d, A):
        bins = collections.defaultdict(list)
        for t in B:
            profile = tuple(s[s[a][t]] for a in X)
            bins[profile].append(t)
        parts.append(tuple(bins.items()))
    ans = 0
    for selection in itertools.product(*parts):
        E = tuple(v for p, v in selection)
        bundles = []
        for a, b in itertools.product(X, repeat=2):
            p, u = divmod(r[n*a+b], n)
            w = A[b][a]
            z = A[u][p]
            edges1 = [(x, y) for x in E[b] for y in E[z] if y == A[w][s[a][x]]]
            edges2 = [(x, y) for x in E[u] for y in E[w] if s[p][x] == selection[b][0][a][y]]
            bundles.append([(b, z, g) for g in colors(edges1)])
            bundles.append([(u, w, g) for g in colors(edges2)])
        # A loop color with no diagonal pair has zero root count; prune such summands.
        bundles = [[(i, j, g) for i, j, g in B if i != j or any(x == y for x, y in g.items())] for B in bundles]
        for packed in itertools.product(*bundles):
            ans += roots(E, packed)
    return ans


def invol(r, A):
    n = len(A)
    s, d = actions(r, n)
    D = domains(d, A)
    edges = []
    for a, b in itertools.product(range(n), repeat=2):
        p, u = divmod(r[n*a+b], n)
        w, z = A[b][a], A[u][p]
        g = comp(A[w], inv(d[w]))
        for x in D[b]:
            same(d[w][s[a][x]], x, "second involution coordinate")
        edges.append((b, z, {x: g[x] for x in D[b] if g[x] in D[z]}))
    return roots(D, edges)


def elim(r, A, order=None):
    n = len(A)
    s, d = actions(r, n)
    D = domains(d, A)
    factors = []
    def put(scope, predicate):
        keys = tuple(sorted(set(scope)))
        table = {}
        for vals in itertools.product(*(D[i] for i in keys)):
            m = dict(zip(keys, vals))
            table[vals] = int(predicate(m))
        factors.append((keys, table))
    for i in range(n):
        put((i,), lambda m: 1)
    for a, b in itertools.product(range(n), repeat=2):
        p, u = divmod(r[n*a+b], n)
        w, z = A[b][a], A[u][p]
        put((z, b), lambda m: m[z] == A[w][s[a][m[b]]])
        put((u, b, w), lambda m: s[p][m[u]] == s[s[a][m[b]]][m[w]])
    for i in range(n) if order is None else order:
        pack = [(k, t) for k, t in factors if i in k]
        factors = [(k, t) for k, t in factors if i not in k]
        rem = tuple(sorted(set().union(*(set(k) for k, t in pack)) - {i}))
        tab = {}
        for vals in itertools.product(*(D[j] for j in rem)):
            m = dict(zip(rem, vals))
            subtotal = 0
            for x in D[i]:
                m[i] = x
                subtotal += math.prod(t[tuple(m[j] for j in k)] for k, t in pack)
            tab[vals] = subtotal
        factors.append((rem, tab))
    return math.prod(t[()] for k, t in factors)


def agree(r, A, known=None):
    n = len(A)
    lifts = brute(r, A)
    count = len(lifts)
    if known is not None:
        same(count, known, "explicit multiplicity")
    same(graph(r, A), count, "profile, matching and transport")
    same(elim(r, A), count, "bucket elimination")
    same(elim(r, A, reversed(range(n))), count, "reverse elimination")
    if comp(r, r) == tuple(range(n*n)):
        same(invol(r, A), count, "involutive transport")
    return lifts


def colmap(A):
    n = len(A)
    return tuple(n*A[b][a]+b for a, b in itertools.product(range(n), repeat=2))


def guitar(r, k):
    n = len(k)
    d = actions(r, n)[1]
    return colmap(tuple(d[t] for t in k))


def twisted(r, k):
    f = guitar(r, k)
    return word(f, r, inv(f))


def compatible(r, k, h):
    n = len(k)
    d = actions(r, n)[1]
    f = guitar(r, k)
    rr = twisted(r, k)
    same(reflects(r, k), True, "first reflection")
    same(reflects(rr, h), True, "second reflection")
    same(braid(r, n) and braid(rr, n), True, "input and twisted braid")
    dp = tuple(comp(d[b], inv(d[k[b]])) for b in range(n))
    same(dp, actions(rr, n)[1], "twisted right action")
    C = tuple(word(d[h[b]], inv(d[k[h[b]]]), d[k[b]]) for b in range(n))
    swap = tuple(word(d[h[b]], inv(d[h[k[b]]]), d[k[b]]) for b in range(n))
    actual = comp(guitar(rr, h), f)
    same(colmap(C), actual, "binary composition order")
    same(twisted(rr, h), word(actual, r, inv(actual)), "two conjugations")
    return C, swap


def examples():
    r = (0, 3, 6, 1, 8, 5, 2, 7, 4)
    I, S = (0, 1, 2), (0, 2, 1)
    C, bad = compatible(r, (0, 1, 1), (0, 0, 1))
    same(C, (I, S, S), "example 1 columns")
    same(bad, (I, S, I), "example 1 swapped")
    same(agree(r, C, 4), [(0, 1, 1), (0, 1, 2), (0, 2, 1), (0, 2, 2)], "example 1 list")
    agree(r, bad, 0)
    r = (0, 3, 7, 1, 4, 6, 5, 2, 8)
    k = (2, 2, 2)
    rr = twisted(r, k)
    same(braid(r, 3) and reflects(r, k) and braid(rr, 3), True, "example 2 input")
    same(rr, (4, 1, 6, 3, 0, 7, 2, 5, 8), "example 2 conjugate")
    S = (1, 0, 2)
    B = (S, S, S)
    same(colmap(B), inv(guitar(r, k)), "reverse binary columns")
    same(actions(rr, 3)[1], (S, S, I), "example 2 reverse domains")
    same(rr[8], 8, "loop index")
    same([B[2][actions(rr, 3)[0][2][t]] for t in (0, 1)], [1, 0], "loop swap")
    agree(rr, B, 0)
    r = (0, 4, 8, 13, 1, 5, 9, 12, 2, 6, 15, 11, 7, 3, 14, 10)
    C, bad = compatible(r, (0, 1, 2, 2), (3, 3, 2, 2))
    S, T = (1, 0, 2, 3), (0, 1, 3, 2)
    same(C, (S, S, T, T), "example 3 columns")
    same(actions(r, 4)[1], ((0, 1, 2, 3),)*2+(T, comp(S, T)), "example 3 source image")
    agree(r, C, 0)
    agree(r, bad, 2)


def perm_family():
    tested = 0
    for n in range(4):
        X = range(n)
        identity = tuple(X)
        for s, d in itertools.product(itertools.permutations(X), repeat=2):
            if comp(s, d) != comp(d, s):
                continue
            r = tuple(n*s[b]+d[a] for a, b in itertools.product(X, repeat=2))
            compatible(r, identity, identity)
            rr = twisted(r, identity)
            same(braid(r, n), True, "permutation braid")
            same(rr, tuple(n*d[s[b]]+a for a, b in itertools.product(X, repeat=2)), "permutation twist")
            same(reflects(r, identity), True, "identity reflection")
            gs = {guitar(r, k) for k in maps(n) if reflects(r, k)}
            hs = {guitar(rr, h) for h in maps(n) if reflects(rr, h)}
            same(gs, {colmap((d,)*n)}, "original guitar image")
            same(hs, {tuple(range(n*n))}, "second guitar image")
            f = next(iter(gs))
            same({comp(h, f) for h in hs}, gs, "family composite")
            same(inv(f) in hs, d == identity, "reverse arrow iff")
            same(inv(f) in gs, comp(d, d) == identity, "same-base inverse iff")
            tested += 1
    return tested


def ancillary():
    # A genuine noncommuting twist, not a test on unrelated permutations.
    n = 3
    X = range(n)
    p, l = (1, 2, 0), (1, 0, 2)
    r = tuple(n*b+a for a, b in itertools.product(X, repeat=2))
    F = tuple(n*p[a]+b for a, b in itertools.product(X, repeat=2))
    R = word(F, r, inv(F))
    f, g = act(F, n, 0), act(F, n, 1)
    U = tuple(n*n*p[p[l[a]]]+n*p[l[b]]+l[c] for a, b, c in itertools.product(X, repeat=3))
    psi, phi = comp(inv(f), U), comp(inv(g), U)
    def laws(base, A, B, P, Q):
        x, y = act(base, n, 0), act(base, n, 1)
        return (comp(A, P) == comp(B, Q), comp(P, x) == comp(x, P), comp(Q, y) == comp(y, Q))
    same(laws(r, f, g, psi, phi), (True, True, True), "forward ancillary")
    yes = word(f, inv(psi), inv(f))
    no = word(inv(f), inv(psi), f)
    def induced(P):
        return word(g, inv(f), P)
    same(laws(R, inv(f), inv(g), yes, induced(yes)), (True, True, True), "correct inverse ancillary")
    same(laws(R, inv(f), inv(g), no, induced(no))[1], False, "printed inverse fails dt2")
    same(word(inv(f), yes, f, psi), tuple(range(n**3)), "inverse is right cancellation")


def stress():
    squares = list(itertools.product(range(3), repeat=2))
    for mask in range(1 << len(squares)):
        rel = {e for i, e in enumerate(squares) if mask >> i & 1}
        matches = colors(sorted(rel))
        out = [e for g in matches for e in g.items()]
        same(len(out), len(rel), "no edge lost or doubled in coloring")
        same(set(out), rel, "color cover")
        same(all(len(set(g.values())) == len(g) for g in matches), True, "colors are injective")
    I, S = {0: 0, 1: 1}, {0: 1, 1: 0}
    T = ((0, 1),)*3
    same(roots(T, []), 8, "three isolated vertices")
    same(roots(T, [(1, 0, {1: 0}), (1, 2, S)]), 1, "reversed partial tree")
    same(roots(T, [(1, 0, I), (0, 1, S)]), 0, "contradictory reverse edges")
    same(roots(T, [(1, 0, I), (1, 0, S)]), 0, "parallel edges")
    same(roots(T, [(0, 1, I), (1, 2, I), (2, 0, S)]), 0, "cycle holonomy")
    same(roots(T, [(2, 2, {0: 0})]), 4, "partial loop and isolated vertices")
    same(roots(((0,), (1,)), [(0, 1, I)]), 0, "tree leaves target domain")
    same(roots(((0,), (1,)), [(0, 1, {})]), 0, "undefined tree path")
    agree((), (), 1)
    n = 2
    X = range(n)
    Ps = tuple(itertools.permutations(X))
    count = [0, 0, 0]
    for flat in itertools.product(X, repeat=4):
        for d in itertools.product(Ps, repeat=n):
            r = tuple(n*flat[n*a+b]+d[b][a] for a, b in itertools.product(X, repeat=2))
            if not braid(r, n):
                continue
            count[0] += 1
            if comp(r, r) == (0, 1, 2, 3):
                count[1] += 1
            for A in itertools.product(Ps, repeat=n):
                agree(r, A)
                count[2] += 1
    r = tuple(3*((2*a-b) % 3)+a for a, b in itertools.product(range(3), repeat=2))
    same(braid(r, 3), True, "left dihedral rack")
    agree(r, ((0, 1, 2),)*3)
    r = tuple(3*b+(2*b-a) % 3 for a, b in itertools.product(range(3), repeat=2))
    d = actions(r, 3)[1]
    for A in itertools.product(d, repeat=3):
        agree(r, A)
    left = (0, 0, 0, 0, 0, 0, 0, 1, 2)
    r = tuple(3*left[3*a+b]+a for a, b in itertools.product(range(3), repeat=2))
    same(braid(r, 3), True, "degenerate shelf")
    agree(r, ((0, 1, 2),)*3)
    return tuple(count)


def baseline():
    examples()
    ancillary()
    return perm_family(), stress()


# Controlled changes to executable source, not to expected answers.
CHANGES = (
    ("for f in reversed(fs):", "for f in fs:"),
    ("return word(k, r, k, r) == word(r, k, r, k)", "return word(k, r) == word(r, k)"),
    ("if c == t) for t in A", "if c != t) for t in A"),
    ("if a == x and b < y", "if False"),
    ("if b == y and a < x", "if False"),
    ("return (dict(rel),)", "return (dict(rel), dict(rel))"),
    ("{y: x for x, y in g.items()}", "dict(g)"),
    ("if v not in E[j]:", "if v is None:"),
    ("if all(g.get(value[i]) == value[j] for i, j, g in local):", "if True:"),
    ("total *= ok", "total += ok"),
    ("for t in E[o]:", "for t in E[o][:1]:"),
    ("profile = tuple(s[s[a][t]] for a in X)", "profile = tuple(s[a] for a in X)"),
    ("y == A[w][s[a][x]]", "y == s[a][x]"),
    ("s[p][x] == selection[b][0][a][y]", "x == selection[b][0][a][y]"),
    ("bundles.append([(u, w, g) for g in colors(edges2)])", "pass"),
    ("bundles.append([(b, z, g) for g in colors(edges1)])", "pass"),
    ("ans += roots(E, packed)", "ans += int(bool(roots(E, packed)))"),
    ("g = comp(A[w], inv(d[w]))", "g = A[w]"),
    ("put((z, b), lambda m: m[z] == A[w][s[a][m[b]]])", "put((z, b), lambda m: m[z] == m[b])"),
    ("s[p][m[u]] == s[s[a][m[b]]][m[w]]", "m[u] == m[w]"),
    ("subtotal += math.prod(", "subtotal = math.prod("),
    ("tab[vals] = subtotal", "tab[vals] = int(bool(subtotal))"),
    ("return math.prod(t[()] for k, t in factors)", "return sum(t[()] for k, t in factors)"),
    ("n*A[b][a]+b", "n*A[b][a]+a"),
    ("return word(f, r, inv(f))", "return word(inv(f), r, f)"),
    ("comp(d[b], inv(d[k[b]]))", "comp(d[b], d[k[b]])"),
    ("C = tuple(word(d[h[b]], inv(d[k[h[b]]]),", "C = tuple(word(d[h[b]], inv(d[h[k[b]]]),"),
    ("swap = tuple(word(d[h[b]], inv(d[h[k[b]]]),", "swap = tuple(word(d[h[b]], inv(d[k[h[b]]]),"),
    ("yes = word(f, inv(psi), inv(f))", "yes = word(inv(f), inv(psi), f)"),
    ("no = word(inv(f), inv(psi), f)", "no = word(f, inv(psi), inv(f))"),
    ("return word(g, inv(f), P)", "return word(inv(g), f, P)"),
    ("return tuple(f.index(i) for i in range(len(f)))", "return tuple(f)"),
)


def mutate():
    source = pathlib.Path(__file__).read_text(encoding="ascii")
    head, tail = source.split("# Controlled changes", 1)
    flags = [str(sys.flags.dont_write_bytecode), str(sys.flags.no_site), str(sys.flags.optimize)]
    cmd = [sys.executable] + (["-B"] if sys.dont_write_bytecode else []) + (["-S"] if sys.flags.no_site else [])
    cmd += ["-O"] * sys.flags.optimize
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, "variant.py")
        for idx, (old, new) in enumerate(CHANGES, 1):
            same(head.count(old), 1, "mutation site %d" % idx)
            variant = head.replace(old, new) + "# Controlled changes" + tail
            pathlib.Path(path).write_bytes(variant.encode("ascii"))
            child = subprocess.run(cmd + [path, "--variant"] + flags, capture_output=True, timeout=30)
            same(child.returncode, 42, "variant %d survived or infrastructure failure: %r" % (idx, child.stderr))
            same(child.stderr, b"", "variant stderr %d" % idx)
            same(child.stdout.startswith(b"MATHEMATICAL MISMATCH: "), True, "variant not killed mathematically")
    print("Physical source mutations rejected:", len(CHANGES))


def main():
    for io in (sys.stdout, sys.stderr):
        io.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:2] == ["--variant"]:
        flags = [str(sys.flags.dont_write_bytecode), str(sys.flags.no_site), str(sys.flags.optimize)]
        if sys.argv[2:] != flags:
            sys.exit(90)
        try:
            baseline()
        except Discrepancy as error:
            print("MATHEMATICAL MISMATCH:", str(error))
            sys.exit(42)
        return
    source = pathlib.Path(__file__).read_bytes()
    text = source.decode("ascii")
    same(b"\r" not in source and source.endswith(b"\n") and not source.startswith(b"#!"), True, "source format")
    same(max(map(len, text.splitlines())) <= 115, True, "line width")
    for node in ast.walk(ast.parse(text)):
        same(isinstance(node, (ast.Assert, ast.Div)), False, "forbidden node")
        if isinstance(node, ast.Constant):
            same(type(node.value) in (str, bytes, int, bool, type(None)), True, "nonintegral literal")
    family, census = baseline()
    print("Examples 1-3: 4 vs 0, reverse 0, 0 vs 2. Forward/inverse twist tested on 27 triples.")
    print("Commuting permutation pairs (sizes 0 through 3):", family)
    print("Size two RND census: braided=%d involutive=%d prescribed-column tests=%d" % census)
    print("Color partitions: 512 relations; isolated/reversed/loop/parallel/undefined/cycle tests passed.")
    print("Left dihedral shelf and 27 right dihedral column families checked against full enumeration.")
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    else:
        same(sys.argv[1:], [], "unknown arguments")


if __name__ == "__main__":
    main()
