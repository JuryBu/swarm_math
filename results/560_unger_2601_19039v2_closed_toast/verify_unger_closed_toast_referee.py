"""Finite diagnostics, not a proof of topological complexity or of an infinite enumeration."""
import ast
from collections import Counter
from collections import defaultdict
from itertools import count, islice, product
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
Z = frozenset
BLANK = -1


class Fail(Exception):
    pass


def check(condition, name):
    if not condition:
        raise Fail(name)


def union(parts):
    return Z().union(*parts)


class Grid:
    """An orbit index followed by coordinates in a finite product of cyclic groups."""

    def __init__(self, dims, copies=1):
        self.dims = dims
        points = list(product(*(range(m) for m in dims)))
        self.X = Z((k,) + u for k in range(copies) for u in points)
        self.inf = 1 + sum(dims)
        self.N = {}
        for v in self.X:
            ns = set()
            for i, m in enumerate(dims, 1):
                for delta in (-1, 1):
                    w = v[:i] + ((v[i] + delta) % m,) + v[i + 1:]
                    if w != v:
                        ns.add(w)
            self.N[v] = Z(ns)
        self.rings = {}

    def metric(self, u, v):
        if u[0] != v[0]:
            return self.inf
        diffs = [abs(x - y) for x, y in zip(u[1:], v[1:])]
        return sum(min(d, m - d) for d, m in zip(diffs, self.dims))  # m01

    def balls(self, r):
        if r not in self.rings:
            b = {x: Z({x}) for x in self.X}
            for unused in range(r):  # m02
                b = {x: t | union(self.N[y] for y in t) for x, t in b.items()}
            self.rings[r] = b
        return self.rings[r]

    def add(self, u, g):
        return u[:1] + tuple((a + b) % m for a, b, m in zip(u[1:], g, self.dims))  # m03

    def offset(self, u, v):
        return tuple((y - x) % m for x, y, m in zip(u[1:], v[1:], self.dims))  # m04


def near(G, A, r):
    return union(G.balls(r)[x] for x in A)  # m05


def bd(G, A):
    return Z(x for x in A if G.N[x] - A)  # m06


def pieces(G, A, q):
    todo = set(A)
    result = []
    while todo:
        front = {min(todo)}
        reached = set(front)
        while front:
            front = (near(G, front, q) & A) - reached  # m07
            reached.update(front)
        todo.difference_update(reached)
        result.append(Z(reached))
    return tuple(result)


def diameter(G, A):
    return max((G.metric(x, y) for x in A for y in A), default=0)  # m08


def apart(G, A, B, q):
    return not (near(G, A, q - 1) & B)  # m09


def toast(G, layers, q, bounds):
    if union(layers) != G.X or len(bounds) != len(layers):  # m10
        return False
    for j, T in enumerate(layers):
        if any(diameter(G, C) > bounds[j] for C in pieces(G, T, q)):  # m11
            return False
        if any(not apart(G, A, bd(G, T), q) for A in layers[:j]):  # m12
            return False
    return True


def shape(G, C):
    r = min(C, key=lambda v: v[1:])  # m13
    return r, tuple(sorted(G.offset(r, x) for x in C))  # m14


def read_table(G, root, F, oldmaps, q):
    sites = Z(G.add(root, f) for f in F)
    W = sorted(G.offset(root, x) for x in near(G, sites, q))  # m15
    return tuple((i, g, row.get(G.add(root, g), BLANK)) for i, row in enumerate(oldmaps) for g in W)  # m16


def prerequisites(table):
    return Z(t for i, g, t in table if t != BLANK)  # m17


def tile(G, roots, F):
    return Z(G.add(r, f) for r in roots for f in F)  # m18


def refine(G, layers, q):
    maps, blocks, info, deps = [], {}, {}, {}
    for n, T in enumerate(layers):
        bins = defaultdict(set)
        for C in pieces(G, T, q):
            r, F = shape(G, C)
            tab = read_table(G, r, F, maps, q)
            split = (r[0] % 2, r[1] // 10)  # Example disjoint closed partition in the discrete topology.
            bins[(F, tab, split)].add(r)
        row = {}
        for (F, tab, split), roots in bins.items():
            t = len(info)
            info[t] = (n, F, tab, Z(roots))
            deps[t] = prerequisites(tab)
            L = tile(G, roots, F)
            check(not (L & set(row)), "closed root blocks overlap")
            row.update(dict.fromkeys(L, t))
            blocks[t] = L
        check(Z(row) == T, "old partition lost vertices")
        maps.append(row)
    return blocks, info, deps


def closure(target, deps):
    result = set()
    stack = list(deps[target])  # m19
    while stack:
        v = stack.pop()
        if v not in result:
            result.add(v)
            stack.extend(deps[v])  # m20
    return result


def reorder(wishes, info, deps):
    done = set()
    for v in wishes:
        batch = (closure(v, deps) | {v}) - done  # m21
        yield from sorted(batch, key=lambda t: (info[t][0], t))  # m22
        done.update(batch)


def collar(G, C, D, r):
    band = near(G, C, r)
    return not (band & D) or band <= D  # m23


def maximal(family):
    return {C for C in family if not any(C < D for D in family)}  # m24


def lift(G, layers):
    acc = []
    ambiguous_power = False
    for j, T in enumerate(layers):
        ordinary = pieces(G, T, 1)  # m25
        power = pieces(G, T, 2)
        ambiguous_power |= len(power) < len(ordinary)
        for A in acc:
            for E in ordinary:
                check(collar(G, A, E, 1), "ordinary one-collar")
        acc.extend(ordinary)
        M = maximal(set(acc))
        U = union(layers[:j + 1])
        check(M == set(pieces(G, U, 1)), "prefix path component lifting")
    return ambiguous_power, maximal(set(acc))


def cycle_pts(G, coords):
    return Z(x for x in G.X if x[1] in coords)


def unit():
    G = Grid((7,))
    one = lambda *ks: cycle_pts(G, ks)
    check(G.metric((0, 0), (0, 6)) == 1, "cyclic metric wrap")
    check(G.balls(2)[(0, 0)] == one(0, 1, 2, 5, 6), "word ball exact")
    check(G.add((0, 6), (2,)) == (0, 1), "left action wrap")
    check(G.offset((0, 6), (0, 1)) == (2,), "root coordinates")
    check(near(G, one(1, 4), 1) == one(0, 1, 2, 3, 4, 5), "multiple-site neighborhood")
    check(bd(G, one(0, 1, 2)) == one(0, 2), "inner versus outer boundary")
    check(set(pieces(G, one(0, 2, 5), 1)) == {one(0), one(2), one(5)}, "ordinary components")
    check(set(pieces(G, one(0, 2, 5), 2)) == {one(0, 2, 5)}, "power chaining")
    check(diameter(G, one(0, 2, 5)) == 3, "ambient diameter")
    check(apart(G, one(2), one(4), 2) and not apart(G, one(2), one(3), 2), "scale equality")
    check(not toast(G, [one(1)], 2, [0]), "incomplete cover")
    check(toast(G, [G.X], 2, [3]) and not toast(G, [G.X], 2, [2]), "bound tight")
    check(not toast(G, [one(1), one(1), G.X], 1, [0, 0, 3]), "old times strictly tested")
    check(toast(G, [one(0), one(1), G.X], 1, [0, 0, 3]), "printed endpoint")
    colors = [one(0, 2, 4), one(1, 3, 5), one(6)]
    check(toast(G, colors, 1, [0, 0, 0]), "proper colors cover without an absorbing layer")
    check(not toast(G, colors, 2, [3, 3, 3]), "same colors have no positive collar")
    check(not (near(G, one(0), 1) & one(2)) and near(G, one(0), 2) & one(2), "exact gap two")
    r, F = shape(G, one(2, 4))
    check(r == (0, 2) and F == ((0,), (2,)), "minimum root and full shape")
    row = {(0, 5): 9, (0, 6): 11}
    tab = read_table(G, r, F, [row], 1)
    ref = tuple((0, (k,), {3: 9}.get(k, BLANK)) for k in [0, 1, 2, 3, 6])
    check(tab == ref, "complete lower layer vector including blanks")
    check(prerequisites(tab) == {9}, "only nonblank dependencies")
    check(tile(G, one(0, 3), ((0,), (2,))) == one(0, 2, 3, 5), "whole translates")
    deps = {0: set(), 1: {0}, 2: {1}, 3: {0, 2}, 4: set()}
    check(closure(3, deps) == {0, 1, 2}, "transitive closure depth three")
    info = {k: (n,) for k, n in enumerate([0, 1, 2, 3, 0])}
    check(list(reorder([2, 4, 1, 3, 0], info, deps)) == [0, 1, 2, 4, 3], "omega batches, no duplicates")
    check(collar(G, one(1), one(4), 1) and collar(G, one(1), one(0, 1, 2), 1), "far or enclosed")
    check(not collar(G, one(1), one(1, 2), 1), "partial collar fails")
    check(maximal([one(1), one(1, 2), one(4)]) == {one(1, 2), one(4)}, "maximal sets")
    gap, whole = lift(G, [one(0, 2), G.X])
    check(gap and whole == {G.X}, "ordinary not power at prefix")
    return G


def infinite_prefix():
    # Countably many finite chains 4k -> 4k+1 -> 4k+2, with an isolated rank-zero node 4k+3.
    class Grades:
        def __getitem__(self, t):
            return (0 if t % 4 == 3 else t % 4,)

    class Direct:
        def __getitem__(self, t):
            return {t - 1} if t % 4 in (1, 2) else set()

    wants = (4 * k + j for k in count() for j in [2, 3, 0, 1])
    stream = reorder(wants, Grades(), Direct())
    check(list(islice(stream, 4097)) == list(range(4097)), "lazy infinite DAG, finite waiting")


def exhaustive():
    G = Grid((5,))
    subs = [cycle_pts(G, [i for i in range(5) if s & (1 << i)]) for s in range(32)]
    good = 0
    for j, B in enumerate(subs):
        D = [i for i in range(5) if j >> i & 1 and any(not (j >> ((i + h) % 5) & 1) for h in (-1, 1))]
        for q in (1, 2, 3):
            blocked = {i for i in range(5) if any(min((i - v) % 5, (v - i) % 5) < q for v in D)}
            for i, A in enumerate(subs):
                expected = not any(i >> v & 1 for v in blocked)
                check(expected == apart(G, A, bd(G, B), q), "exhaustive cyclic boundary distances")
                good += int(expected)
            cc = pieces(G, B, q)
            for mask in range(1 << len(cc)):
                L = union(C for i, C in enumerate(cc) if mask >> i & 1)
                check(bd(G, L) == bd(G, B) & L, "whole-piece boundary identity")
    return good


def fixture(dims, copies, cylinder):
    G = Grid(dims, copies)
    if cylinder:
        A = cycle_pts(G, [4, 6, 10, 16, 24, 26])
        B = cycle_pts(G, list(range(2, 9)) + list(range(22, 29)))
        C = cycle_pts(G, list(range(13)) + list(range(20, 31)))
        layers = [A, B, C, G.X]
    else:
        A = Z([(0, 2, 2), (0, 4, 2)])
        B = near(G, A, 2)
        layers = [Z(), A, B, G.X]
    q = 2
    bounds = [max((diameter(G, C) for C in pieces(G, T, q)), default=0) for T in layers]
    check(toast(G, layers, q, bounds), "input is toast")
    blocks, info, deps = refine(G, layers, q)
    for t, (n, F, table, roots) in info.items():
        obs = {u for u in blocks if info[u][0] < n and near(G, blocks[u], q) & blocks[t]}
        check(deps[t] == obs, "independent geometric dependency oracle")
        for r in roots:
            for i, offset, label in table:
                v = G.add(r, offset)
                matches = [a for a, L in blocks.items() if info[a][0] == i and v in L]
                check(matches == ([] if label == BLANK else [label]), "pointwise type oracle")
    wish = sorted(info, key=lambda t: (info[t][0] != 1, -info[t][0], t))
    order = list(reorder(wish, info, deps))
    check(sorted(order) == sorted(info), "type enumeration")
    new = [blocks[t] for t in order]
    check(toast(G, new, q, [bounds[info[t][0]] for t in order]), "refined toast")
    oldpieces = Counter((i, C) for i, T in enumerate(layers) for C in pieces(G, T, q))
    newpieces = Counter((info[t][0], C) for t in order for C in pieces(G, blocks[t], q))
    check(oldpieces == newpieces, "piece multiset with old index")
    inversions = 0
    for j, t in enumerate(order):
        for u in order[:j]:
            if info[u][0] > info[t][0]:
                A, B = blocks[u], blocks[t]
                check(not (near(G, A, q) & B), "nearby inverse order")
                inversions += int(bool({x[0] for x in A} & {x[0] for x in B}))
    gap, whole = lift(G, new)
    check(gap and whole == set(pieces(G, G.X, 1)), "all-orbit paths lifted")
    if cylinder:
        check(inversions > 0, "real same-orbit inversion required")
        check(any(len(e[3]) > 1 for e in info.values()), "multiple roots per closed block")
    return len(blocks), inversions


def suite():
    unit()
    infinite_prefix()
    return exhaustive(), fixture((36,), 3, True), fixture((11, 7), 1, False)


# Each item changes one mathematical operation on one physical source line, not an expected output.
MUT = [
    (1, "min(d, m - d)", "d"),
    (1, "sum(min", "1 + sum(min"),
    (2, "range(r)", "range(max(0, r - 1))"),
    (2, "range(r)", "range(r + 1)"),
    (3, "a + b", "a - b"),
    (4, "y - x", "x - y"),
    (5, "for x in A", "for x in sorted(A)[:1]"),
    (6, "G.N[x] - A", "G.N[x] & A"),
    (6, "x in A if", "x in G.X - A if"),
    (7, "front, q)", "front, max(0, q - 1))"),
    (7, "front, q)", "front, q + 1)"),
    (8, "max((", "min(("),
    (9, "q - 1", "q"),
    (9, "q - 1", "max(0, q - 2)"),
    (10, " or ", " and "),
    (11, "> bounds", ">= bounds"),
    (11, "> bounds", "> 1 + bounds"),
    (12, "layers[:j]", "layers[j + 1:]"),
    (12, "bd(G, T)", "T"),
    (13, "min(C", "max(C"),
    (14, "for x in C", "for x in [r]"),
    (15, "sites, q", "{root}, q"),
    (15, "sites, q", "sites, 0"),
    (16, "g), BLANK", "g), 0"),
    (16, "for g in W)", "for g in W[:-1])"),
    (17, "t != BLANK", "t == BLANK"),
    (18, "for f in F", "for f in F[:1]"),
    (18, "r in roots", "r in sorted(roots)[:1]"),
    (19, "list(deps[target])", "[]"),
    (20, "extend(deps[v])", "extend(())"),
    (21, "| {v}", "| set()"),
    (21, "- done", "- set()"),
    (22, "info[t][0], t", "-info[t][0], t"),
    (23, "band <= D", "C <= D"),
    (23, "or band", "and band"),
    (24, "C < D", "C > D"),
    (25, "T, 1", "T, 2"),
]


def experiment(raw):
    flags = []
    if sys.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    if sys.flags.optimize:
        flags.append("-" + "O" * sys.flags.optimize)
    expected_mode = "%d,%d,%d" % (sys.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    with tempfile.TemporaryDirectory() as folder:
        for idx, (label, old, new) in enumerate(MUT):
            lines = raw.splitlines()
            hits = [k for k, line in enumerate(lines) if line.endswith("  # m%02d" % label)]
            check(len(hits) == 1, "mutation site missing")
            k = hits[0]
            check(lines[k].count(old) == 1, "mutation operation missing")
            lines[k] = lines[k].replace(old, new)
            path = Path(folder).joinpath("mutant_%02d.py" % idx)
            path.write_bytes(("\n".join(lines) + "\n").encode("ascii"))
            child = subprocess.run([sys.executable] + flags + [str(path), "case", expected_mode],
                                   capture_output=True, timeout=20)
            check(child.returncode == 17 and child.stdout.startswith(b"WITNESS:") and child.stderr == b"",
                  "survived or crashed: %02d at m%02d: %r %r" % (idx + 1, label, child.stdout, child.stderr))


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "case":
        mode = "%d,%d,%d" % (sys.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if mode != sys.argv[2]:
            return 19
        try:
            suite()
        except Fail as err:
            print("WITNESS:", str(err))
            return 17
        return 0
    raw = Path(__file__).read_bytes()
    check(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "source bytes")
    check(not raw.startswith(b"#!") and max(map(len, raw.splitlines())) <= 115, "source format")
    tree = ast.parse(raw)
    check(not any(isinstance(n, (ast.Assert, ast.Div)) for n in ast.walk(tree)), "disallowed syntax")
    check(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree)), "float")
    counts = suite()
    experiment(raw.decode("ascii"))
    print("C5: 3072 directed layer-pair/scale cases; admissible:", counts[0])
    print("3 x C36 and C11 x C7 (block count, same-orbit inversions):", counts[1], counts[2])
    print("All labeled pieces, dependency windows, ordinary prefix lifts and orbit coverage verified.")
    print("Physically written one-line mutants killed by mathematical witnesses:", len(MUT))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Fail as failure:
        print("FAIL:", str(failure))
        sys.exit(1)
