"""Independent finite audit. No packages, group catalogues or network access required."""

import ast
import collections
import itertools
import math
import os
import subprocess
import sys
import tempfile
from array import array
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def eq(value, expected, name):
    if value != expected:
        raise Mismatch("%s: %s != %s" % (name, value, expected))


def group(rows):
    """Rows are left multiplication maps for each generating permutation."""
    seen = {0}
    todo = [0]
    for x in todo:
        for row in rows:
            y = row[x]
            if y not in seen:
                seen.add(y)
                todo.append(y)
    return frozenset(seen)


class Atlas:
    def __init__(self, n):
        self.n = n
        self.ps = [bytes(p) for p in itertools.permutations(range(n))]
        self.idx = {p: i for i, p in enumerate(self.ps)}
        get = self.idx.__getitem__
        self.mult = []
        self.inv = []
        for p in self.ps:
            tr = bytes.maketrans(bytes(range(n)), p)
            row = array("H", (get(q.translate(tr)) for q in self.ps))
            self.inv.append(row.index(0))
            self.mult.append(row)
        self.adj = []
        for i in range(n - 1):
            p = list(range(n))
            p[i], p[i + 1] = p[i + 1], p[i]
            self.adj.append(get(bytes(p)))
        self.conjcache = {}

    def conj(self, x):
        if x not in self.conjcache:
            m = self.mult
            b = self.inv[x]
            self.conjcache[x] = array("H", (m[y][b] for y in m[x]))
        return self.conjcache[x]

    def subgroup(self, gens):
        return group([self.mult[g] for g in gens])

    def orbit(self, obj, gens):
        seen = {obj}
        todo = [obj]
        for a in todo:
            for g in gens:
                f = self.conj(g).__getitem__
                b = frozenset(map(f, a))
                if b not in seen:
                    seen.add(b)
                    todo.append(b)
        return todo

    def basis(self, subset):
        generated = {0}
        gens = []
        for x in subset:
            if x not in generated:
                gens.append(x)
                generated = self.subgroup(gens)
        return gens

    def lattice(self):
        trivial = frozenset([0])
        reps = [(trivial, ())]
        lookup = {trivial: 0}
        N = len(self.ps)
        for h, gens in reps:
            if len(h) == N:
                continue
            normalizer = []
            for x, row in enumerate(self.mult):
                b = self.inv[x]
                if all(self.mult[row[g]][b] in h for g in gens):
                    normalizer.append(x)
            genN = self.basis(normalizer)
            cc = [self.conj(x) for x in genN]
            lc = [self.mult[x] for x in gens]
            todo = set(range(N)).difference(h)
            while todo:
                x = min(todo)
                todo.remove(x)
                chain = [x]
                for a in chain:
                    around = [r[a] for r in cc] + [r[a] for r in lc] + [self.inv[a]]
                    for b in around:
                        if b in todo:
                            todo.remove(b)
                            chain.append(b)
                gg = gens + (x,)
                u = self.subgroup(gg)
                if u not in lookup:
                    code = len(reps)  # m24
                    reps.append((u, gg))
                    for v in self.orbit(u, self.adj):
                        lookup[v] = code
        self.reps, self.code = reps, lookup


def parts(ps, h):
    n = len(ps[0])
    return tuple(min(ps[g][i] for g in h) for i in range(n))  # m19


def ordinary(a, h, candidates):
    n = a.n
    colors = [[min(a.ps[g][i] * n + a.ps[g][j] for g in h) for j in range(n)] for i in range(n)]
    return sum(all(colors[i][j] == colors[p[i]][p[j]] for i in range(n) for j in range(n))
               for x in candidates for p in [a.ps[x]])


def coset_data(a, h, gens, k, cand):
    """Compute H/K, its action generators, and lifts directly from orbital color columns."""
    leftover = set(h)
    reps = []
    owner = {}
    while leftover:
        g = min(leftover)
        coset = {a.mult[g][b] for b in k}
        leftover.difference_update(coset)
        for z in coset:
            owner[z] = len(reps)
        reps.append(g)
    d = len(reps)
    gs = [tuple(owner[a.mult[g][r]] for r in reps) for g in gens]
    base = parts(a.ps, k)
    cols = [bytes(base[t] for t in a.ps[a.inv[r]]) for r in reps]
    counts = collections.Counter(cols)
    fac = math.prod(math.factorial(v) for v in counts.values())
    valid = set()
    for x in cand:
        p = a.ps[x]
        if all(counts.get(bytes(col[t] for t in p)) == num for col, num in counts.items()):
            valid.add(x)
    return d, gs, valid, fac


def all_actions(a, h, gens):
    n = a.n
    base = parts(a.ps, h)
    cand = set(i for i, p in enumerate(a.ps) if all(base[j] == base[p[j]] for j in range(n)))
    oc = ordinary(a, h, cand)  # m23
    mov = max(1, sum(any(a.ps[g][i] != i for g in gens) for i in range(n)))
    allowed = set(k for k in a.code if 2 * len(k) <= len(h) <= n * len(k)
                  and len(h) % len(k) == 0 and k.issubset(h))
    items = []
    while allowed:
        k = min(allowed, key=lambda t: (len(t), tuple(sorted(t))))
        allowed.difference_update(a.orbit(k, gens))
        items.append(coset_data(a, h, gens, k, cand))
    results = []

    def combine(start, used, gs, ok, factor):
        if used or not gens:
            image = tuple(a.idx[bytes(row + list(range(used, n)))] for row in gs)
            u = a.subgroup(image)
            if len(u) == len(h):  # m21
                results.append((max(1, used), a.code[u], len(ok) * factor))  # m20
        for j in range(start, len(items)):
            d, new, valid, fac = items[j]
            if d + used <= n:
                ng = [v + [used + t for t in w] for v, w in zip(gs, new)]
                combine(j, used + d, ng, ok.intersection(valid), factor * fac)  # m22
    combine(0, 0, [[] for g in gens], cand, 1)
    return mov, oc, results


def census(n):
    atlas = Atlas(n)
    atlas.lattice()
    eq(len(atlas.reps), {6: 56, 7: 96}[n], "conjugacy census")
    eq(len(atlas.code), {6: 1455, 7: 11300}[n], "subgroup census")
    actions = [all_actions(atlas, h, gens) for h, gens in atlas.reps]
    iso = [frozenset(c for _, c, _ in data) for _, _, data in actions]
    for i, cls in enumerate(iso):
        eq(i in cls and all(iso[j] == cls for j in cls), True, "isomorphism class")
    types = set(iso)
    eq(len(types), {6: 29, 7: 55}[n], "abstract census")
    ordinary_min = {cls: min([actions[i][0] for i in cls
                              if actions[i][1] == len(atlas.reps[i][0])] + [n + 1]) for cls in types}
    named(atlas, iso, actions, ordinary_min)
    table = []
    rectangles = set()
    for cls in types:
        order = len(atlas.reps[min(cls)][0])
        small = min(v for i in cls for _, _, v in actions[i][2])
        if ordinary_min[cls] > n:
            table.append((order, small))
        for i in cls:
            r = actions[i][0]
            for c, _, v in actions[i][2]:
                if v == order and min(r, c) < ordinary_min[cls]:
                    rectangles.add((order, r, c))
    table.sort()
    six = [(12, 24), (18, 36), (20, 120), (36, 72), (60, 120), (360, 720)]
    seven = [(12, 12), (12, 24), (18, 36), (20, 120), (24, 48), (24, 48), (36, 72), (36, 72),
             (40, 240), (42, 5040), (60, 120), (72, 144), (72, 144), (120, 240), (168, 168),
             (360, 720), (2520, 5040)]
    eq(table, six if n == 6 else seven, "minimum closure table")
    target = set() if n == 6 else {(12, 6, 7), (12, 7, 6), (168, 7, 7)}
    eq(rectangles, target, "rectangles with fixed points stripped")
    comparisons = []
    for b in range(1, n + 1):
        comparisons.append(sum((b + 1 - r) * (b + 1 - c)
                               for r, _, acts in actions if r <= b for c, _, _ in acts if c <= b))
    eq(comparisons, [1, 5, 15, 53, 146, 773, 2372][:n], "all comparisons by budget")
    print("S%d; subgroups=%d; classes=%d; types=%d; comparisons=%s" %
          (n, len(atlas.code), len(actions), len(types), comparisons))
    print("minimum closure table:", table)
    print("rectangular exceptions:", sorted(rectangles))


def even(p):
    return sum(x > y for i, x in enumerate(p) for y in p[i + 1:]) % 2 == 0


def pad(p, n):
    return bytes(list(p) + list(range(len(p), n)))


def linear(p):
    q = (0,) + tuple(x + 1 for x in p)
    return all(q[i ^ j] == (q[i] ^ q[j]) for i in range(8) for j in range(8))  # m14


def named(a, iso, actions, ordinary_min):
    n = a.n
    def alternating(k):
        return frozenset(a.idx[pad(p, n)] for p in itertools.permutations(range(k)) if even(p))
    def pgroup(*ps):
        return a.subgroup([a.idx[pad(p, n)] for p in ps])
    x = [1, 2, 0, 3, 4, 5]
    y = [0, 1, 2, 4, 5, 3]
    neg = [0, 2, 1, 3, 5, 4]
    rot = [3, 4, 5, 0, 2, 1]
    models = {12: alternating(4), 18: pgroup(x, y, neg), 20: pgroup([1, 2, 3, 4, 0], [0, 2, 4, 1, 3]),
              36: pgroup(x, y, rot), 60: alternating(5), 360: alternating(6)}
    if n == 7:
        models[168] = frozenset(i for i, p in enumerate(a.ps) if linear(p))
    for order, h in models.items():
        eq(len(h), order, "recognition model")
        cls = iso[a.code[h]]
        eq(ordinary_min[cls] > n, True, "named obstruction")
        lifts = [v for i in cls for _, _, v in actions[i][2]]
        eq(order in lifts, n == 7 and order in (12, 168), "named paired model")
    if n == 6:
        missing = {cls for cls, b in ordinary_min.items() if b > n}
        eq(missing, {iso[a.code[h]] for h in models.values()}, "six named types")


MATRIX = (
    (1, 1, 1, -1, -1, -1, 0),
    (1, -1, -1, 1, 1, -1, 0),
    (-1, 1, -1, 1, -1, 1, 0),
    (-1, -1, 1, -1, 1, 1, 0),
    (3, -1, -2, -2, -1, 3, 0),
    (-2, 3, -1, -1, 3, -2, 0),
    (-1, -2, 3, 3, -2, -1, 0),
)


def tetra_entries():
    E = list(itertools.combinations(range(4), 2))
    q = [next(t for t in (1, 2, 3) if ((t in e) == (0 in e))) - 1 for e in E]
    rows = []
    for i in range(4):
        rows.append(tuple(1 if i in e else -1 for e in E) + (0,))  # m01
    for m in range(3):
        rows.append(tuple((3, -1, -2)[(k - m) % 3] for k in q) + (0,))  # m02
    return tuple(rows)


def missed(vectors):
    result = []
    for i, v in enumerate(vectors):
        others = [w for j, w in enumerate(vectors) if j != i]  # m04
        offsets = [min(b - a for a, b in zip(w, v)) for w in others]  # m03
        best = [max(w[k] + t for w, t in zip(others, offsets)) for k in range(len(v))]
        result.append(sum(a < b for a, b in zip(best, v)))  # m05
    return result


def optimum(rows, cols):
    dp = {0: (0, 1)}
    for i in rows:
        nxt = {}
        for mask, (val, count) in dp.items():
            for j in cols:
                bit = 1 << j
                if mask & bit:
                    continue
                new, w = mask | bit, val + MATRIX[i][j]  # m06
                old = nxt.get(new)
                if old is None or w > old[0]:  # m08
                    nxt[new] = w, count
                elif w == old[0]:
                    nxt[new] = w, old[1] + count  # m07
        dp = nxt
    return next(iter(dp.values()))


def matrix():
    eq(tetra_entries(), MATRIX, "49 entries versus geometric recipe")
    C = tuple(zip(*MATRIX))
    eq(tuple(map(sum, MATRIX)), (0,) * 7, "row sums")
    eq(tuple(map(sum, C)), (0,) * 7, "column sums")
    eq(missed(MATRIX), [4, 4, 4, 4, 3, 3, 3], "row rays")
    eq(missed(C), [3, 3, 3, 3, 3, 3, 4], "column rays")
    eq(len(set(C)), 7, "unique column lifts")
    autom = [p for p in itertools.permutations(range(7)) if all(tuple(c[i] for i in p) in C for c in C)]  # m11
    eq(len(autom), 12, "finite stabilizer")
    expected = {p for p in itertools.permutations(range(4)) if even(p)}  # m10
    eq({p[:4] for p in autom}, expected, "actual even action")
    eq(optimum((0, 1, 2, 4), (0, 1, 2, 3)), (6, 1), "specified unique matching")
    counts = []
    for k in (7, 6, 5, 4):
        subsets = list(itertools.combinations(range(7), k))
        counts.append(sum(optimum(u, v)[1] == 1 for u in subsets for v in subsets))  # m09
    eq(counts, [0, 0, 0, 716], "nonsingular minors")
    print("Matrix: missed rows=4444333 columns=3333334; even stabilizer=12; minors=", counts)



def tetra_ordinary():
    E = list(itertools.combinations(range(4), 2))
    M = sorted({tuple(sorted((e, tuple(i for i in range(4) if i not in e)))) for e in E})
    model = []
    for p in itertools.permutations(range(4)):
        if not even(p):
            continue
        e = tuple(E.index(tuple(sorted(p[i] for i in b))) for b in E)
        m = tuple(M.index(tuple(sorted(tuple(sorted(p[i] for i in b)) for b in pair))) for pair in M)
        model.append({3: m, 4: p, 6: e})
    summary = {}
    for count in range(1, 4):
        for dims in itertools.combinations_with_replacement((3, 4, 6), count):
            n = sum(dims)
            if n > 10 or not set(dims).intersection((4, 6)):
                continue
            def join(ps):
                start = 0
                out = []
                for q in ps:
                    out.extend(start + t for t in q)
                    start += len(q)
                return tuple(out)
            elems = [join(g[d] for d in dims) for g in model]
            colors = [[min(p[i] * n + p[j] for p in elems) for j in range(n)] for i in range(n)]
            val = 0
            for ps in itertools.product(*(itertools.permutations(range(d)) for d in dims)):
                p = join(ps)
                val += all(colors[i][j] == colors[p[i]][p[j]] for i in range(n) for j in range(n))
            summary[dims] = val
    eq(summary, {(4,): 24, (6,): 24, (3, 4): 72, (3, 6): 24, (4, 4): 24,
                 (4, 6): 12, (3, 3, 4): 72}, "ordinary tetrahedral actions through ten")
    print("Tetrahedral ordinary models (fixed points suppressed):", sorted(summary.items()))


def fano():
    pts = range(1, 8)
    blocks = {frozenset((x, y, x ^ y)) for x, y in itertools.combinations(pts, 2)}  # m12
    eq(len(blocks), 7, "seven lines")
    eq({len(b) for b in blocks}, {3}, "line sizes")
    L = set()
    for p in itertools.permutations(range(7)):
        if all(frozenset(p[t - 1] + 1 for t in b) in blocks for b in blocks):  # m13
            L.add(p)
    eq(len(L), 168, "point-line automorphisms")
    eq(L, {p for p in itertools.permutations(range(7)) if linear(p)}, "linear incidence")
    eq(len({(p[0], p[1]) for p in L}), 42, "point double transitivity")  # m15
    B = sorted(tuple(sorted(b)) for b in blocks)
    dual = [tuple(B.index(tuple(sorted(p[t - 1] + 1 for t in b))) for b in B) for p in L]
    eq(len({(p[0], p[1]) for p in dual}), 42, "line double transitivity")  # m16
    colors = [[min(7 * p[i] + p[j] for p in L) for j in range(7)] for i in range(7)]  # m17
    eq(len({c for row in colors for c in row}), 2, "ordinary orbital count")
    ordinary_count = sum(all(colors[i][j] == colors[p[i]][p[j]] for i in range(7) for j in range(7))  # m18
                         for p in itertools.permutations(range(7)))
    eq(ordinary_count, 5040, "ordinary Fano closure")
    print("Fano: incidence group=168; both actions doubly transitive; ordinary closure=5040")


def hygiene(source):
    raw = source.read_bytes()
    eq(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"), True, "bytes")
    eq(max(map(len, raw.splitlines())) <= 115, True, "line width")
    tree = ast.parse(raw)
    eq(any(isinstance(x, (ast.Assert, ast.Div)) for x in ast.walk(tree)), False, "assertion or division")
    eq(any(isinstance(x, ast.Constant) and type(x.value) is float for x in ast.walk(tree)), False, "float")
    eq(any(isinstance(x, ast.Attribute) and x.attr in ("bit" + "_count", "write" + "_text")
           for x in ast.walk(tree)), False, "method hygiene")


def mini():
    a = Atlas(4)
    a.lattice()
    eq((len(a.code), len(a.reps)), (30, 11), "small lattice")
    h = frozenset(i for i, p in enumerate(a.ps) if even(p))
    r, oc, acts = all_actions(a, *a.reps[a.code[h]])
    eq((r, oc, [(c, v) for c, _, v in acts]), (4, 24, [(4, 24)]), "small closure")
    b = next(h for h, _ in a.reps if len(h) == 2 and all(p != 0 for p in parts(a.ps, h)[2:]))
    eq(len(b), 2, "small subgroup")
    for h, gs in a.reps:
        eq(a.subgroup(gs), h, "canonical generators")
        _, _, data = all_actions(a, h, gs)
        eq(a.code[h] in [c for _, c, _ in data], True, "embedded action")


def mutations():
    source = Path(__file__).read_bytes().decode("ascii").splitlines(True)
    # Marker labels address executable statements, not oracle values.
    changes = {
        "01": "1 if i not in e else -1",
        "02": "(k + m) % 3",
        "03": "max(b - a",
        "04": "if j == i",
        "05": "a <= b",
        "06": "val - MATRIX[i][j]",
        "07": "old[1]",
        "08": "w < old[0]",
        "09": "optimum(u, v)[1] >= 1",
        "10": "not even(p)",
        "11": "any(tuple(c[i] for i in p) in C for c in C)",
        "12": "x | y",
        "13": "any(frozenset(p[t - 1] + 1 for t in b) in blocks for b in blocks)",
        "14": "q[i | j]",
        "15": "p[0], p[0]",
        "16": "p[1], p[1]",
        "17": "7 * p[i] + p[i]",
        "18": "colors[j][j] == colors[p[i]][p[j]]",
        "19": "min(ps[g][0] for g in h)",
        "20": "len(ok) + factor",
        "21": "len(u) > len(h)",
        "22": "ok.difference(valid)",
        "23": "oc = len(h)",
        "24": "0",
    }
    originals = (
        "1 if i in e else -1", "(k - m) % 3", "min(b - a", "if j != i", "a < b",
        "val + MATRIX[i][j]", "old[1] + count", "w > old[0]", "optimum(u, v)[1] == 1", "if even(p)",
        "all(tuple(c[i] for i in p) in C for c in C)", "x ^ y",
        "all(frozenset(p[t - 1] + 1 for t in b) in blocks for b in blocks)", "q[i ^ j]",
        "p[0], p[1]", "p[0], p[1]", "7 * p[i] + p[j]", "colors[i][j] == colors[p[i]][p[j]]",
        "min(ps[g][i] for g in h)", "len(ok) * factor", "len(u) == len(h)", "ok.intersection(valid)",
        "oc = ordinary(a, h, cand)", "len(reps)",
    )
    changes["10"] = "if " + changes["10"]
    with tempfile.TemporaryDirectory() as td:
        for i, old in enumerate(originals, 1):
            tag = "%02d" % i
            ids = [j for j, z in enumerate(source) if z.rstrip().endswith("# m" + tag)]
            eq(len(ids), 1, "mutation site " + tag)
            pos = ids[0]
            eq(source[pos].count(old), 1, "unique expression " + tag)
            lines = source[:]
            lines[pos] = lines[pos].replace(old, changes[tag])
            f = Path(td, "mutation_" + tag + ".py")
            f.write_bytes("".join(lines).encode("ascii"))
            stage = "matrix" if i <= 11 else ("fano" if i <= 18 else "mini")
            args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            res = subprocess.run(args + [str(f), stage], capture_output=True, check=False)
            eq((res.returncode, res.stderr, res.stdout.startswith(b"MISMATCH ")), (3, b"", True), "child " + tag)
    print("Physical single-line mathematical mutants: 24 killed, 0 surviving; child stderr empty")


def main():
    mode = sys.argv[1:]
    if mode == ["--mutate"]:
        hygiene(Path(__file__))
        mutations()
    elif mode == ["matrix"]:
        matrix()
    elif mode == ["fano"]:
        fano()
    elif mode == ["mini"]:
        mini()
    elif not mode:
        hygiene(Path(__file__))
        matrix()
        fano()
        mini()
        tetra_ordinary()
        census(6)
        census(7)
    else:
        raise Mismatch("unrecognized option")


if __name__ == "__main__":
    try:
        main()
    except Mismatch as exc:
        print("MISMATCH", exc)
        sys.exit(3)
