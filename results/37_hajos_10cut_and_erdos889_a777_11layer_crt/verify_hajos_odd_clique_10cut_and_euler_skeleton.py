"""Standard-library verifier; keep the companion training engine beside this file."""
import ast
import collections
import itertools
import math
from pathlib import Path
import sys
import types

BASE = Path(__file__).parent
ENGINE = BASE / "engine_hajos_10cut_bags.py"
ROWS = {
    (0, 0): (0, 3628800, 0, 0), (0, 1): (0, 3628800, 0, 0), (0, 2): (0, 3628800, 0, 0),
    (0, 3): (0, 3628800, 0, 0), (0, 4): (0, 3628800, 0, 0), (1, 1): (80640, 3548160, 0, 0),
    (1, 2): (161280, 3467520, 0, 0), (1, 3): (241920, 3386880, 0, 0), (1, 4): (322560, 3225600, 80640, 0),
    (2, 2): (316800, 3300480, 11520, 0), (2, 3): (466560, 3110400, 51840, 0), (2, 4): (610560, 2764800, 253440, 0),
    (3, 3): (675072, 2764800, 188928, 0), (3, 4): (868608, 2211840, 534528, 13824), (4, 4): (1100544, 1474560, 946176, 107520),
}


class CheckError(RuntimeError):
    pass


def ck(flag, msg):
    if not flag:
        raise CheckError(msg)


def module(src):
    m = types.ModuleType("candidate")
    exec(compile(src, str(ENGINE), "exec"), m.__dict__)
    return m


def edge(a, b):
    return (a, b) if a < b else (b, a)


def edge_audit(cycles, target):
    seen = set()
    for cy in cycles:
        ck(len(cy) >= 3 and len(cy) == len(set(cy)), "non-simple cycle")
        for j, v in enumerate(cy):
            e = edge(v, cy[j - 1])
            ck(e not in seen and e in target, "duplicate or foreign edge")
            seen.add(e)
    ck(seen == target, "missing edges")


def profile(F, G):
    # Independent open-chain/cycle traversal; repeated twin-pair is a forbidden parallel edge.
    if any(e in G for e in F):
        return 0, ()
    nbh = [set() for _ in range(10)]
    ends = []
    for matching in (F, G):
        ends.append(set(range(10)).difference(*(set(e) for e in matching)))
        for x, y in matching:
            nbh[x].add(y)
            nbh[y].add(x)
    rem = set(range(10))
    shape = []
    mixed = False
    while rem:
        bag = {min(rem)}
        while True:
            ext = bag.union(*(nbh[x] for x in bag))
            if bag == ext:
                break
            bag = ext
        rem.difference_update(bag)
        L, R = len(ends[0] & bag), len(ends[1] & bag)
        mixed |= L == R == 1
        shape.append((L + R == 0, len(bag)))
    return sum(int(c) for c, _ in shape) + (1 if mixed else 2), tuple(sorted(shape))


def small_classes(e):
    F, E = e.forest((3, 2))
    ck(E == (0, 1, 1, 2, 2, 3, 4, 5, 5, 6) and F == ((1, 2), (3, 4), (7, 8)), "ports")
    for n in range(1, 8):
        for q in range(1 + n // 2):
            shapes = list(e.partial(n, q))
            expected = math.factorial(n) // (2 ** q * math.factorial(q) * math.factorial(n - 2 * q))
            ck(len(shapes) == expected and len({frozenset(s) for s in shapes}) == expected, "partial census")
            ck(all(len(set(sum(t, ()))) == 2 * q and all(0 <= a < b < n for a, b in t) for t in shapes), "partial validity")
    pairs = ((0, 1), (2, 3), (4, 5), (6, 7))
    for G in [(), pairs, ((0, 2), (1, 3), (4, 6), (5, 7)), ((0, 2), (1, 3), (8, 9))]:
        ck(e.signature_kind(pairs, G) == profile(pairs, G)[0], "k*")
    ck(e.class_row(3, 4) == ROWS[3, 4], "weighted count")


def full_classes(e):
    split = collections.Counter()
    for (p, q), row in ROWS.items():
        ck(e.class_row(p, q) == row, "class census")
        F = tuple((2 * i, 2 * i + 1) for i in range(p))
        weight = math.factorial(q) * (1 << q) * math.factorial(10 - 2 * q)
        independent = [0] * 4
        for G in e.partial(10, q):
            k, shape = profile(F, G)
            independent[k] += weight
            if k >= 3:
                split[p, q, shape] += weight
        ck(tuple(independent) == row, "independent census")
    ck(sorted(split.values()) == [9216, 13824, 24576, 73728], "extremal signatures")
    total = [0] * 4
    for a in e.PARTS:
        for b in e.PARTS:
            row = ROWS[tuple(sorted((5 - len(a), 5 - len(b))))]
            for j in range(4):
                total[j] += row[j]
    ck(total == [17055744, 155116800, 5475840, 162816], "49-type total")


def shore_tests(e):
    for m in (3, 7):
        D = e.dirtable(m)
        cyc = e.walecki(m)
        edge_audit(cyc, set(itertools.combinations(range(2 * m + 1), 2)))
        for c, row in enumerate(cyc):
            for j, v in enumerate(row):
                ck(D.get((row[j - 1], v)) == (c, j, 0) and D.get((v, row[j - 1])) == (c, j, 1), "directed table")
    F, E = e.forest((5,))
    for emb in [(0, 2, 6, 3, 5, 1), (3, 2, 4, 1, 6, 0), (0, 6, 1, 5, 2, 4)]:
        P, a = e.port_signature(E, emb, None)
        ck((P, a) == e.port_signature(E, emb, e.dirtable(8)), "stable window")
        signs, intact = e.physical_paths(8, E, (a, emb, tuple(range(10))))
        ck(a == 8 - len(intact) and set(P) == {t for t in signs if t[0] < t[1]}, "cut segments")
        for x, y in P:
            seq = signs[x, y]
            ck(seq[0] == emb[E[x]] and seq[-1] == emb[E[y]] and seq == signs[y, x][::-1], "segment endpoints")
            ck(len(seq) == len(set(seq)), "segment repeated point")
    fl = list(e.flips(F))
    ck(len(set(fl)) == 16 and all(tuple(E[t] for t in f) == E for f in fl), "local flips")
    ck(e.move(((0, 2), (1, 3)), (3, 2, 0, 1)) == ((0, 3), (1, 2)), "transport")


def libraries(e):
    a = e.library((5,), 3)
    b = e.library((5,), 7)
    ck(len(a) == 757 and len(b) == 913, "realizable library")
    ck(len(e.common([a, b], 3)) == 540 and len(e.common([a, b], 2)) == 724, "common order library")


def rep_tests(e):
    F = ((0, 1), (2, 3), (4, 5), (6, 7))
    R = ((1, 2), (3, 4), (5, 6), (7, 8))
    images = set(e.maps(F, R))
    ck(len(images) == 768 and all(sorted(f) == list(range(10)) and e.move(F, f) == R for f in images), "isomorphism multiplicity")
    reps = e.representatives((5,), (3, 2))
    ck(len(reps) == 108 and all(len(set(key)) == 10 for key in reps), "bad physical graphs")
    _, E = e.forest((5,))
    _, V = e.forest((3, 2))
    for key, f in reps.items():
        ck(tuple(sorted((E[i], V[f[i]]) for i in range(10))) == key, "physical keys")


def cert(e, lp, rp, f, l, r, P, w, v):
    cycles = e.rebuild(lp, rp, f, l, r, P, w, v)
    ck(len(cycles) == l + r - w[0] - v[0] + 5 and len(cycles) <= l + r, "cycle budget")
    offset = 2 * l + 1
    target = set(itertools.combinations(range(offset), 2))
    target.update(itertools.combinations(range(offset, offset + 2 * r + 1), 2))
    W = []
    for s, off, emb in [(lp, 0, w[1]), (rp, offset, v[1])]:
        _, ports = e.forest(s)
        labels = tuple(emb[x] + off for x in ports)
        W.append(labels)
        target.difference_update(edge(labels[i], labels[i + 1]) for i in range(0, 10, 2))
    target.update((x, W[1][j]) for x, j in zip(W[0], f))
    edge_audit(cycles, target)


def patch_test(e):
    lib = e.library((5,), 3)
    good = sorted(e.common([lib], 3))
    goodset = set(good)
    f = next(iter(e.representatives((5,), (5,)).values()))
    P = next((p for p in good if e.move(p, f) in goodset), None)
    ck(P is not None, "small patch")
    cert(e, (5,), (5,), f, 3, 3, P, lib[P], lib[e.move(P, f)])
    ans = e.hard_patch((5,), 12, 13, f)
    a, b = ans["cut_colors"]
    ck(a >= 3 and b >= 3 and len(ans["cycles"]) == 25 - a - b + 5, "direct patch")
    w = (a, ans["left_embedding"], ans["left_twins"])
    z = (b, ans["right_embedding"], ans["right_twins"])
    P = ans["matching"]
    ck(tuple(ans["cycles"]) == e.rebuild((5,), (5,), f, 12, 13, P, w, z), "direct witness binding")
    cert(e, (5,), (5,), f, 12, 13, P, w, z)


def sweep(e):
    L = [[e.library(p, m) for m in range(3, 8)] for p in e.PARTS[:3]]
    D = e.dirtable(7)
    for part in e.PARTS[:3]:
        _, E = e.forest(part)
        for emb in itertools.permutations(range(7), max(E) + 1):
            ck(e.port_signature(E, emb, D) == e.port_signature(E, emb, None), "finite-window full anchor")
    ordered = sorted(e.common(L[0], 3))
    witness_counts = []
    num = 0
    regimes = list(itertools.product(range(3, 8), repeat=2)) + [(12, 13)]
    for j, shape in enumerate(e.PARTS[:3]):
        right = e.common(L[j], 3)
        floor2 = e.common(L[j], 2)
        ck(len(ordered) == 540 and len(floor2) == (724, 724, 626)[j], "pigeonhole")
        ck(len(ordered) + len(floor2) > 945 and len(right) == (540, 444, 402)[j], "universal sets")
        reps = e.representatives((5,), shape)
        ck(len(reps) == (420, 108, 108)[j], "representatives")
        counts = []
        for f in reps.values():
            choices = [(p, e.move(p, f)) for p in ordered]
            choices = [(p, q) for p, q in choices if q in right]
            counts.append(len(choices))
            ck(bool(choices), "no universal three+three patch")
            P, Q = choices[0]
            for l, r in regimes:
                w, v = L[0][min(l, 7) - 3][P], L[j][min(r, 7) - 3][Q]
                cert(e, (5,), shape, f, l, r, P, w, v)
                num += 1
        witness_counts.append((min(counts), max(counts)))
    ck(witness_counts == [(293, 328), (244, 270), (216, 248)] and num == 16536, "full patch sweep")
    return num


def cap_tests(e):
    for s in range(1, 11):
        for shift in range(2 * s):
            labels = tuple((j + shift) % (2 * s) for j in range(2 * s))
            M = tuple(zip(labels[:s], labels[s:]))
            target = set(itertools.combinations(range(2 * s), 2)) - {edge(a, b) for a, b in M}
            cycles = e.factors(s, M)
            ck(len(cycles) == s - 1 and all(len(c) == 2 * s for c in cycles), "factor count")
            edge_audit(cycles, target)
    for a, b, g in itertools.product(range(1, 10), range(1, 10), range(3, 7)):
        for E in range(30):
            allowed = 2 * (b // 2 + E // g) < a + b
            ck(e.hub_budget(a, b, E, g) == allowed, "hub parity threshold")


def bouquet_tests(e):
    cases = [
        ((1, 1), ((0, 1), (0, 1))),
        ((4, 3, 2), ((0, 1), (1, 2), (2, 0)) * 2),
        ((4, 3, 3, 4), ((0, 1), (0, 1), (1, 2), (1, 2), (2, 3), (2, 3))),
        ((5, 4, 4, 3, 3), tuple(itertools.combinations(range(5), 2))),
    ]
    for sizes, E in cases:
        for order in [E, E[::-1], E[1:] + E[:1]]:
            base = [2 * sum(sizes[:i]) for i in range(len(sizes))]
            inc = [0] * len(sizes)
            target = set()
            for i, j in order:
                target.add(edge(base[i] + inc[i], base[j] + inc[j]))
                inc[i] += 1
                inc[j] += 1
            for i, s in enumerate(sizes):
                a = base[i]
                target.update(itertools.combinations(range(a, a + 2 * s), 2))
                target.difference_update((t, t + 1) for t in range(a + inc[i], a + 2 * s, 2))
            cy = e.bouquet(sizes, order)
            ck(len(cy) == sum(sizes) - len(sizes) + 1 and len(cy[0]) == 2 * len(E), "Eulerian blowup budget")
            edge_audit(cy, target)


def rank_tests(e):
    ids = tuple(range(10))
    pool = sorted(tuple(sorted(p)) for p in e.partial(10, 5))
    # Generation by first vertex then partner gives independent lexicographic ranks.
    cfg = e.tables()
    count = len(pool)
    ck(count == 945, "matching universe")
    f = (2, 8, 1, 4, 5, 7, 9, 0, 6, 3)
    iv = e.inverse(f)
    ck(tuple(f[j] for j in iv) == ids, "inverse")
    for i, p in enumerate(pool):
        A = e.partner(p)
        ck(all(A[x] == y and A[y] == x for x, y in p), "partner")
        k = e.transport_rank(ids, ids, A, *cfg)
        m = e.transport_rank(f, iv, A, *cfg)
        ck(k == i and m in range(count) and pool[m] == e.move(p, f), "matching rank")
    vals = [0, 29, 30, 31, 944]
    words = e.bits(vals)
    ck(words == [1 + (1 << 29), 3] + [0] * 29 + [1 << 14], "word boundary")
    ck(list(e.blocks(range(10), 4)) == [[0, 1, 2, 3], [4, 5, 6, 7], [8, 9]], "bounded block")
    ck(list(e.count_stream([ids, f], pool[:32], words, "stdlib")) == [4, sum(pool.index(e.move(p, f)) in vals for p in pool[:32])], "batch")


def loadsrc(p):
    return p.read_bytes().decode("utf-8", errors="replace")


def source_check(p):
    raw = p.read_bytes()
    ck(not raw.startswith(b"\xef\xbb\xbf") and b"\r" not in raw and raw.endswith(b"\n"), "source encoding")
    ck(max(map(len, raw.splitlines())) <= 240, "line width")
    tree = ast.parse(loadsrc(p), feature_version=(3, 9))
    for n in ast.walk(tree):
        ck(not isinstance(n, ast.Assert) and type(n).__name__ != "Match", "syntax")
        ck(not (isinstance(n, ast.Constant) and isinstance(n.value, float)), "floating value")
        ck(not (isinstance(n, ast.Attribute) and n.attr == "bit_count"), "post-3.9 API")
        ck(not (isinstance(n, ast.BinOp) and isinstance(n.op, ast.Pow) and isinstance(n.right, ast.UnaryOp) and isinstance(n.right.op, ast.USub)), "negative power")

def optional_tests(e):
    from unittest.mock import patch

    class Matrix:
        def __init__(self, rows):
            self.rows = list(rows)
            self.shape = (len(self.rows),)
            if self.rows and isinstance(self.rows[0], (list, tuple)):
                self.shape += (len(self.rows[0]),)

        def __getitem__(self, key):
            return self.rows[key]

        def __setitem__(self, key, value):
            self.rows[key] = value

    class Sat:
        def __enter__(self):
            self.clauses = []
            return self

        def __exit__(self, *args):
            return False

        def add_clause(self, clause):
            self.clauses.append(clause)

        def solve(self):
            n = max((abs(x) for row in self.clauses for x in row), default=0)
            for mask in range(1 << n):
                model = [j if mask & (1 << (j - 1)) else -j for j in range(1, n + 1)]
                if all(any(x in model for x in row) for row in self.clauses):
                    self.model = model
                    return True
            return False

        def get_model(self):
            return self.model

    np = types.SimpleNamespace(array=lambda s, dtype: Matrix(s), asarray=lambda s, dtype: Matrix(s), empty=lambda s, dtype: Matrix([-777] * s),
                               uint8=int, int32=int, int16=int, uint16=int)
    nb = types.SimpleNamespace(njit=lambda **kw: (lambda f: f), prange=range)
    sat = types.SimpleNamespace(Cadical195=Sat)
    with patch.dict(sys.modules, {"numpy": np, "numba": nb, "pysat": types.ModuleType("pysat"), "pysat.solvers": sat}):
        ident = tuple(range(10))
        left = sorted(tuple(sorted(p)) for p in e.partial(10, 5))[:61]
        words = e.bits([0, 29, 30, 60, 944])
        perms = [ident, ident[::-1]]
        vals = list(e.count_stream(perms, left, words, "numba"))
        ck(vals == [4, list(e.count_stream(perms[1:], left, words, "stdlib"))[0]], "native-loop replay")
        ck(e.sat_choice([2, 29, 30, 831], words) in (1, 2) and e.sat_choice([2, 3, 4, 831], words) is None, "SAT encoding")


def census_tests(e):
    from contextlib import redirect_stdout
    import io
    import json
    out = io.StringIO()
    with redirect_stdout(out):
        e.census("stdlib", False)
    items = [json.loads(row) for row in out.getvalue().splitlines()]
    ck([(v["physical_bad"], v["minimum"], v["maximum"]) for v in items] == [(420, 293, 328), (108, 244, 270), (108, 216, 248)], "top-level census")


MUT = [
    (small_classes, "start += length + 1", "start += length"),
    (small_classes, "len(ports) - 3, len(ports) - 2", "len(ports) - 4, len(ports) - 2"),
    (small_classes, "if n > 2 * q:", "if n > 2 * q + 1:"),
    (small_classes, "for u in range(n - 1):", "for u in range(n - 2):"),
    (small_classes, "if set(F) & set(G):", "if set(F) == set(G):"),
    (small_classes, "return z + (1 if A & B else 2)", "return z + 1"),
    (small_classes, "uf[root(x)] = root(y)", "uf[root(x)] = root(x)"),
    (small_classes, "(1 << q) * math.factorial(q)", "(1 << q) + math.factorial(q)"),
    (small_classes, "row[k] += w", "row[k] += 1"),
    (shore_tests, "for c in range(m)]", "for c in range(m - 1)]"),
    (shore_tests, "if i % 2 == 0 else", "if i % 2 == 1 else"),
    (shore_tests, "(c, j, 1)", "(c, j, 0)"),
    (shore_tests, "(c, j, 0)", "(c, j + 1, 0)"),
    (shore_tests, "c = (u + v + 1) // 2", "c = (u + v) // 2"),
    (shore_tests, "int(a > b)", "int(a < b)"),
    (shore_tests, "cuts[j - 1][2], start", "cuts[j][2], start"),
    (shore_tests, "for mask in range(1 << len(twins)):", "for mask in range((1 << len(twins)) - 1):"),
    (shore_tests, "f[a], f[b] = b, a", "f[a], f[b] = a, b"),
    (shore_tests, "(f[a], f[b])", "(f[a], f[a])"),
    (shore_tests, "steps = (stop - t - 1) % length", "steps = (stop - t) % length"),
    (shore_tests, "paths[b, a] = seq[::-1]", "paths[b, a] = seq"),
    (libraries, "itertools.permutations(range(7), max(E) + 1)", "itertools.permutations(range(6), max(E) + 1)"),
    (libraries, "a > lib[Q][0]", "a < lib[Q][0]"),
    (libraries, "set.intersection(*", "set.union(*"),
    (libraries, "w[0] >= floor", "w[0] > floor"),
    (rep_tests, "itertools.permutations(R):", "(R,):"),
    (rep_tests, "range(1 << len(G)):", "range(1):"),
    (rep_tests, "if signature_kind(F, G) < 3:", "if signature_kind(F, G) < 4:"),
    (rep_tests, "zip(E, f)))", "zip(E, range(N))))"),
    (patch_test, "edge = (f[b], f[a])", "edge = (f[a], f[b])"),
    (patch_test, "off = 2 * l + 1", "off = 2 * l"),
    (patch_test, '"cut_colors": [w[0], v[0]]', '"cut_colors": [w[0] - 1, v[0]]'),
    (patch_test, '"matching": P}', '"matching": ()}'),
    (cap_tests, "range(1, n, 2):", "range(1, n - 2, 2):"),
    (cap_tests, "t = c + j % 2", "t = c"),
    (cap_tests, "b // 2 + residual_edges", "(b + 1) // 2 + residual_edges"),
    (cap_tests, "<= (a + b - 1) // 2", "< (a + b - 1) // 2"),
    (bouquet_tests, "outer = tuple(z for _, _, x, y in tour for z in (x, y))", "outer = tuple(z for _, _, x, y in tour for z in (y, x))"),
    (bouquet_tests, "tour[j - 1][3], x", "tour[j - 1][2], x"),
    (bouquet_tests, "cycles.extend(factors(s, missing[j]))", "cycles.extend(factors(s, missing[j])[:1])"),
    (rank_tests, "t[a], t[b] = b, a", "t[a], t[b] = a, b"),
    (rank_tests, "inv[x] = j", "inv[x] = x"),
    (rank_tests, "((1 << y) - 1)", "(1 << y)"),
    (rank_tests, "[105, 15, 3, 1, 1]", "[104, 15, 3, 1, 1]"),
    (rank_tests, "1 << (v % 30)", "1 << (v % 29)"),
    (rank_tests, "itertools.islice(it, size)", "itertools.islice(it, size + 1)"),
    (rank_tests, "right[k // 30] >> (k % 30)", "right[k // 30] >> (k % 29)"),
    (optional_tests, "for j in range(pool.shape[0]):", "for j in range(1, pool.shape[0]):"),
    (optional_tests, "words[k // 30] >> (k % 30)", "words[k // 30] >> (k % 29)"),
    (optional_tests, "dest[i] = hits", "dest[i] = hits + 1"),
    (optional_tests, "solver.add_clause([-i])", "solver.add_clause([i])"),
    (optional_tests, "list(range(1, len(row) + 1))", "list(range(1, 2))"),
    (census_tests, "left = sorted(common(libs[0], 3))", "left = sorted(common(libs[0], 4))"),
    (census_tests, "right = bits(ids[q] for q in common(group, 3))", "right = bits(ids[q] for q in common(group, 2))"),
]


def mutations(src):
    for test, old, new in MUT:
        ck(src.count(old) == 1, "nonunique mutation: " + old)
        alt = module(src.replace(old, new))
        try:
            test(alt)
        except CheckError:
            continue
        raise CheckError("surviving mutant: " + old)
    return len(MUT)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    source_check(Path(__file__))
    source_check(ENGINE)
    src = loadsrc(ENGINE)
    e = module(src)
    for test in (small_classes, full_classes, shore_tests, libraries, rep_tests, patch_test, cap_tests, bouquet_tests, rank_tests, optional_tests, census_tests):
        test(e)
    n = sweep(e)
    k = mutations(src)
    print("49 forest pairs; 177811200 labeled maps; illegal/one/two/three = 17055744/155116800/5475840/162816")
    print("bad physical interfaces 420/108/108; universal (3,3) intersections 293..328/244..270/216..248")
    print("real-edge decompositions: %d; checked production mutants: %d; even-clique caps and hub budgets OK" % (n, k))


if __name__ == "__main__":
    main()
