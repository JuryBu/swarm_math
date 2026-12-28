"""Blind, executable finite certificates. Run with CPython 3.9 -B -S, optionally -O."""
import ast
import itertools as it
import math
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Wrong(Exception):
    pass


def check(ok, label):
    if not ok:
        raise Wrong(label)


def card(mask):
    return bin(mask).count("1")


def bits(items):
    return sum(1 << x for x in items)


def neighbors(i, j):
    return (i - j) % 5 in (1, 4)


def maps(left, right):
    for row in it.product(range(-1, right), repeat=left):
        used = [x for x in row if x >= 0]
        if len(used) == len(set(used)):
            yield row


def projection():
    # All independent partial injections. Split on the first non-total row, if any.
    rows = tuple(maps(3, 7))
    missing = [r for r in rows if -1 in r]
    full = len(rows) - len(missing)
    check((len(rows), len(missing), full) == (358, 148, 210), "local injections")
    for row in missing:
        i = row.index(-1)
        check(i in range(3) and row[i] < 0, "unmatched source")
    partial = sum(full ** i * len(missing) * len(rows) ** (4 - i) for i in range(5))
    # Enumerate the eventual selected images after either kind of prescription.
    for tail in it.product(range(-1, 7), repeat=4):
        check(len(set((-1,) + tail) - {-1}) <= 4, "missing spoke saves")
    for target in range(7):
        for tail in it.product(range(-1, 7), repeat=3):
            check(len(set((target, target) + tail) - {-1}) <= 4, "shared image saves")
    triples = tuple(it.combinations(range(7), 3))

    @lru_cache(None)
    def scan(depth, cols):
        # cols list the supports of the seven slots among processed rim vertices.
        # Slot permutations preserve witnesses; multiplicities from repeated columns stay in the loop.
        for mask in cols:
            if card(mask) >= 3:
                vertices = [j for j in range(depth) if mask & (1 << j)]
                pair = next(((a, b) for a, b in it.combinations(vertices, 2) if not neighbors(a, b)), None)
                check(pair is not None and (pair[0] - pair[1]) % 5 in (2, 3), "nonedge witness")
                return 35 ** (5 - depth)
        check(depth < 5, "fifteen slots without triple")
        count = 0
        for triple in triples:
            nxt = tuple(sorted(c | ((1 << depth) if j in triple else 0) for j, c in enumerate(cols)))
            count += scan(depth + 1, nxt)
        return count

    good = scan(0, (0,) * 7)
    check(good == 52521875, "full projection patterns")
    check(good * 6 ** 5 + partial == 358 ** 5, "lift local names and count partial rows")
    return good, partial, good * 6 ** 5


def rim():
    # Every partial rim matching extends to a permutation; precolors have independent local names.
    perms = tuple(it.permutations(range(3)))
    seeds = [(i,) for i in range(5)] + [(i, (i + 2) % 5) for i in range(5)]
    completed = 0
    for edges in it.product(perms, repeat=5):
        for seed in seeds:
            col = [0 if i in seed else -1 for i in range(5)]
            for i in range(5):
                if col[i] >= 0:
                    continue
                a, b = (i - 1) % 5, (i + 1) % 5
                for x in range(3):
                    if col[a] >= 0 and edges[a][col[a]] == x:
                        continue
                    if col[b] >= 0 and edges[i][x] == col[b]:
                        continue
                    col[i] = x
                    break
                check(col[i] >= 0, "rim greed")
            check(all(edges[j][col[j]] != col[(j + 1) % 5] for j in range(5)), "rim cross-edges")
            check(all(col[j] == 0 for j in seed), "prescription unchanged")
            completed += 1
    check(completed == 77760, "rim certificates")
    return completed


def triangle():
    m22 = tuple(maps(2, 2))
    m23 = tuple(maps(2, 3))
    count = 0
    for ab, ac, bc in it.product(m22, m23, m23):
        for a in range(2):
            bs = [b for b in range(2) if ab[a] != b]
            check(bool(bs), "second triangle corner")
            for b in bs:
                cs = [c for c in range(3) if c != ac[a] and c != bc[b]]
                check(bool(cs), "last triangle corner")
                check(any(ac[a] != c and bc[b] != c for c in cs), "triangle cross-edges")
        count += 1
    check(count == 1183, "partial triangle matchings")
    return count


def core_edges():
    rim_edges = {(i, i + 1) for i in range(4)} | {(0, 4)}
    cross = {(i, j) for i in range(5) for j in range(5, 8)}
    return rim_edges | cross | set(it.combinations(range(5, 8), 2))


def lists(t):
    m = 3 * t
    slots = []
    for i in range(5):
        slots.extend([(i, (i + 1) % 5)] * (m // 2))
    if m % 2:
        slots.extend([(0, 1), (2, 3), (4,)])
    rim_lists = [set(j for j, s in enumerate(slots) if i in s) for i in range(5)]
    tri = set(range(7 * t))
    return rim_lists + [tri.copy() for _ in range(3)]


def palette():
    edges = core_edges()
    check(len(edges) == 23 and all(i < j for i, j in edges), "core edges")
    out = []
    for t in range(2, 6):
        fam = lists(t)
        check(list(map(len, fam)) == [3 * t] * 5 + [7 * t] * 3, "list sizes")
        labels = set.union(*fam)
        check(len(labels) == (15 * t + 1) // 2, "palette size")
        for label in labels:
            support = [i for i, row in enumerate(fam) if label in row]
            check(all(e in edges for e in it.combinations(support, 2)), "clique support")
        demand = t * len(fam)
        check(demand - len(labels) == t // 2 and demand > len(labels), "deficit")
        out.append((t, len(labels), demand - len(labels)))
    return tuple(out)


def double():
    # Enumerate 15^5 ordered rim choices with exact adjacency pruning; the closing edge is not optional.
    fam = lists(2)
    options = [[bits(q) for q in it.combinations(sorted(f), 2)] for f in fam[:5]]
    hist = Counter()
    pool = bits(fam[5])

    def walk(path, union):
        if len(path) == 5:
            if path[-1] & path[0]:
                return
            free = card(pool & ~union)
            check(free < 6, "triangle has six available labels")
            hist[free] += 1
            return
        for q in options[len(path)]:
            if path and q & path[-1]:
                continue
            walk(path + (q,), union | q)

    walk((), 0)
    check(sorted(hist) == [4, 5], "remaining palettes")
    # Independent count by numbers of selected outgoing edge labels at each vertex.
    cyclic = 0
    for x in it.product(range(3), repeat=5):
        ways = 1
        for i in range(5):
            incoming_at_next = 2 - x[(i+1) % 5]
            ways *= math.comb(3, x[i]) * math.comb(3 - x[i], incoming_at_next)
        cyclic += ways
    check(cyclic == sum(hist.values()) and 15*hist[5] == 10*cyclic, "transfer count and label symmetry")
    check(hist == {4: 21519, 5: 43038}, "exhaustive rim counts")
    return tuple(sorted(hist.items()))


def root():
    core = core_edges()
    two = sum(all(c[i] != c[(i+1) % 5] for i in range(5)) for c in it.product(range(2), repeat=5))
    three = sum(all(c[i] != c[(i+1) % 5] for i in range(5)) for c in it.product(range(3), repeat=5))
    check((two, three) == (0, 30), "rim chromatic polynomial")
    cases = []
    for k in range(7, 11):
        r, d = k - 3, k - 7
        # Build one interface (local indices 0..7, roots from 8).
        roots = tuple(range(8, 8 + r))
        inside = set(it.combinations(roots, 2))
        ext = {(v, z) for v in range(8) for z in roots[:(r if v < 5 else d)]}
        check((len(inside), len(ext)) == (math.comb(r, 2), 8*k - 36), "interface edges")
        check(all((i, z) in ext for z in roots for i in range(5)), "chromatic join")
        check(3 + r == k, "join chromatic number")
        # All forbidden union sizes from j arbitrary previous singletons (one or zero hits per neighbor).
        avail = {0}
        states = [avail]
        for j in range(r):
            avail = avail | {v + 1 for v in avail if v < k}
            states.append(avail)
        check(all(k - max(states[i]) > 0 for i in range(r)), "root greed")
        for v in range(8):
            j = sum(i == v for i, z in ext)
            left = k - max(states[j])
            check(left == (3 if v < 5 else 7), "all cover losses")
        for t in range(2, 6):
            n = k*t
            a, b = d*t, r*t
            copies = math.comb(n, b) * math.comb(b, a)
            by_parts = math.factorial(n) // (math.factorial(a) * math.factorial(b-a) * math.factorial(n-b))
            check(copies == by_parts, "nested union enumeration")
            # Double count every ordered root coloring, grouped by (T,S); completions per state are constant.
            ordered = math.prod(math.comb(n-i*t, t) for i in range(r))
            fiber = math.factorial(a) * math.factorial(b-a) // math.factorial(t) ** r
            check(fiber > 0 and ordered == copies*fiber, "all ordered root states")
            check(n-a == 7*t and n-b == 3*t and a <= b <= n, "padding")
            nv = r + 8*copies
            ne = len(inside) + (len(core)+len(ext))*copies
            check(ne == r*(r-1)//2 + (8*k-13)*copies and nv == 8*by_parts+k-3, "total counts")
            if (k, t) == (7, 2):
                check((copies, nv, ne) == (3003, 24028, 129135), "example")
            cases.append((k, t, copies, nv, ne))
    check(len(cases) == 16, "parameter rectangle")
    return tuple(cases)


def endpoint():
    totals = []
    for b in range(1, 5):
        n = 2*b
        full = (1 << n) - 1
        masks = tuple(bits(c) for c in it.combinations(range(n), b))
        fixed = 0
        for s in masks:
            comp = full ^ s
            allowed = [q for q in masks if not q & s]
            check(allowed == [comp], "unique successor")
            image = bits((x+1) % n for x in range(n) if s & (1 << x))
            fixed += image == s
            for length in (3, 4, 5, 6):
                last = s
                for _ in range(length-1):
                    last ^= full
                closing = image if length % 2 == 0 else s
                check(bool(last & closing), "cycle closes")
            # Worst forest edge is a perfect matching, reducing to identity after independent relabeling.
            check(card(comp) >= b and not (s & comp), "forest child")
        check(fixed == 0, "transitive fixed subset")
        totals.append(len(masks))
    check(totals == [2, 6, 20, 70], "cycle masks")
    return tuple(totals)


def comparisons():
    # Negative test for naively replacing "list" by "DP" in two earlier local positive lemmas.
    prism = ((0, 1, (0, 1)), (1, 2, (0, 1)), (0, 2, (0, 1)), (4, 3, (0, 1)), (4, 5, (0, 1)),
             (5, 3, (0, 1)), (0, 3, (0, 2)), (1, 4, (0, 1)), (5, 2, (0, 2)))
    wheel = ((0, 1, (1, 0)), (1, 2, (0, 1)), (2, 3, (2, 0)), (3, 4, (1, 0, 2)), (0, 4, (2, 0)),
             (0, 5, (3, 0)), (1, 5, (1, 2)), (2, 5, (3, 2)), (3, 5, (2, 1, 0)), (4, 5, (2, 0, 1)))
    counts = []
    for caps, edges in [((2, 2, 3, 3, 2, 2), prism), ((2, 2, 2, 3, 3, 4), wheel)]:
        for a, b, p in edges:
            check(len(p) == caps[a] and len(set(p)) == len(p) and max(p) < caps[b], "prior cover matching")
        good = sum(all(p[x[a]] != x[b] for a, b, p in edges) for x in it.product(*(range(n) for n in caps)))
        check(good == 0, "prior local list lemma need not hold for DP")
        counts.append(math.prod(caps))
    return tuple(counts)


# PATCH TABLE
# Only the prefix before this table is mutated. Each old token occurs exactly once there.
PATCHES = (
    ("projection", "x for x in row if x >= 0", "x for x in row if x > 0"),
    ("projection", "(1, 4)", "(1, 3)"),
    ("projection", "card(mask) >= 3", "card(mask) >= 4"),
    ("projection", "35 ** (5 - depth)", "34 ** (5 - depth)"),
    ("projection", "j in triple else 0", "j == triple[0] else 0"),
    ("projection", "full ** i * len(missing)", "full ** i * (len(missing) - 1)"),
    ("rim", "(i + 2) % 5", "(i + 1) % 5"),
    ("rim", "edges[a][col[a]] == x", "edges[a][col[a]] != x"),
    ("rim", "edges[i][x] == col[b]", "edges[i][x] != col[b]"),
    ("rim", "for x in range(3):", "for x in range(2):"),
    ("triangle", "ab[a] != b", "ab[a] == b"),
    ("triangle", "c in range(3) if", "c in range(2) if"),
    ("triangle", "m23 = tuple(maps(2, 3))", "m23 = tuple(maps(2, 2))"),
    ("palette", "m = 3 * t", "m = 3 * t - 1"),
    ("palette", "[(0, 1), (2, 3), (4,)]", "[(0, 2), (1, 3), (4,)]"),
    ("palette", "* (m // 2)", "* ((m + 1) // 2)"),
    ("palette", "tri = set(range(7 * t))", "tri = set(range(7 * t - 1))"),
    ("palette", "{(0, 4)}", "{(0, 3)}"),
    ("double", "if path[-1] & path[0]:", "if path[-1] == path[0]:"),
    ("double", "if path and q & path[-1]:", "if path and q == path[-1]:"),
    ("double", "union | q", "union & q"),
    ("double", "incoming_at_next = 2 - x[(i+1) % 5]", "incoming_at_next = 2 - x[i]"),
    ("double", "math.comb(3 - x[i], incoming_at_next)", "math.comb(3, incoming_at_next)"),
    ("root", "r, d = k - 3, k - 7", "r, d = k - 3, k - 6"),
    ("root", "r if v < 5 else d", "r if v < 4 else d"),
    ("root", "v + 1 for v in avail", "v + 0 for v in avail"),
    ("root", "math.comb(n, b) * math.comb(b, a)", "math.comb(n, b) * math.comb(n, a)"),
    ("root", "n-i*t, t", "n-i, t"),
    ("root", "len(core)+len(ext)", "len(core)+len(ext)-1"),
    ("endpoint", "2*b", "2*b+1"),
    ("endpoint", "(x+1) % n", "(x+2) % n"),
    ("endpoint", "range(length-1):", "range(length):"),
    ("endpoint", "length % 2 == 0", "length % 2 == 1"),
)


SUITES = {f.__name__: f for f in (projection, rim, triangle, palette, double, root, endpoint, comparisons)}


def flags():
    f = sys.flags
    return (f.dont_write_bytecode, f.no_site, f.optimize)


def source_gate(raw):
    check(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "source encoding")
    check(not raw.startswith(b"#!") and max(map(len, raw.splitlines())) <= 115, "source layout")
    check(b"bit_" + b"count" not in raw, "source forbidden opcode helper")
    t = ast.parse(raw)
    check(not any(isinstance(n, (ast.Assert, ast.Div)) for n in ast.walk(t)), "source AST")
    check(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(t)), "source types")


def main():
    check(sys.implementation.name == "cpython" and sys.version_info[:2] == (3, 9), "requires CPython 3.9")
    check(flags() in ((1, 1, 0), (1, 1, 1)), "use -B -S with optional -O")
    if sys.argv[1:]:
        suite, opt = sys.argv[1:]
        if flags() != (1, 1, int(opt)):
            raise RuntimeError("mode propagation failed")
        SUITES[suite]()
        return
    raw = pathlib.Path(__file__).read_bytes()
    source_gate(raw)
    for name, func in SUITES.items():
        print(name, func())
    mark = "\n# PATCH TABLE\n"
    prefix, table = raw.decode("ascii").split(mark)
    opts = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as td:
        for idx, (suite, old, new) in enumerate(PATCHES, 1):
            check(prefix.count(old) == 1 and old != new, "nonunique edit: " + old)
            edit = prefix.replace(old, new, 1) + mark + table
            check(sum(p != q for p, q in zip(edit.splitlines(), raw.decode().splitlines())) == 1, "one line")
            path = pathlib.Path(td).joinpath("mutant_%02d.py" % idx)
            path.write_bytes(edit.encode("ascii"))
            cmd = [sys.executable] + opts + [str(path), suite, str(sys.flags.optimize)]
            run = subprocess.run(cmd, capture_output=True, timeout=60)
            ok = run.returncode == 19 and run.stdout.startswith(b"FAIL:") and not run.stderr
            check(ok, "mutant %d %s: %s" % (idx, old, (run.returncode, run.stdout, run.stderr)))
    print("physical mathematical mutants killed", len(PATCHES))


if __name__ == "__main__":
    try:
        main()
    except Wrong as exc:
        print("FAIL:", exc)
        sys.exit(19)
