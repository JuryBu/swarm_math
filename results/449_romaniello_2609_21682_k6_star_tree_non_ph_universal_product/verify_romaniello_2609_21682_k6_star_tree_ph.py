"""Exact, optional checks for the four-leaf counterexample. Run with or without -O."""
import ast
from itertools import combinations, product
from pathlib import Path
import random
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))


def pair(a, b):
    return (a, b) if a < b else (b, a)


def vertices(edges):
    return [u for e in edges for u in e]


def matchings(vs):
    if not vs:
        yield frozenset()
        return
    a = vs[0]
    for j in range(1, len(vs)):
        for sub in matchings(vs[1:j] + vs[j + 1:]):
            yield sub | {pair(a, vs[j])}


def perfect(vs, edges):
    return len(edges) * 2 == len(vs) and set(vertices(edges)) == set(vs)


def one_cycle(vs, m, n):
    if m & n or not perfect(vs, m) or not perfect(vs, n):
        return False
    nbr = {x: [] for x in vs}
    for a, b in m | n:
        nbr[a].append(b)
        nbr[b].append(a)
    todo = [vs[0]]
    seen = set(todo)
    while todo:
        for b in nbr[todo.pop()]:
            if b not in seen:
                seen.add(b)
                todo.append(b)
    return len(seen) == len(vs)


def cellgraph():
    edges = set()
    for s in range(5):
        edges.update((6*s+a, 6*s+b) for a, b in combinations(range(6), 2))
    for s in range(1, 5):
        edges.update((a, 6*s+a) for a in range(6))
    return edges


def bad_pairing():
    return {(6*s+a, 6*s+a+1) for s in range(5) for a in range(0, 6, 2)}


def viable(ports):
    return all(ports.count(s) >= 2 and ports.count(s) % 2 == 0 for s in range(1, 5))


def spine(h):
    out = []
    for i in range(h):
        out.append((0, i))
        if i < 4:
            out.extend((i+1, (i-j) % h) for j in range(h))
    return out


def adjacent(u, v, h):
    a, s, x = u
    b, t, y = v
    clique = a != b and s == t and x == y
    spoke = a == b and s != t and min(s, t) == 0 and x == y
    ring = a == b and s == t and (x-y) % h in (1, h-1)
    return clique or spoke or ring


def lift(i, seq):
    return (i % 6,) + seq[i // 6]


def pathgraph(q):
    e = set()
    for i in range(q):
        e.update((6*i+a, 6*i+b) for a, b in combinations(range(6), 2))
    for i in range(q-1):
        e.update((6*i+a, 6*i+a+6) for a in range(6))
    return e


LOCAL = list(matchings(list(range(6))))


def cell_completions(m, e, lo):
    vs = list(range(lo, lo + 6))
    for p in LOCAL:
        n = frozenset((lo+a, lo+b) for a, b in p)
        if (e is None or e in n) and one_cycle(vs, m, n):
            yield n


def strip(lo, hi, m, force=None):
    """Construct a completion on consecutive cliques; force applies only to all-local inputs."""
    if hi-lo == 6:
        return next(cell_completions(m, force, lo))
    for k in range(lo+6, hi, 6):
        cross = sorted((a, b) for a, b in m if a < k <= b)
        if not cross:
            continue
        if force is not None:
            raise ValueError("force only for a local pairing")
        left = frozenset(e for e in m if e[1] < k)
        right = frozenset(e for e in m if e[0] >= k)
        ends = sorted(b for a, b in cross)
        fake = frozenset(pair(*ends[j:j+2]) for j in range(0, len(ends), 2))
        nr = strip(k, hi, right | fake)
        rp = dict(list(right) + [(b, a) for a, b in right])
        np = dict(list(nr) + [(b, a) for a, b in nr])
        toleft = {b: a for a, b in cross}
        induced = set()
        for v in ends:
            w = np[v]
            while w in rp:
                w = np[rp[w]]
            induced.add(pair(toleft[v], toleft[w]))
        nl = strip(lo, k, left | induced)
        return nl | nr
    last = hi - 6
    right = frozenset(e for e in m if e[0] >= last)
    left = m-right
    for n in cell_completions(right, force, last):
        for e in sorted(n):
            f = (e[0]-6, e[1]-6)
            if e == force or f in left:
                continue
            nl = strip(lo, last, left, f)
            links = {(e[0]-6, e[0]), (e[1]-6, e[1])}
            return (nl-{f}) | (n-{e}) | links
    raise ValueError("no compatible splice")


# VALIDATION: tests and mutants never edit their own validation or their expected answers.
def check(ok, label):
    if not ok:
        raise ValueError(label)


def quick():
    v = list(range(30))
    g = cellgraph()
    ref = {(a, b) for a, b in combinations(v, 2)
           if a // 6 == b // 6 or (a < 6 and a % 6 == b % 6)}
    check(g == ref and len(g) == 99, "G edges")
    m = bad_pairing()
    check(perfect(v, m) and m <= g and all(b == (a ^ 1) for a, b in m), "bad pairing")
    for s in range(1, 5):
        cut = [(a, b) for a, b in g if (a // 6 == s) != (b // 6 == s)]
        check(len(cut) == 6 and all(a < 6 and (a, b) not in m for a, b in cut), "leaf cut")
    check(viable([1, 1, 2, 2, 3, 3, 4, 4]), "positive port control")
    check(not viable([1, 1, 2, 2, 3, 3, 4, 4, 4]), "odd port control")
    check(not viable([1, 1, 2, 2, 3, 3]), "missing port control")
    check(not viable([0, 0, 1, 2, 3, 4]), "single port control")
    check(len(LOCAL) == len(set(LOCAL)) == 15, "local count")
    check(all(perfect(list(range(6)), p) for p in LOCAL), "local enumeration")
    check(pair(3, 1) == pair(1, 3) == (1, 3), "unordered")
    check(not perfect([0, 1, 2, 3], {(0, 1), (0, 2)}), "overlap control")
    check(not perfect([0, 1], {(0, 1), (1, 1)}), "cardinality control")
    check(not one_cycle([0, 1], {(0, 1)}, {(0, 1)}), "doubled edge control")
    check(not one_cycle(list(range(8)), {(0, 1), (2, 3), (4, 5), (6, 7)},
                        {(0, 2), (1, 3), (4, 6), (5, 7)}), "two cycles control")
    for h in (4, 5, 7):
        seq = spine(h)
        check(len(seq) == len(set(seq)) == 5*h, "spine cardinality")
        check(set(seq) == set(product(range(5), range(h))), "spine image")
        for i in range(5*h):
            s, x = seq[i]
            t, y = seq[(i+1) % (5*h)]
            check((s == t and min((x-y) % h, (y-x) % h) == 1)
                  or (s*t == 0 and s != t and x == y), "spine step")
        for i in range(30*h):
            check(lift(i, seq) == (i % 6, *seq[i // 6]), "lift")
        for a, b in combinations(list(product(range(2), range(5), range(h))), 2):
            x, s, i = a
            y, t, j = b
            diffs = sum([x != y, s != t, i != j])
            expect = diffs == 1 and ((x != y) or (s != t and (s == 0 or t == 0))
                                      or (i != j and abs(i-j) in {1, h-1}))
            check(adjacent(a, b, h) == expect, "product adjacency")
    for q in (1, 2, 3, 4):
        vs = list(range(6*q))
        pg = pathgraph(q)
        check(pg == {(a, b) for a, b in combinations(vs, 2)
                     if a // 6 == b // 6 or b-a == 6}, "strip edges")
        rng = random.Random(q)
        c = frozenset(zip(vs[::2], vs[1::2]))
        for j in range(17):
            f = (6*q-6, 6*q-4) if j == 0 else None
            n = strip(0, len(vs), c, f)
            check(n <= pg and one_cycle(vs, c, n) and (f is None or f in n), "strip completion")
            rng.shuffle(vs)
            c = frozenset(pair(a, b) for a, b in zip(vs[::2], vs[1::2]))
    return True


def graph_baseline(vs, g):
    allm = list(matchings(vs))
    inside = [n for n in allm if n <= g]
    bad = sum(not any(one_cycle(vs, m, n) for n in inside) for m in allm)
    return len(allm), len(inside), bad


def alternating(vs, g, m):
    from functools import lru_cache
    nbr = {v: [] for v in vs}
    mate = {}
    for a, b in m:
        mate[a], mate[b] = b, a
    for a, b in g-m:
        nbr[a].append(b)
        nbr[b].append(a)
    root = vs[0]
    @lru_cache(None)
    def extend(v, remain):
        if remain == 0:
            return root in nbr[v]
        for x in nbr[v]:
            if remain & (1 << x):
                y = mate[x]
                if extend(y, remain ^ (1 << x) ^ (1 << y)):
                    return True
        return False
    full = (1 << len(vs))-1
    return extend(mate[root], full ^ (1 << root) ^ (1 << mate[root]))


def product_probes():
    small = list(matchings(list(range(4))))
    top = set(combinations(range(4), 2))
    for h in (4, 6, 8):
        base = {(j, j+1) for j in range(h-1)}
        if h != 4:
            base.add((0, h-1))
        for label, f in (("C4", top-{(0, 2), (1, 3)}), ("K4", top)):
            n = 4*h
            vs = list(range(n))
            g = {(x+4*j, y+4*j) for x, y in f for j in range(h)}
            g.update((4*j+x, 4*k+x) for j, k in base for x in range(4))
            rng = random.Random(202612 + h)
            bad = 0
            for rep in range(42):
                if rep < 21:
                    m = frozenset((4*j+a, 4*j+b) for j in range(h) for a, b in rng.choice(small))
                else:
                    s = vs[:]
                    rng.shuffle(s)
                    m = frozenset(pair(a, b) for a, b in zip(s[::2], s[1::2]))
                bad += int(not alternating(vs, g, m))
            print("product probe", "P4" if h == 4 else "C%d" % h, label, "bad out of 42:", bad)


def external_calibration():
    heawood = {(i, 7+(i+j) % 7) for i in range(7) for j in (0, 1, 3)}
    w = frozenset({(0, 10), (1, 9), (2, 11), (3, 13), (4, 12), (5, 8), (6, 7)})
    v = list(range(14))
    check(perfect(v, w) and not alternating(v, heawood, w), "Heawood counterpairing")
    inside = [m for m in matchings(v) if m <= heawood]
    check(len(inside) == 24 and not any(one_cycle(v, w, n) for n in inside), "Heawood independent")
    v = list(range(20))
    g = set()
    for j in range(5):
        for h in range(2):
            g.add(pair(5*h+j, 5*h+(j+1) % 5))
            g.add(pair(10+5*h+j, 10+5*h+(j+2) % 5))
            for k in range(2):
                g.add(pair(5*h+j, 10+5*k+(j+h*k) % 5))
    ns = [{b for b in v if pair(a, b) in g} for a in v]
    check(len(g) == 40 and all(len(z) == 4 for z in ns), "external graph size")
    check(all(not (ns[a] & ns[b]) for a, b in g), "external no triangle")
    check(all(len(ns[a] & ns[b]) < 2 for a, b in combinations(v, 2)), "external no square")
    check(all(pair(a, (a+1) % 5) in g for a in range(5)), "external pentagon")
    rng = random.Random(520273)
    for _ in range(64):
        s = v[:]
        rng.shuffle(s)
        m = frozenset(pair(a, b) for a, b in zip(s[::2], s[1::2]))
        check(alternating(v, g, m), "external sampled completions")
    print("Heawood: 0/24 matchings complete witness; external 20-vertex graph: girth 5, 64 sampled successes")


def medium():
    nports = sum(viable(list(z)) for z in product(range(5), repeat=6))
    check(nports == 0, "port exhaustive")
    cnt = 0
    for m in LOCAL:
        for f in set(combinations(range(6), 2))-m:
            for prev in LOCAL:
                ok = any(any(e != f and e not in prev for e in n) for n in cell_completions(m, f, 0))
                check(ok, "local port lemma")
                cnt += 1
    v = list(range(12))
    pg = pathgraph(2)
    cnt2 = 0
    for m in matchings(v):
        n = strip(0, 12, m)
        check(n <= pg and one_cycle(v, m, n), "two cells exhaustive")
        cnt2 += 1
    check(cnt == 2700 and cnt2 == 10395, "exhaustive totals")
    print("cut ports: 0/15625; local splices: 2700/2700; two-cell pairings: 10395/10395")
    runs = 0
    edges = 0
    rng = random.Random(8793601)
    for h in (4, 5, 6, 7, 8, 12, 23, 41):
        seq = spine(h)
        size = 30*h
        vs = list(range(size))
        pg = pathgraph(5*h)
        for a, b in pg:
            check(adjacent(lift(a, seq), lift(b, seq), h), "lifted spanning strip")
        edges += len(pg)
        for j in range(8):
            if j < 2:
                c = frozenset((a+i, b+i) for i in range(0, size, 6)
                              for a, b in LOCAL[(j*i + j) % 15])
            else:
                s = vs[:]
                rng.shuffle(s)
                c = frozenset(pair(a, b) for a, b in zip(s[::2], s[1::2]))
            n = strip(0, size, c)
            check(n <= pg and one_cycle(vs, c, n), "large strip")
            runs += 1
    print("lifted strip edges: %d; constructed end-to-end completions: %d" % (edges, runs))
    k = {(a, b) for a in range(3) for b in range(3, 6)}
    cube = {(a, b) for a, b in combinations(range(8), 2) if (a ^ b) in (1, 2, 4)}
    c6 = {pair(i, (i+1) % 6) for i in range(6)}
    pet = {pair(i, (i+1) % 5) for i in range(5)} | {(i, 5+i) for i in range(5)}
    pet.update(pair(5+i, 5+(i+2) % 5) for i in range(5))
    for v, g, label in [(6, k, "K33"), (8, cube, "Q3"), (6, c6, "C6"), (10, pet, "Petersen"),
                        (4, set(combinations(range(4), 2))-{(0, 1)}, "diamond")]:
        print(label, *graph_baseline(list(range(v)), g))


MUTATIONS = [
    ("a < b else", "a > b else"),
    ("for u in e]", "for u in e[:1]]"),
    ("range(1, len(vs))", "range(2, len(vs))"),
    ("len(edges) * 2", "len(edges) * 3"),
    ("== set(vs)", "!= set(vs)"),
    ("if m & n or", "if False or"),
    ("len(seen) == len(vs)", "len(seen) >= 2"),
    ("for s in range(5):", "for s in range(4):"),
    ("combinations(range(6), 2))", "combinations(range(5), 2))"),
    ("edges.update((a, 6*s+a)", "edges.update((a, 6*s+(a+1) % 6)"),
    ("6*s+a+1) for s", "6*s+a+2) for s"),
    ("ports.count(s) >= 2", "ports.count(s) >= 0"),
    ("ports.count(s) % 2 == 0", "ports.count(s) % 2 == 1"),
    ("for s in range(1, 5))", "for s in range(1, 4))"),
    ("out.append((0, i))", "out.append((1, i))"),
    ("if i < 4:", "if i < 3:"),
    ("(i-j) % h", "(i+j) % h"),
    ("for j in range(h))", "for j in range(h-1))"),
    ("clique = a != b", "clique = a == b"),
    ("min(s, t) == 0", "min(s, t) == 1"),
    ("(1, h-1)", "(1, h-2)"),
    ("return (i % 6,)", "return (i % 5,)"),
    ("seq[i // 6]", "seq[i // 7]"),
    ("for i in range(q-1):", "for i in range(q-2):"),
    ("6*i+a+6) for a", "6*i+a+5) for a"),
    ("(e is None or e in n)", "(e is None or e not in n)"),
    ("in m if a < k <= b", "in m if a < k < b"),
    ("toleft = {b: a", "toleft = {b: b"),
    ("return nl | nr", "return nr"),
    ("if e == force or f in left", "if e != force or f in left"),
    ("(e[1]-6, e[1])", "(e[1]-6, e[0])"),
    ("(nl-{f}) | (n-{e})", "nl | (n-{e})"),
]


def mutants():
    src = Path(__file__).read_text(encoding="ascii")
    pre, post = src.split("# VALIDATION:", 1)
    hashes = set()
    with tempfile.TemporaryDirectory() as folder:
        for idx, (before, after) in enumerate(MUTATIONS):
            check(before in pre, "missing mutation target: " + before)
            changed = pre.replace(before, after, 1) + "# VALIDATION:" + post
            check(changed != src and changed not in hashes, "duplicate mutant")
            hashes.add(changed)
            path = Path(folder).joinpath("mutant_%02d.py" % idx)
            path.write_bytes(changed.encode("ascii"))
            ast.parse(path.read_bytes())
            opts = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            proc = subprocess.run([sys.executable, *opts, str(path), "--quick"],
                                  capture_output=True, timeout=15, check=False)
            check(proc.returncode != 0, "survived mutation %d: %s" % (idx, before))
    print("physical semantic mutants killed: %d/%d" % (len(hashes), len(MUTATIONS)))


def source_gates():
    data = Path(__file__).read_bytes()
    data.decode("ascii")
    check(b"\r" not in data and data.endswith(b"\n"), "line endings")
    check(max(map(len, data.splitlines())) <= 115, "line length")
    for node in ast.walk(ast.parse(data)):
        check(not isinstance(node, (ast.Assert, ast.Div)), "forbidden operation")
        check(not isinstance(node, ast.Constant) or not isinstance(node.value, float), "floating point")


if __name__ == "__main__":
    if sys.argv[1:] == ["--quick"]:
        quick()
    elif not sys.argv[1:]:
        source_gates()
        quick()
        mutants()
        medium()
        product_probes()
        external_calibration()
    else:
        raise SystemExit("usage: verifier [--quick]")
