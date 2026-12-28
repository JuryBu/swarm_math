"""Independent finite hostile audit; no manuscript code/data or third-party imports."""
import ast
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
import random
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Disagreement(Exception):
    pass


def test(ok, message):
    if not ok:
        raise Disagreement(message)


def pop(x):
    return bin(x).count("1")


def bits(x):
    while x:
        a = x & -x
        yield a.bit_length() - 1
        x ^= a


def edges(g):
    return {(a, b) for a, row in enumerate(g) for b in bits(row)}


def graph(n, e):
    row = [0] * n
    for a, b in e:
        row[a] |= 1 << b
    return tuple(row)


def transpose(g):
    return graph(len(g), ((b, a) for a, b in edges(g)))


def reached(g, s, keep):
    old = 0
    new = 1 << s
    while new:
        old |= new
        following = 0
        for v in bits(new):
            following |= g[v]
        new = following & keep & ~old  # m01
    return old  # m02


def strongly(g, t, k):
    if k == 0:
        return True
    a = (k & -k).bit_length() - 1
    f = reached(g, a, k) == k  # m03
    b = reached(t, a, k) == k  # m04
    return f and b  # m05


def acyclic(g, subset):
    todo = subset
    while todo:
        sinks = 0
        for i in bits(todo):
            if not (g[i] & todo):  # m06
                sinks |= 1 << i
        if not sinks:
            return False  # m07
        todo ^= sinks
    return True  # m08


def deleted_sets(g, t):
    def grow(s, start):
        yield s
        for i in range(start, len(g)):
            if g[i] & t[i] & s:  # m09
                continue
            nxt = s | (1 << i)
            if acyclic(g, nxt):  # m10
                yield from grow(nxt, i + 1)
    return grow(0, 0)


@lru_cache(maxsize=32768)
def robust(g):
    t = transpose(g)
    full = (1 << len(g)) - 1
    return all(strongly(g, t, full ^ s) for s in deleted_sets(g, t))  # m11


def erase_bit(x, v):
    low = (1 << v) - 1
    return (x & low) | ((x >> (v + 1)) << v)  # m12


def bypass(g, v):
    rows = []
    for i, a in enumerate(g):
        if i == v:
            continue
        nc = g[v] if a & (1 << v) else 0  # m13
        joined = (a | nc) & ~(1 << i)  # m14
        rows.append(erase_bit(joined, v))
    return tuple(rows)


def identify(g, u, v):
    rows = []
    for i, a in enumerate(g):
        if i == v:
            continue
        r = a | (g[v] if i == u else 0)  # m15
        if r & (1 << v):
            r |= 1 << u  # m16
        if i == u:
            r &= ~(1 << u)  # m17
        rows.append(erase_bit(r, v))
    return tuple(rows)


def ident_loss(g, t, u, v):
    same_out = pop(g[u] & g[v])  # m18
    same_in = pop(t[u] & t[v])  # m19
    return 1 + same_out + same_in  # m20


def by_loss(g, t, v):
    inserted = 0
    for u in bits(t[v]):  # m21
        gaps = g[v] & ~g[u] & ~(1 << u)  # m22
        inserted += pop(gaps)
    return pop(g[v]) + pop(t[v]) - inserted  # m23


def ops(g):
    t = transpose(g)
    for u in range(len(g)):
        yield by_loss(g, t, u), bypass(g, u)
        for v in bits(g[u] & ~t[u]):  # m24
            yield ident_loss(g, t, u, v), identify(g, u, v)


def bare(g, u):
    n = len(g)
    e = edges(g)
    return {(a, b) for a in range(n) for b in range(n)
            if a != b and a != u and b != u and (a, u) in e and (u, b) in e}


def remap(g, u, v=None):
    e = edges(g)
    if v is None:
        f = {(a, b) for a, b in e if a != u and b != u} | bare(g, u)
        ix = {i: j for j, i in enumerate(i for i in range(len(g)) if i != u)}
    else:
        f = e
        ix = {i: j for j, i in enumerate(i for i in range(len(g)) if i != v)}
        ix[v] = ix[u]
    return graph(len(g) - 1, {(ix[a], ix[b]) for a, b in f if ix[a] != ix[b]})


def closure(g, s):
    p = {(a, b) for a, b in edges(g) if a in s and b in s}
    for mid in sorted(s):
        p |= {(a, b) for a in s for b in s if (a, mid) in p and (mid, b) in p}
    return p


def differential(g):
    t = transpose(g)
    n = len(g)
    full = (1 << n) - 1
    subsets = set()
    ok = True
    for k in range(full + 1):
        s = set(bits(k))
        c = closure(g, s)
        dag = not any(a == b for a, b in c)
        st = all((a, b) in c for a in s for b in s if a != b)
        test(dag == acyclic(g, k), "DAG versus nonempty-path diagonal")
        test(st == strongly(g, t, k), "strong versus all ordered pairs")
        for v in s:
            target = {b for a, b in c if a == v} | {v}
            test(set(bits(reached(g, v, k))) == target, "BFS reachability set")
        if dag:
            subsets.add(k)
        if not st and acyclic(g, full ^ k):
            ok = False
    test(subsets == set(deleted_sets(g, t)), "enumeration of induced DAGs")
    test(ok == robust(g), "separator versus subset complement")
    expected = []
    m = len(edges(g))
    for u in range(n):
        q = remap(g, u)
        test(q == bypass(g, u), "shortcut arc set")
        expected.append((m - len(edges(q)), q))
        for v in range(n):
            if (u, v) in edges(g) and (v, u) not in edges(g):
                q = remap(g, u, v)
                test(q == identify(g, u, v), "image arc set")
                expected.append((m - len(edges(q)), q))
    test(expected == list(ops(g)), "eligible operations, arc counts and image")


def wheel(n):
    hub = n - 1
    spokes = {(i, hub) for i in range(hub)}  # m25
    spokes |= {(hub, i) for i in range(hub)}  # m26
    rim = {(i, (i + 1) % hub) for i in range(hub)}  # m27
    return graph(n, spokes | rim)


def account(g, x):
    t = transpose(g)
    n = len(g)
    two = {v for v in range(n) if pop(t[v]) == 2}
    zero = {v for v in two if not t[v] & g[v]}  # m28
    tri = {v for v in two if t[v] & g[v] == t[v]}  # m29
    test(two == zero | tri and not (zero & tri), "X,T partition")
    h = set(range(n)) - zero
    hm = sum(1 << i for i in h)
    test(len(h) >= 4, "order H")
    test(strongly(g, t, hm), "H strong")
    for u in h:
        test(strongly(g, t, hm ^ (1 << u)), "H-u strong")
        test(not acyclic(g, g[u] & hm), "H out-neighborhood cyclic")
        test(acyclic(g, (x ^ hm) | (1 << u)), "X plus one DAG")
    loads = Counter()
    for z in sorted(zero):
        test(not (g[z] & ~hm), "X independent")
        parents = tuple(bits(t[z]))
        a, b = parents
        test(b in bits(g[a] & t[a]), "predecessor digon")
        cand = []
        for u in parents:
            test(not (g[u] & g[z]), "no common target")
            if pop(g[u] & hm) >= 3:  # m30
                cand.append(u)
        test(bool(cand), "eligible payer")
        loads[max(cand)] += 1
    for v in tri:
        p = g[v] & ~t[v]  # m31
        gaps = bare(g, v) - edges(g)
        ztargets = set(bits(p)) & zero  # m32
        for z in ztargets:
            test(bool(t[z] & t[v]), "shortcut already present")
        test(len(gaps) <= 2 * pop(p) - len(ztargets), "shortcut upper")
        test(by_loss(g, t, v) >= 4 - pop(p & hm), "T loss bound")
        test(pop(g[v] & hm) >= 4, "T residual fourth arc")
    for u in range(n):
        cost = loads[u] + int(u in tri)  # m33
        test(loads[u] <= pop(g[u] & ~hm), "distinct funding arcs")
        test(cost <= max(0, pop(g[u]) - 3), "per-payer budget")
    excess = sum(max(0, pop(r) - 3) for r in g)  # m34
    test(excess >= len(two), "global orientation budget")
    return len(zero), len(tri), sum(loads.values()), sum(loads[u] for u in tri), excess


def square(k, extra):
    # Bidirected square of a cycle; attach T then X copies with common payer T.
    e = {(i, (i + j) % k) for i in range(k) for j in (-2, -1, 1, 2)}  # m35
    v = k
    for a in (0, 1):
        e.add((a, v))  # m36
        e.add((v, a))  # m37
    e.update([(v, 7), (v, 10)])  # m38
    for z in range(k + 1, k + 1 + extra):
        e.update([(0, z), (v, z), (z, 4), (z, 5)])  # m39
    return graph(k + 1 + extra, e)


def probes():
    for i in range(64):
        g = graph(3, (e for j, e in enumerate((a, b) for a in range(3) for b in range(3) if a != b)
                      if i & (1 << j)))
        differential(g)
    for n in range(3, 7):
        g = wheel(n)
        differential(g)
        hub = n - 1
        test(g[hub] == (1 << hub) - 1 and all(i in bits(g[hub]) for i in range(hub)), "hub out")
        test(all(hub in bits(g[i]) for i in range(hub)), "hub in")
        test(all((i + 1) % hub in bits(g[i]) for i in range(hub)), "oriented rim")
        test(len(edges(g)) == 3 * n - 3 and robust(g), "wheel sharp bound")
    for k in (13, 16):
        g = square(k, 2)
        test(len(g) == k + 3, "gadget order")
        test(max(v for v, _ in ops(g)) <= 2, "irreducibility of stress fixture")
        got = account(g, (1 << len(g)) - 1)
        test(got[:4] == (2, 1, 2, 2), "X and T simultaneous charges")
        test(got[4] == sum(max(0, len([1 for a, b in edges(g) if a == u]) - 3)
                            for u in range(len(g))), "independent excess")


def check_case(g, stats):
    stats["cases"] += 1
    if not robust(g):
        return
    stats["robust"] += 1
    t = transpose(g)
    n = len(g)
    m = len(edges(g))
    test(all(not acyclic(g, r) for r in g + t), "neighborhoods")
    test(m >= 3 * n - 3, "main bound")
    choices = []
    for loss, q in ops(g):
        stats["ops"] += 1
        test(not any(a == b for a, b in edges(q)) and len(q) == n - 1, "simple image")
        test(loss == m - len(edges(q)), "net arc count")
        test(robust(q), "closure of robustness")
        choices.append(loss)
    if max(choices) < 3 and n >= 4:
        stats["red"] += 1
        for a in (g, t):
            z, v, _, both, _ = account(a, (1 << n) - 1)
            stats["X"] += z
            stats["T"] += v
            stats["mixed"] += both
        test(m >= 3 * n, "reduced bound")
    if m == 3 * n - 3:
        stats["tight"] += 1
        if n >= 4:
            test(max(choices) == 3, "exact equality descent")


def iso_reps(n):
    width = n - 1
    limit = 1 << width
    perms = list(permutations(range(n)))
    values = []
    for perm in perms:
        table = []
        for i in range(n):
            js = [j for j in range(n) if j != i]
            spots = []
            for j in js:
                a, b = perm[i], perm[j]
                spots.append(1 << (width * a + b - int(b > a)))
            table.append([sum(spots[k] for k in bits(m)) for m in range(limit)])
        values.append(table)
    seen = bytearray(1 << (n * width))
    for i in range(len(seen)):
        if seen[i]:
            continue
        rows = [(i >> (width * j)) % limit for j in range(n)]
        for table in values:
            seen[sum(row[m] for row, m in zip(table, rows))] = 1
        yield tuple((m & ((1 << j) - 1)) | ((m >> j) << (j + 1)) for j, m in enumerate(rows))


def low_six():
    # Every six-vertex robust D of size <=15 has an indegree-two vertex v:
    # degree <=1 fails the empty or a singleton deletion; average <=15:6.
    # D-v must be strong. Enumerate ALL its 5-vertex isomorphism types and
    # ALL choices of two incoming arcs to v, plus every possible outgoing set.
    # Necessary degree filter only eliminates empty/singleton deletion failures.
    seen = tested = tight = 0
    shapes = set()
    for h in iso_reps(5):
        t = transpose(h)
        m = len(edges(h))
        if m > 11 or not strongly(h, t, 31):
            continue
        for pair in combinations(range(5), 2):
            base = tuple(h[i] | (32 if i in pair else 0) for i in range(5))
            if any(pop(r) < 2 for r in base):
                continue
            for out in range(32):
                size = m + 2 + pop(out)
                if pop(out) < 2 or size > 15:
                    continue
                if any(pop(t[i]) + ((out >> i) & 1) < 2 for i in range(5)):
                    continue
                seen += 1
                g = base + (out,)
                if size <= 14:
                    tested += 1
                if robust(g):
                    test(size == 15, "complete n=6 sparse counterexample search")
                    tight += 1
                    shapes.add(tuple(sorted((pop(r), pop(s)) for r, s in zip(g, transpose(g)))))
    test(tight > 0, "not a vacuous equality scan")
    print("complete n6 <=15: extensions", seen, "below15", tested, "tight marked hits", tight)
    print("tight n6 degree-pair signatures", sorted(shapes))


def sixth():
    all_arcs = [(a, b) for a in range(6) for b in range(6) if a != b]
    # Exhaust exactly these ten optional rim chords; then sample labelled general digraphs.
    w = wheel(6)
    optional = [(i, (i + d) % 5) for i in range(5) for d in (2, 3)]
    for s in range(1024):
        yield graph(6, edges(w) | {optional[i] for i in bits(s)})
    rng = random.Random(5703)
    for cutoff in (1, 2, 3, 4):
        for _ in range(512):
            yield graph(6, [e for e in all_arcs if rng.randrange(5) < cutoff])


def wheels():
    for n in range(3, 13):
        g = wheel(n)
        test(robust(g) and len(edges(g)) == 3 * (n - 1), "family sharp")
        for e in sorted(edges(g)):
            test(not robust(graph(n, edges(g) - {e})), "arc-critical wheel")
        for i in range(n - 1):
            h = tuple(erase_bit(r, i) for j, r in enumerate(g) if i != j)
            test(not robust(h) if n > 3 else robust(h), "delete rim vertex")
            if n >= 4:
                test(robust(bypass(g, i)), "bypass rim")
                test(len(edges(bypass(g, i))) == 3 * (n - 2), "wheel descent")
        h = tuple(r & ~(1 << (n - 1)) for r in g[:-1])
        test(not robust(h) if n > 3 else robust(h), "delete hub")


MUT = [
    ("& ~old", "& ~old & old"), ("return old", "return old & ~keep"),
    ("== k", "!= k"), ("== k", "!= k"), ("and b", "or b"),
    ("not (g[i] & todo)", "g[i] & todo"), ("False", "True"), ("True", "False"),
    ("g[i] & t[i]", "g[i] | t[i]"), ("if acyclic", "if not acyclic"),
    ("full ^ s", "s"), ("x >> (v + 1)", "x >> v"), ("g[v] if", "0 if"),
    ("& ~(1 << i)", "& ~(1 << v)"), ("a | (g[v]", "a & (g[v]"), ("1 << u", "1 << v"),
    ("~(1 << u)", "~(1 << v)"), ("g[u] & g[v]", "g[u] | g[v]"),
    ("t[u] & t[v]", "t[u] | t[v]"), ("1 + same_out", "2 + same_out"),
    ("bits(t[v])", "bits(g[v])"), ("& ~(1 << u)", "& ~(1 << v)"), ("- inserted", "+ inserted"),
    ("g[u] & ~t[u]", "g[u] & t[u]"), ("(i, hub)", "(hub, i)"), ("(hub, i)", "(i, hub)"),
    ("(i + 1)", "(i - 1)"), ("if not t[v]", "if t[v]"), ("== t[v]", "!= t[v]"),
    (">= 3", ">= 8"), ("& ~t[v]", "& t[v]"), ("& zero", "| zero"),
    ("int(u in tri)", "int(u in tri) + 2"), ("pop(r) - 3", "pop(r) - 4"),
    ("-2, -1, 1, 2", "-2, -1, 1"), ("(a, v)", "(v, a)"), ("(v, a)", "(a, v)"),
    ("(v, 10)", "(10, v)"), ("(v, z)", "(z, v)"),
    ("r |= 1 << u", "r &= 1 << u"), ("1 + same_out + same_in", "1 + max(same_out, same_in)"),
    ("if a & (1 << v)", "if not a & (1 << v)"), ("same_out + same_in", "same_out - same_in"),
    ("(a | nc)", "(a ^ nc)"), ("(g[u] & g[v])", "(g[u] ^ g[v])")
]
EXTRA = [16, 20, 13, 20, 14, 18]


def mutations():
    path = Path(__file__)
    src = path.read_bytes()
    test(src.isascii() and b"\r" not in src and not src.startswith(b"#!"), "source bytes")
    test(max(map(len, src.splitlines())) <= 115, "line width")
    for obj in ast.walk(ast.parse(src)):
        test(not isinstance(obj, (ast.Assert, ast.Div)), "forbidden node")
        test(not (isinstance(obj, ast.Constant) and isinstance(obj.value, float)), "float literal")
    lines = src.decode("ascii").splitlines(True)
    seen = set()
    forpos = list(range(1, 40)) + EXTRA
    test(len(forpos) == len(MUT), "mutation matrix")
    with tempfile.TemporaryDirectory() as d:
        for run, ((before, after), pos) in enumerate(zip(MUT, forpos), 1):
            mark = "# m%02d" % pos
            idx, = [i for i, s in enumerate(lines) if s.rstrip().endswith(mark)]
            test(lines[idx].count(before) == 1, "patch anchor %d" % run)
            mod = list(lines)
            mod[idx] = mod[idx].replace(before, after)
            change = (idx, mod[idx])
            test(change not in seen, "duplicate physical edit")
            seen.add(change)
            f = Path(d, "variant_%02d.py" % run)
            f.write_bytes("".join(mod).encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            r = subprocess.run([sys.executable] + flags + [str(f), "--probe"], capture_output=True, timeout=45)
            test(r.returncode == 23 and r.stdout.startswith(b"REFUSED:") and not r.stderr,
                 "mutation survived or crashed %d %r %r" % (run, r.stdout[:200], r.stderr[:200]))
    return len(seen)


def main():
    probes()
    if sys.argv[1:] == ["--probe"]:
        print("probe passed")
        return
    wheels()
    for n in (3, 4, 5, 6):
        stats = Counter()
        for g in (iso_reps(n) if n < 6 else sixth()):
            check_case(g, stats)
        test(stats["cases"] == {3: 16, 4: 218, 5: 9608, 6: 3072}[n], "scope")
        print("n", n, sorted(stats.items()))
    low_six()
    for k, copies in ((13, 1), (13, 2), (16, 2)):
        g = square(k, copies)
        stats = Counter()
        check_case(g, stats)
        test(stats["red"] == 1 and stats["mixed"] >= copies, "nonvacuous reduced witness")
        print("stress", k, copies, sorted(stats.items()))
    print("wheel orders 3..12; all single arc deletions, hub/rim vertex deletions, rim bypasses")
    print("physical single-line refusals", mutations())
    print("PASS")


if __name__ == "__main__":
    try:
        main()
    except Disagreement as exc:
        print("REFUSED:", exc)
        sys.exit(23)
