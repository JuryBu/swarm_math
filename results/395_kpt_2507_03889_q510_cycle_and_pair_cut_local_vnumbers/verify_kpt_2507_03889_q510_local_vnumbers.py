"""Exact column-graded separator ranks. Run without arguments, or with --mutate."""
import itertools
import subprocess
import sys
import tempfile
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class BadMath(Exception):
    pass


def check(ok, why):
    if not ok:
        raise BadMath(why)


def bits(s):
    return tuple(i for i in range(s.bit_length()) if s & (1 << i))


def subsets(s):
    a = s
    while True:
        yield a
        if not a:
            return
        a = (a - 1) & s


def graph(n, edges):
    g = [0] * n
    for i, j in edges:
        g[i] |= 1 << j
        g[j] |= 1 << i
    return tuple(g)


def ring(n):
    return [(i, (i + 1) % n) for i in range(n)]


@lru_cache(None)
def parts(g, s):
    ans = []
    while s:
        block = s & -s
        todo = block
        while todo:
            v = todo & -todo
            todo ^= v
            new = g[v.bit_length() - 1] & s & ~block
            block |= new
            todo |= new
        ans.append(block)
        s ^= block
    return tuple(ans)


def cuts(g):
    full = (1 << len(g)) - 1
    return {t: parts(g, full ^ t) for t in range(full + 1)
            if all(len(parts(g, (full ^ t) | (1 << v))) < len(parts(g, full ^ t)) for v in bits(t))}


def finer(p, q):
    return all(any(a & b == a for b in q) for a in p)


def restriction(comps, atoms):
    return tuple(sorted(h for h in (sum(1 << j for j, a in enumerate(atoms) if a & b)
                                     for b in comps) if h))


def profiles(g, table, t):
    # One base is one support (or several mathematically identical supports).
    ans = set()
    for a in subsets(((1 << len(g)) - 1) ^ t):
        atoms = parts(g, a)
        target = restriction(table[t], atoms)
        others = {restriction(c, atoms) for u, c in table.items() if u != t and not u & a}
        if any(finer(q, target) for q in others):
            continue
        strong = tuple(sorted(q for q in others if not any(q != r and finer(r, q) for r in others)))
        base = tuple(len(bits(h)) for h in atoms)
        ans.add((base, target, strong))
    return tuple(sorted(ans))


def extensions(base, extra):
    if extra < 0:
        return
    if not base:
        if extra == 0:
            yield ()
        return
    for i in range(extra + 1):
        for tail in extensions(base[1:], extra - i):
            yield (base[0] + i,) + tail


def rank(rows, p):
    piv = {}
    for source in rows:
        if p:
            row = {j: w % p for j, w in source.items() if w % p}
        else:
            row = {j: Fraction(w) for j, w in source.items() if w}
        while row:
            a = min(row)
            c = row[a]
            if a not in piv:
                scale = pow(c, -1, p) if p else Fraction(1, c)
                piv[a] = {j: (w * scale) % p if p else w * scale for j, w in row.items()}
                break
            for j, val in piv[a].items():
                w = row.get(j, 0) - c * val
                if p:
                    w %= p
                if w:
                    row[j] = w
                else:
                    row.pop(j, None)
    return len(piv)


def rows_for(columns, maps):
    rows = []
    for q in maps:
        classes = defaultdict(dict)
        groups = [bits(h) for h in q]
        for j, col in enumerate(columns):
            key = tuple(sum(col[i] for i in group) for group in groups)
            classes[key][j] = 1
        rows.extend(classes.values())
    return rows


@lru_cache(None)
def dimension(d, target, competitors, p):
    # Column bases are x-counts within each connected component of the support.
    blocks = defaultdict(list)
    for col in itertools.product(*(range(a + 1) for a in d)):
        blocks[sum(col)].append(col)
    delta = 0
    for cols in blocks.values():
        other = rows_for(cols, competitors)
        combined = other + rows_for(cols, (target,))
        delta += rank(combined, p) - rank(other, p)
    return delta


def algebra(g, table, t, p):
    pairs = profiles(g, table, t)
    for k in range(2 * len(g) + 1):
        for base, target, competitors in pairs:
            for d in extensions(base, k - sum(base)):
                if dimension(d, target, competitors, p) > 0:
                    return k
    raise BadMath("no separator within search cap")


def merge_sets(g, t, comps):
    return tuple(tuple(i for i, h in enumerate(comps) if h & g[v]) for v in bits(t))


def clique(g, h):
    return all((h ^ (1 << v)) & ~g[v] == 0 for v in bits(h))


def admissible(g, h, a, ports):
    if not a:
        return not ports and clique(g, h)
    if len(parts(g, a)) != 1 or not all(a & b for b in ports):
        return False
    return all(g[v] & a for v in bits(h ^ a))


def pair_formula(g, t, comps):
    labels = merge_sets(g, t, comps)
    if any(len(e) != 2 for e in labels):
        return None
    unique = set(labels)
    total = 0
    for i, h in enumerate(comps):
        ports = tuple(g[v] & h for v in bits(t) if g[v] & h)
        cover = min(len(bits(a)) for a in subsets(h) if admissible(g, h, a, ports))
        valence = sum(i in e for e in unique)
        total += max(cover, valence)
    return total


def single_formula(g, v, comps):
    plain, premium = [], []
    for h in comps:
        old = min(len(bits(a)) for a in subsets(h) if admissible(g, h, a, ()))
        plain.append(old)
        port = g[v] & h
        if port:
            new = min(len(bits(a)) for a in subsets(h) if admissible(g, h, a, (port,)))
            premium.append(new - old)
    return sum(plain) + sum(sorted(premium)[:2])


def cycle_formula(n, t, comps):
    s = len(bits(t))
    if s <= 2:
        return n - 2
    return n - s + sum(len(bits(h)) == 1 for h in comps)


def spectrum(n):
    if n in (4, 5):
        return {n - 2}
    if n == 6:
        return {4, 6}
    return set(range(n - n // 3, n + 1 - n % 2))


def examples():
    yield "star", graph(4, [(0, 1), (0, 2), (0, 3)])
    yield "theta", graph(5, [(i, j) for i in (0, 1) for j in (2, 3, 4)])
    for n in (4, 5, 6):
        yield "whisker" + str(n), graph(n + 1, ring(n) + [(0, n)])
    yield "cactus", graph(7, ring(4) + [(0, 4), (4, 5), (5, 6), (6, 0)])
    yield "three-arm-cactus", graph(8, ring(4) + [(0, 4), (4, 5), (5, 6), (6, 0), (0, 7)])
    yield "disjoint", graph(6, [(0, 1), (1, 2), (2, 3), (4, 5)])


def arithmetic_tests():
    check(bits(10) == (1, 3), "bits")
    check(set(subsets(10)) == {0, 2, 8, 10}, "subsets")
    c = graph(4, ring(4))
    check(c == (10, 5, 10, 5), "adjacency")
    check(parts(c, 5) == (1, 4) and parts(c, 7) == (7,), "components")
    check(set(cuts(c)) == {0, 5, 10}, "cut sets")
    check(finer((1, 2, 4), (3, 4)) and not finer((3, 4), (1, 2, 4)), "refinement")
    check(restriction((9, 2, 4), (1, 2, 8)) == (2, 5), "restriction")
    check(sorted(extensions((1, 2), 2)) == [(1, 4), (2, 3), (3, 2)], "degree fibers")
    check(list(extensions((), 0)) == [()] and list(extensions((), 1)) == [], "empty degree")
    # Nonunimodular rank cases exercise reduction over all three fields.
    a = [{0: 1, 1: 1}, {0: 1, 1: -1}, {0: 2, 1: 2}]
    b = [{0: 3, 1: 1}, {0: 6, 1: 3}, {0: 9, 1: 4}]
    crows = [{0: 2, 1: 3}, {0: 4, 1: 6}, {0: 1, 1: 2}]
    for p, ra, rb in ((0, 2, 2), (2, 1, 2), (3, 2, 1)):
        check(rank(a, p) == ra and rank(b, p) == rb and rank(crows, p) == 2, "field ranks")
        check(rank([{0: 3, 1: 6}, {0: 2, 1: 4}], p) == 1, "scaled pivot")
        check(dimension((2, 1), (1, 2), ((3,),), p) == 2, "single diagonal")
        check(dimension((1, 1, 1), (1, 2, 4), ((7,),), p) == 4, "triple diagonal")
        check(dimension((1, 1, 1), (1, 2, 4), ((3, 4), (5, 2), (1, 6)), p) == 0, "triangle")
        check(dimension((2, 2, 2), (1, 2, 4), ((3, 4), (5, 2), (1, 6)), p) == 1, "triangle tight")
    check(rows_for([(0, 1), (1, 0)], ((3,),)) == [{0: 1, 1: 1}], "sum projection")
    check(merge_sets(c, 5, (2, 8)) == ((0, 1), (0, 1)), "parallel labels")
    check(clique(c, 3) and not clique(c, 5), "cliques")
    check(admissible(c, 7, 2, ()) and not admissible(c, 7, 1, ()), "domination")
    check(not admissible(c, 7, 2, (1,)) and not admissible(c, 7, 5, ()), "ports and connectivity")
    check(admissible(c, 3, 0, ()) and not admissible(c, 5, 0, ()), "inactive complete block")
    check(cycle_formula(8, 85, (2, 8, 32, 128)) == 8, "alternating")
    check(cycle_formula(4, 5, (2, 8)) == 2, "two runs")
    check(spectrum(5) == {3} and spectrum(6) == {4, 6}
          and spectrum(9) == {6, 7, 8} and spectrum(10) == {7, 8, 9, 10}, "spectra")
    for n in (4, 6, 7):
        g = graph(n, ring(n))
        table = cuts(g)
        for t, comps in table.items():
            answer = cycle_formula(n, t, comps)
            check(pair_formula(g, t, comps) == answer, "cover or valence")
            check(algebra(g, table, t, 2) == answer, "exact local degree")
    star = graph(4, [(0, 1), (0, 2), (0, 3)])
    check(single_formula(star, 0, (2, 4, 8)) == 2, "select two arms")
    wedge = graph(8, ring(4) + [(0, 4), (4, 5), (5, 6), (6, 0), (0, 7)])
    check(single_formula(wedge, 0, (14, 112, 128)) == 4, "single-cut port premiums")


def mixed_checks():
    # Small direction rings. Face bit masks are visible restored-vertex mergers.
    for lower, faces, expected in (
            ((1, 1, 1), (3, 5, 6, 7), 6),
            ((1, 1, 1, 1, 1), (3, 12, 21), 6),
            ((1, 1, 1, 1, 1), (3, 12, 21, 29), 6),
            ((1, 1, 1, 1, 1, 1), (7, 56), 6)):
        ident = tuple(1 << i for i in range(len(lower)))
        pairs = set(e for e in faces if len(bits(e)) == 2)
        high = set(faces) - pairs
        high = {h for h in high if not any((j & h) == j for j in set(faces) - {h})}
        check(all(not a & b for a, b in itertools.combinations(high, 2)), "disjoint residual example")
        q = tuple(sum(bool(i & e) for e in pairs) for i in ident)
        hstar = tuple(max(a, b) for a, b in zip(lower, q))
        free = sum(i for i, a, b in zip(ident, q, hstar) if b > a)
        deficit = sum(max(0, 2 - len(bits(free & e))) for e in high)
        estimate = sum(hstar) + deficit
        check(estimate == expected, "mixed-arity cost")
        comps = tuple(tuple(sorted([e] + [i for i in ident if not i & e])) for e in faces)
        for p in (0, 2, 3):
            for total in range(sum(lower), expected + 1):
                hits = any(dimension(d, ident, comps, p) > 0 for d in extensions(lower, total - sum(lower)))
                check(hits == (total == expected), "residual diagonal degree")


def audit_visible_supports():
    # Independent raw column matrices: do not contract connected support pieces.
    trials = 0
    n = 4
    edges = tuple(itertools.combinations(range(n), 2))
    for mask in range(1 << len(edges)):
        g = graph(n, [edges[i] for i in bits(mask)])
        table = cuts(g)
        for t, comps in table.items():
            for alph in itertools.product(range(3), repeat=n):
                a = sum(1 << i for i, x in enumerate(alph) if x)
                if t & a:
                    continue
                atoms = tuple(1 << i for i in bits(a))
                target = restriction(comps, atoms)
                others = tuple(sorted({restriction(c, atoms) for u, c in table.items() if not u & a and t != u}))
                raw_d = tuple(alph[i] for i in bits(a))
                live = tuple(h for h in comps if h & a)
                reduced_d = tuple(sum(alph[i] for i in bits(h)) for h in live)
                ident = tuple(1 << i for i in range(len(live)))
                allowed = all(admissible(g, h, a & h, ()) for h in comps)
                faces = set()
                for v in bits(t):
                    h = sum(1 << i for i, block in enumerate(live) if block & a & g[v])
                    allowed = allowed and len(bits(h)) >= 2
                    faces.add(tuple(sorted([h] + [i for i in ident if not i & h])))
                for p in (0, 2, 3):
                    actual = dimension(raw_d, target, others, p)
                    rhs = dimension(reduced_d, ident, tuple(sorted(faces)), p) if allowed else 0
                    check(actual == rhs, ("support criterion", mask, t, alph, p, actual, rhs))
                    trials += 1
    print("all labeled four-vertex graphs, graded visible-arm checks", trials, flush=True)


def run():
    arithmetic_tests()
    mixed_checks()
    audit_visible_supports()
    for n in range(4, 10):
        g = graph(n, ring(n))
        table = cuts(g)
        actual = set()
        for t, comps in table.items():
            expect = cycle_formula(n, t, comps)
            check(pair_formula(g, t, comps) == expect, "cycle as a pair cut")
            for p in (0, 2, 3):
                check(algebra(g, table, t, p) == expect, ("cycle", n, t, p))
            actual.add(expect)
        check(actual == spectrum(n), "spectrum oracle")
        check(min(actual) == min(n - 2, (2 * n + 2) // 3), "global")
        print("cycle", n, "primes", len(table), "spectrum", sorted(actual), flush=True)
    for name, g in examples():
        table = cuts(g)
        vals = []
        for t, comps in table.items():
            obs = [algebra(g, table, t, p) for p in (0, 2, 3)]
            check(len(set(obs)) == 1, "field discrepancy")
            pred = pair_formula(g, t, comps)
            if pred is not None:
                check(obs[0] == pred, (name, t, obs, pred))
            if len(bits(t)) == 1:
                check(obs[0] == single_formula(g, bits(t)[0], comps), (name, "single", t))
            vals.append((t, obs[0]))
        if name == "star":
            check(dict(vals) == {0: 1, 1: 2}, "star")
        if name == "theta":
            check(dict(vals) == {0: 2, 3: 2, 28: 2}, "theta")
        if name == "three-arm-cactus":
            check(dict(vals)[1] == 4, "three nonidentical arms")
        print(name, "mask:degree", vals, flush=True)
    print("PASS; exact graded rank cache", dimension.cache_info())


# Physical mutations below replace one expression in the production region only.
MUTATIONS = [
    ("if s & (1 << i)", "if not s & (1 << i)"),
    ("a = (a - 1) & s", "a = 0"),
    ("g[j] |= 1 << i", "g[j] |= 0"),
    ("(i + 1) % n", "(i + 2) % n"),
    ("new = g[v.bit_length() - 1] & s & ~block", "new = 0"),
    ("if all(len(parts(g,", "if any(len(parts(g,"),
    ("< len(parts(g, full ^ t))", "<= len(parts(g, full ^ t))"),
    ("any(a & b == a for b in q)", "any(a & b == b for b in q)"),
    ("if a & b)", "if a == b)"),
    ("if u != t and not u & a", "if not u & a"),
    ("if any(finer(q, target) for q in others):", "if any(finer(target, q) for q in others):"),
    ("base = tuple(len(bits(h)) for h in atoms)", "base = tuple(1 for h in atoms)"),
    ("if extra == 0:", "if extra == 1:"),
    ("yield (base[0] + i,) + tail", "yield (base[0],) + tail"),
    ("if w % p}", "if w % p and j != 0}"),
    ("else w * scale for j, w in row.items()", "else w * scale for j, w in row.items() if j == a"),
    ("w = row.get(j, 0) - c * val", "w = row.get(j, 0) - c * val if j == a else row.get(j, 0)"),
    ("return len(piv)", "return min(len(piv), 1)"),
    ("key = tuple(sum(col[i] for i in group) for group in groups)", "key = tuple(col)"),
    ("classes[key][j] = 1", "classes[key][j] = 0"),
    ("range(a + 1) for a in d", "range(a) for a in d"),
    ("combined = other + rows_for(cols, (target,))", "combined = other"),
    ("delta += rank(combined, p) - rank(other, p)", "delta += rank(combined, p)"),
    ("if dimension(d, target, competitors, p) > 0:", "if dimension(d, target, competitors, p) >= 0:"),
    ("if h & g[v])", "if not h & g[v])"),
    ("(h ^ (1 << v)) & ~g[v] == 0", "(h ^ (1 << v)) & g[v] == 0"),
    ("return not ports and clique(g, h)", "return not ports"),
    ("or not all(a & b for b in ports)", "or False"),
    ("return all(g[v] & a for v in bits(h ^ a))", "return True"),
    ("unique = set(labels)", "unique = labels"),
    ("total += max(cover, valence)", "total += min(cover, valence)"),
    ("premium.append(new - old)", "premium.append(new)"),
    ("sum(sorted(premium)[:2])", "sum(sorted(premium)[:1])"),
    ("if s <= 2:", "if s < 2:"),
    ("return n - s + sum(", "return n - s - sum("),
    ("return {4, 6}", "return {4, 5, 6}"),
    ("n + 1 - n % 2", "n + 1"),
]


def mutate():
    source = Path(__file__).read_text(encoding="ascii")
    original, suffix = source.split("# Physical mutations below", 1)
    with tempfile.TemporaryDirectory() as td:
        for i, (old, new) in enumerate(MUTATIONS, 1):
            check(original.count(old) == 1, ("anchor", i, old))
            child = Path(td).joinpath("variant" + str(i) + ".py")
            child.write_bytes((original.replace(old, new) + "# Physical mutations below" + suffix).encode("ascii"))
            for flags in (["-B", "-S"], ["-B", "-S", "-O"]):
                proc = subprocess.run([sys.executable] + flags + [str(child), "--quick"],
                                      capture_output=True, timeout=60)
                check(proc.returncode == 73 and proc.stderr.startswith(b"MATH REJECT:"),
                      ("survived or invalid", i, flags, proc.returncode, proc.stderr[-400:]))
    print("MATH KILL", len(MUTATIONS), "of", len(MUTATIONS), "in each of two modes")


def main():
    if sys.argv[1:] == ["--mutate"]:
        arithmetic_tests()
        mutate()
    elif sys.argv[1:] == ["--quick"]:
        arithmetic_tests()
    elif not sys.argv[1:]:
        run()
    else:
        raise SystemExit("usage: python verifier.py [--mutate|--quick]")


if __name__ == "__main__":
    try:
        main()
    except BadMath as error:
        print("MATH REJECT:", error, file=sys.stderr)
        sys.exit(73)
