"""Blind reference implementation. No dependencies, inputs, or network; see --mutate."""
import collections
import functools
import itertools
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Disagreement(Exception):
    pass


def eq(actual, expected, checkpoint):
    if actual != expected:
        raise Disagreement("%s: %r != %r" % (checkpoint, actual, expected))


def digits(w):
    return "".join(map(str, w))


def tup(s):
    return tuple(map(int, s))


H5 = tup("22355")
H9 = tup("133466889")
X = tup("562354412")
Y = tup("251463524")


def corners(h):
    # Peel a rise from the RIGHT. Keep original cell labels, not relabelled coordinates.
    cells = {(r, c) for c, n in enumerate(h) for r in range(1, n + 1)}
    result = [0] * len(h)
    while cells:
        bottoms = [max((r for r, j in cells if j == c), default=0) for c in range(len(h))]
        prev = 0
        rises = []
        for c, r in enumerate(bottoms):
            if r > prev:  # @rise
                rises.append((c, r))
            if r:
                prev = r
        c, r = rises[-1]
        result[c] = r
        cells = {(a, b) for a, b in cells if a != r and b != c}  # @peel
    return tuple(result)


def edges(rows):
    return [(i, j) for i, r in enumerate(rows) for j, s in enumerate(rows) if i < j and r > s > 0]  # @edge


def admiss(w, rel):
    return all(w[i] >= w[j] for i, j in rel)  # @dom


def words(w):
    counts = collections.Counter(w)

    def walk(p):
        if len(p) == len(w):
            yield p
        else:
            for v in counts:
                if counts[v]:
                    counts[v] -= 1
                    yield from walk(p + (v,))
                    counts[v] += 1
    return walk(())


def signature(w):
    # Each (prefix, threshold) has a unary count of entries >= threshold.
    # For all words in a comparison the dimensions are identical.
    base = max(w)
    n = len(w)
    a = [0] * base
    ans = 0
    for v in w:
        for t in range(base):
            if v > t:  # @threshold
                a[t] += 1
            ans = (ans << n) | ((1 << a[t]) - 1)  # @unary
    return ans


def lower(a, b):
    return (a & b) == b  # @le


def incl_interval(s, lo, hi):
    return lower(lo, s) and lower(s, hi)  # @bounds


def length(w):
    return sum(v > t for j, v in enumerate(w) for t in w[j + 1:])  # @length


def matrix(vs):
    # Reverse lex of weights is a linear extension (first differing letter is larger below).
    sig = [signature(v) for v in vs]
    return [[int(lower(a, b)) for b in sig] for a in sig]


def invert(z):
    n = len(z)
    # Integer sparse rows of inverse via upper unitriangular back substitution.
    # Independently multiply the resulting inverse on the other side, covering all n*n entries.
    m = [{} for i in range(n)]
    for i in reversed(range(n)):
        eq(sum(z[i][:i]), 0, "triangular")
        eq(z[i][i], 1, "zeta diagonal")
        m[i][i] = 1
        for j in range(i + 1, n):
            if z[i][j]:
                for k, v in m[j].items():
                    m[i][k] = m[i].get(k, 0) - v  # @invert
        m[i] = {k: v for k, v in m[i].items() if v}
    for i, row in enumerate(m):
        test = [0] * n
        for j, v in row.items():
            for k in range(j, n):
                test[k] += v * z[j][k]  # @multiply
        eq(test, [int(i == k) for k in range(n)], "inverse times zeta")
        test = [0] * n
        for j in range(i, n):
            if z[i][j]:
                for k, v in m[j].items():
                    test[k] += v
        eq(test, [int(i == k) for k in range(n)], "zeta times inverse")
    return m


def chains(z, i=0):
    if i + 1 == len(z):
        yield (i,)
    for j in range(i + 1, len(z)):
        if z[i][j] and not any(z[i][k] and z[k][j] for k in range(i + 1, j)):  # @covers
            for tail in chains(z, j):
                yield (i,) + tail


def shell(order):
    for k, f in enumerate(order):
        if k:
            intersections = [f & g for g in order[:k]]
            maximal = {s for s in intersections if not any(s < t for t in intersections)}
            if any(len(s) != len(f) - 1 for s in maximal):  # @shell
                return False
    return True



def km_edges(vs, e, z):
    # Independent literal minimal-disorder test, KM (2.14), Thm 2.18.
    # The restricted set tested is a closed interval, so every intervening word is present.
    idx = {v: i for i, v in enumerate(vs)}
    upperbits = [sum(1 << j for j, b in enumerate(row) if b) for row in z]
    lowerbits = [sum(1 << i for i, row in enumerate(z) if row[j]) for j in range(len(z))]
    actual = {(i, j) for i in range(len(z)) for j in range(i + 1, len(z)) if z[i][j]
              and upperbits[i] & lowerbits[j] == (1 << i) | (1 << j)}
    target = set()
    for wi, w in enumerate(vs):
        for i in range(len(w)):
            for j in range(i + 1, len(w)):
                if w[i] <= w[j] or (i, j) in e:
                    continue
                good = True
                for k in range(i + 1, j):
                    left, right = (i, k) in e, (k, j) in e
                    if left and w[k] > w[j] or right and w[k] < w[i]:
                        good = False
                    if not left and not right and w[j] <= w[k] <= w[i]:
                        good = False
                u = list(w)
                u[i], u[j] = u[j], u[i]
                if good and tuple(u) in idx:
                    target.add((wi, idx[tuple(u)]))
    eq(target == actual, True, "KM theorem 2.18 against direct covers")
    print("KM minimal-disorder covers:", len(actual))


def weak_inv(w):
    return {(i, j) for i, v in enumerate(w) for j, s in enumerate(w) if i < j and v > s}


def conventions():
    # The displayed root-set formula in KM 1.15 vs intended strong order.
    a, b = [refine(tuple(7 - x for x in w)) for w in (X, Y)]
    eq(weak_inv(a) - weak_inv(b), {(3, 5)}, "1.15 literal separating root")
    # Tied comparable sites: a left-coset refinement can be outside P.
    w = (1, 1, 2)
    eq(refine(w), (1, 2, 3), "stable tie")
    s = (2, 1, 3)
    eq(s[0] < s[1], False, "non-dominant refinement exists")
    # Fixed-zero columns cancel from every prefix threshold comparison.
    for u, v in itertools.product(words((0, 1, 2)), repeat=2):
        eq(ascending(u, v), ascending(u[:1] + (0,) + u[1:], v[:1] + (0,) + v[1:]), "sparse columns")


def small():
    r = corners(H5)
    eq(r, tup("21354"), "five corners")
    e = edges(r)
    eq(e, [(0, 1), (3, 4)], "five order")
    weights = [w for w in words(tup("32221")) if admiss(w, e)]
    vs = sorted(weights, reverse=True)
    eq(len(vs), 8, "five cardinality")
    z = matrix(vs)
    for i, a in enumerate(vs):
        for j, b in enumerate(vs):
            grid = a.index(3) <= b.index(3) and a.index(1) >= b.index(1)  # @grid
            eq(z[i][j], grid, "grid coordinates")
    km_edges(vs, e, z)
    m = invert(z)
    eq(m[0][7], -1, "small Mobius")
    weak = [weak_inv(refine(tuple(4 - x for x in w))) for w in vs]
    eq(sum(a <= b for a in weak for b in weak), 21, "literal five order size")
    cs = list(chains(z))
    strings = sorted(tuple(digits(vs[i]) for i in f[1:-1]) for f in cs)
    expect = ["32122 31222 21322", "32122 22132", "22321 22231 22132", "22321 21322"]
    eq(strings, sorted(tuple(s.split()) for s in expect), "maximal chains")
    for keep in (False, True):
        fs = [frozenset(c if keep else c[1:-1]) for c in cs]
        results = [shell(f) for f in itertools.permutations(fs)]
        eq((len(results), sum(results)), (24, 0), "BW facet orders")
    eq(shell((frozenset((1, 2)), frozenset((2, 3)))), True, "shell positive control")
    print("five:", " ".join(map(digits, vs)), "zeta", sum(map(sum, z)), "mu", m[0][7], "shellings 0/24 twice")


def refine(w):
    return tuple(1 + sum(u < v for u in w) + w[:i].count(v) for i, v in enumerate(w))  # @refine


def ascending(a, b):
    return all(u <= v for p in range(1, len(a) + 1)  # @asc
               for u, v in zip(sorted(a[:p]), sorted(b[:p])))


def flip_ranks(w, mask):
    out = list(w)
    for k, v in enumerate((2, 4, 7)):
        if mask >> k & 1:
            i, j = out.index(v), out.index(v + 1)  # @tied
            out[i], out[j] = out[j], out[i]
    return tuple(out)


def swap_sites(w, mask, sites):
    s = list(w)
    for j, i in enumerate(sites):
        if mask >> j & 1:
            s[i], s[i + 1] = s[i + 1], s[i]  # @sites
    return tuple(s)


def parity(d):
    return 1 if d % 2 == 0 else -1  # @parity


def table():
    sites = [i for i, j in edges(corners(H9))]
    eq(sites, [1, 4, 6], "nine sites")
    a, b = [tuple(7 - x for x in w) for w in (X, Y)]
    A, B = refine(a), refine(b)
    eq((digits(A), digits(B)), ("217634598", "729416385"), "standardization")
    eq((length(A), length(B)), (9, 18), "lengths")
    def prefix(w, p):
        return digits(sorted(w[:p]))
    for w, s in [(flip_ranks(A, 7), "3 13 138 1368 12368 123568 1234568 12345689 123456789"),
                 (B, "7 27 279 2479 12479 124679 1234679 12346789 123456789")]:
        eq([prefix(w, i) for i in range(1, 10)], s.split(), "complete prefix profile")
    lines = [[prefix(B, i + 1)] for i in sites]
    sums = []
    totals = []
    masks = []
    for j in range(8):
        c = flip_ranks(A, j)
        eq(ascending(c, B), True, "rank flip below")
        eq(all(c[i] < c[i + 1] for i in sites), True, "rank flip in P")
        eq(length(c), 9 + bin(j).count("1"), "rank flip length")
        ok = 0
        for k, i in enumerate(sites):
            d = swap_sites(c, 1 << k, sites)
            lines[k].append(prefix(d, i + 1))  # @swapprefix
            if ascending(d, B):
                ok |= 1 << k
        current = []
        for mask in range(8):
            d = swap_sites(c, mask, sites)
            inside = ascending(d, B)
            eq(inside, mask & ~ok == 0, "fiber subsets")
            eq(length(d), length(c) + bin(mask).count("1"), "fiber length")
            current.append(parity(length(B) - length(d)) if inside else 0)  # @term
        masks.append(ok)
        totals.append(sum(v != 0 for v in current))
        sums.append(sum(current))
    eq(masks, [7, 4, 1, 0, 2, 0, 0, 0], "E sets")
    eq(totals, [8, 2, 2, 1, 2, 1, 1, 1], "fiber cardinalities")
    eq(sums, [0, 0, 0, -1, 0, -1, -1, 1], "64-term signed rows")
    expected = ["27 27 37 27 37 28 38 28 38",
                "12479 12467 13467 12567 13567 12468 13468 12568 13568",
                "1234679 1234679 1234679 1235679 1235679 1234689 1234689 1235689 1235689"]
    eq(lines, [s.split() for s in expected], "all displayed cells")
    print("prefix table (B then eight fibers):")
    for row in lines:
        print(" ".join(row))
    print("64 terms: E masks", masks, "signed rows", sums, "sum", sum(sums))


def nine():
    r = corners(H9)
    eq(r, tup("132465879"), "nine corners")
    e = edges(r)
    eq(e, [(1, 2), (4, 5), (6, 7)], "nine dominance")
    l, h = signature(X), signature(Y)
    count = good = 0
    result = []
    for w in words(tup("655443221")):
        count += 1
        if admiss(w, e):
            good += 1
            if incl_interval(signature(w), l, h):
                result.append(w)
    vs = sorted(result, reverse=True)
    eq((count, len(vs), vs[0], vs[-1]), (45360, 443, X, Y), "raw interval")
    z = matrix(vs)
    km_edges(vs, e, z)
    m = invert(z)
    eq(m[0].get(len(vs) - 1, 0), -2, "nine Mobius")
    print("nine: all", count, "dominant", good, "interval", len(vs), "zeta", sum(map(sum, z)),
          "mu_nnz", sum(map(len, m)), "mu", m[0][442])
    return vs, z, m


def block(vs, z, m):
    h = H9 + tuple(9 + r for r in H9)  # @height
    r = corners(h)
    r0 = corners(H9)
    eq(r, r0 + tuple(v + 9 for v in r0), "doubled corner placement")
    e = edges(r)
    eq(e, edges(r0) + [(a + 9, b + 9) for a, b in edges(r0)], "no cross-block dominance")
    def join(w, v):
        return w + tuple(x + 6 for x in v)  # @alphabet
    bot, top = join(X, X), join(Y, Y)
    n = len(bot)
    group = tuple(sorted(bot))
    eq(group, tuple(sorted(top)), "product partition")
    eq(set(bot[:9]).isdisjoint(bot[9:]), True, "translated alphabets disjoint")
    # Direct rank-row squeezed DFS, not product enumeration. All possible prefix values are
    # tried from the combined content; analysis at depth 9 records the surviving multiset(s).
    # Enumerate first half; paths with same remaining content/relevant previous letter then
    # have identical continuations, so memoize suffix count without assuming a product.
    low = [tuple(sorted(bot[:i])) for i in range(n + 1)]
    high = [tuple(sorted(top[:i])) for i in range(n + 1)]
    prior = {j: i for i, j in e}
    boundaries = set()

    @functools.lru_cache(None)
    def cont(used, last):
        depth = len(used)
        if depth == n:
            return 1
        remain = collections.Counter(group) - collections.Counter(used)
        total = 0
        for v in remain:
            if depth in prior and (prior[depth] != depth - 1 or last < v):
                continue
            nxt = tuple(sorted(used + (v,)))  # @next
            i = depth + 1
            if all(a >= b >= c for a, b, c in zip(low[i], nxt, high[i])):  # @squeeze
                if i == 9:
                    boundaries.add(nxt)
                total += cont(nxt, v)
        return total
    size = cont((), 0)
    eq(size, 196249, "direct eighteen-letter cardinality")
    eq(boundaries, {tuple(sorted(X))}, "forced boundary from raw constraints")

    # Complete order-factor certificate: compare each factor's all 443^2 order bits twice.
    # At a fixed boundary all second-block prefix rows depend on the fixed first multiset,
    # not its order. Thus each 18-position comparison splits into the two tables below.
    def test_component(items):
        sig = [signature(w) for w in items]
        for i, a in enumerate(sig):
            eq([int(lower(a, b)) for b in sig], z[i], "unabridged component order")
    test_component([join(w, X) for w in vs])
    test_component([join(X, w) for w in vs])
    eq(m[0][442] * m[0][442], 4, "tensor mu")
    print("two blocks: size", size, "boundary", digits(next(iter(boundaries))), "mu 4")


def upper():
    total = 0
    hist = []
    groups = [[(1,)], list(itertools.permutations((1, 2))),
              [a + b for a in itertools.permutations((1, 2)) for b in itertools.permutations((3, 4))],
              list(itertools.permutations((1, 2, 3)))]
    for group in groups:
        cases = collections.Counter()
        for top in group:
            sub = [v for v in group if ascending(v, top)]
            for mask in range(1 << len(sub)):
                u = {v for i, v in enumerate(sub) if mask >> i & 1}
                if any(ascending(v, w) for v in u for w in sub if w not in u):  # @up
                    continue
                s = sum(parity(length(v)) for v in u)
                eq(abs(s) <= 1, True, "upper-set bound")
                cases[s] += 1
        total += sum(cases.values())
        hist.append(sorted(cases.items()))
    counts = [sum(v for k, v in g) for g in hist]
    eq(counts, [2, 5, 14, 29], "all principal upper sets")
    print("upper sets by group (sum: frequency)", hist, "total", total)


def flaglist():
    flags = []
    if sys.flags.dont_write_bytecode:
        flags += ["-B"]
    if sys.flags.no_site:
        flags += ["-S"]
    if sys.flags.optimize:
        flags += ["-" + "O" * sys.flags.optimize]
    return flags



def projection_controls():
    # Independent stress test on the ENTIRE S4, using every comparable pair, not just covers.
    perm = list(itertools.permutations(range(1, 5)))
    def first(w):
        return tuple(sorted(w[:2]) + sorted(w[2:]))  # @pairorder
    P = [w for w in perm if first(w) == w]
    def second(w):
        return refine(tuple((1, 2, 2, 3)[i - 1] for i in w))  # @collapse
    counts = []
    for ambient, F in [(perm, first), (P, second)]:
        fixed = [w for w in ambient if F(w) == w]
        for w in ambient:
            eq(F(w) in ambient and F(F(w)) == F(w) and ascending(F(w), w), True, "projection axioms")
        n = 0
        for u, v in itertools.product(ambient, repeat=2):
            if ascending(u, v):
                n += 1
                eq(ascending(F(u), F(v)), True, "projection monotonicity")
        counts.append((len(ambient), len(fixed), n))
    eq([c[:2] for c in counts], [(24, 6), (6, 4)], "projection sizes")
    print("small projection stress (domain,image,pairs):", counts)


def main():
    small()
    conventions()
    table()
    projection_controls()
    upper()
    v, z, m = nine()
    block(v, z, m)


# Each transform is applied to exactly one tagged mathematical source line.
MUT = [
    ("rise", "r > prev", "r >= prev and r > 0"),
    ("peel", "a != r and b != c", "b != c"),
    ("edge", "r > s > 0", "s > r > 0"),
    ("dom", "w[i] >= w[j]", "w[i] > w[j]"),
    ("threshold", "v > t", "v < t"),
    ("unary", "(1 << a[t]) - 1", "1 << a[t]"),
    ("le", "== b", "== a"),
    ("bounds", "lower(s, hi)", "lower(hi, s)"),
    ("length", "v > t", "v < t"),
    ("invert", " - v", " + v"),
    ("multiply", "v * z[j][k]", "v + z[j][k]"),
    ("covers", "not any", "not all"),
    ("shell", "len(f) - 1", "len(f) - 2"),
    ("grid", "a.index(1) >= b.index(1)", "a.index(1) <= b.index(1)"),
    ("refine", "w[:i].count(v)", "w[i + 1:].count(v)"),
    ("asc", "u <= v", "u >= v"),
    ("tied", "out.index(v + 1)", "out.index(v - 1)"),
    ("sites", "s[i + 1], s[i]", "s[i], s[i + 1]"),
    ("parity", "d % 2 == 0", "d % 2 != 0"),
    ("swapprefix", "i + 1", "i + 2"),
    ("term", "if inside else 0", "if inside else 1"),
    ("height", "9 + r", "8 + r"),
    ("alphabet", "x + 6", "x + 5"),
    ("next", "used + (v,)", "used + (group[-1],)"),
    ("squeeze", "a >= b >= c", "a >= b > c"),
    ("up", "ascending(v, w)", "False and ascending(v, w)"),
    ("pairorder", "sorted(w[:2])", "sorted(w[:2], reverse=True)"),
    ("collapse", "(1, 2, 2, 3)", "(1, 1, 1, 2)"),
]


def mutate():
    src = pathlib.Path(__file__).read_bytes().decode("ascii").splitlines(True)
    flags = flaglist()
    with tempfile.TemporaryDirectory() as tmp:
        f = pathlib.Path(tmp, "specimen.py")
        for tag, a, b in MUT:
            lines = src[:]
            idx = [i for i, line in enumerate(lines) if line.rstrip().endswith("# @" + tag)]
            eq(len(idx), 1, tag + " unique site")
            i = idx[0]
            eq(lines[i].count(a), 1, tag + " unique edit")
            lines[i] = lines[i].replace(a, b)
            f.write_bytes("".join(lines).encode("ascii"))
            p = subprocess.run([sys.executable] + flags + [str(f), "--child", ",".join(flags)],
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            eq(p.returncode, 47, tag + " failed via mathematical discrepancy")
            eq(p.stderr, b"", tag + " child stderr")
            eq(b"MATH-REJECT:" in p.stdout, True, tag + " diagnostic")
            print("killed", tag, p.stdout.split(b"MATH-REJECT:")[-1].split(b":")[0].decode().strip())
    print("physical mutations", len(MUT), "killed; survivors 0")


if __name__ == "__main__":
    try:
        if sys.argv[1:2] == ["--child"]:
            if sys.argv[2] != ",".join(flaglist()):
                sys.exit(78)
            main()
        elif sys.argv[1:] == ["--mutate"]:
            mutate()
        elif not sys.argv[1:]:
            main()
        else:
            sys.exit(2)
    except Disagreement as exc:
        print("MATH-REJECT:", str(exc)[:150])
        sys.exit(47)
