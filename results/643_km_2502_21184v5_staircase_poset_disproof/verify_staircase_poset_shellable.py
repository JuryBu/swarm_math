"""Exact finite checks for dominant staircase compositions. Python 3.9+, standard library."""
from collections import Counter
from functools import lru_cache
from itertools import permutations
import sys


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def pop(mask):
    return bin(mask).count("1")


def patterns(n):
    if n == 0:
        yield ()
    for k in range(1, n + 1):
        for tail in patterns(n - k):
            yield (k,) + tail


@lru_cache(None)
def forests(n):
    if n == 0:
        return ((),)
    out = []
    for l in range(n):
        for left in forests(l):
            for branches in forests(n - l - 1):
                out.append(left + tuple(l + v for v in branches) + (l,))
    return tuple(out)


def height_vector(f):
    return tuple(j + 1 + sum(l <= j for l in f[j + 1:]) for j in range(len(f)))


def corners(heights):
    check(all(v >= 0 for v in heights) and list(heights) == sorted(heights), "shape")
    unused = set(range(1, max(heights, default=0) + 1))
    out = []
    for j, h in enumerate(heights):
        available = [v for v in unused if v <= h]
        if available:
            v = max(available)
            out.append((j, v))
            unused.remove(v)
    return tuple(out)


def forest_of(rook):
    starts = []
    for j, (_, r) in enumerate(rook):
        above = [i for i in range(j + 1) if rook[i][1] >= r]
        check(above == list(range(above[0], j + 1)), "contiguous filter")
        starts.append(above[0])
    return tuple(starts)


def words(m):
    if not sum(m):
        yield ()
        return
    for i, cnt in enumerate(m):
        if cnt:
            rem = list(m)
            rem[i] -= 1
            for t in words(tuple(rem)):
                yield (i,) + t


def dominant(w, f):
    return all(w[i] >= w[j] for j, l in enumerate(f) for i in range(l, j))


def signature(w):
    return tuple(a for k in range(1, len(w)) for a in sorted(w[:k]))


def compare(s, t):
    return all(x >= y for x, y in zip(s, t))


def threshold_leq(w, v):
    for p in range(1, len(w) + 1):
        for b in set(w):
            if sum(x >= b for x in w[:p]) < sum(x >= b for x in v[:p]):
                return False
    return True


@lru_cache(None)
def ambient(m):
    w = tuple(sorted(words(m), reverse=True))
    s = tuple(map(signature, w))
    up = [0] * len(w)
    dn = [0] * len(w)
    for j in range(len(w)):
        for i in range(j):
            if compare(s[i], s[j]):
                up[i] |= 1 << j
                dn[j] |= 1 << i
    return w, up, dn


def active(w, f):
    return sum(1 << i for i, a in enumerate(w) if dominant(a, f))


def expand(small, columns, width):
    out = [0] * width
    for z, j in zip(small, columns):
        out[j] = z
    return tuple(out)


def by_shape(heights, parts):
    check(all(x > 0 for x in parts), "positive parts")
    rook = corners(heights)
    cols = [j for j, _ in rook]
    if len(parts) > len(cols):
        return ()
    data = sorted(set(permutations(tuple(parts) + (0,) * (len(cols) - len(parts)))), reverse=True)
    return tuple(expand(a, cols, len(heights)) for a in data if dominant(a, forest_of(rook)))


def poset(f, m):
    w, u, d = ambient(m)
    return w, u, d, active(w, f)


def covers(u, d, live, i):
    return tuple(j for j in bits(u[i] & live) if not (u[i] & d[j] & live))


def minimal_steps(f, w):
    out = set()
    for i, a in enumerate(w):
        for j in range(i + 1, len(w)):
            b = w[j]
            if i >= f[j] or a <= b:
                continue
            ok = True
            for k in range(i + 1, j):
                if i >= f[k]:
                    ok = ok and w[k] <= b
                elif k >= f[j]:
                    ok = ok and w[k] >= a
                else:
                    ok = ok and not (b <= w[k] <= a)
            if ok:
                v = list(w)
                v[i], v[j] = v[j], v[i]
                out.add(tuple(v))
    return out


def maximal_chains(u, d, live, x, y):
    if x == y:
        yield (x,)
        return
    for j in covers(u, d, live, x):
        if j == y or d[y] & (1 << j):
            for rest in maximal_chains(u, d, live, j, y):
                yield (x,) + rest


def facets(paths):
    return tuple(sum(1 << v for v in path[1:-1]) for path in paths)


def attachable(old, facet):
    if not old:
        return True
    overlaps = [facet & o for o in old]
    ridges = [c for c in overlaps if pop(c) == pop(facet) - 1]
    return all(any(c & r == c for r in ridges) for c in overlaps)


def count_orders(fs):
    return sum(all(attachable(p[:j], p[j]) for j in range(1, len(p))) for p in permutations(fs))


def has_shelling(fs):
    @lru_cache(None)
    def possible(selected):
        if selected == (1 << len(fs)) - 1:
            return True
        past = tuple(fs[i] for i in bits(selected))
        return any(not (selected & (1 << i)) and attachable(past, f) and possible(selected | (1 << i))
                   for i, f in enumerate(fs))
    return possible(0)


def value_sum(mask, pos, neg, extra):
    return pop(mask & pos) - pop(mask & neg) + sum(v for k, v in extra.items() if mask & (1 << k))


def incidence(u, d, live):
    # Left recursion with a distinct right-convolution check for each pair.
    col_plus = [0] * len(u)
    col_minus = [0] * len(u)
    col_extra = [{} for _ in u]
    result = {}
    for x in reversed(tuple(bits(live))):
        plus, minus, extra = 1 << x, 0, {}
        result[x, x] = 1
        col_plus[x] |= 1 << x
        for y in bits(u[x] & live):
            v = -value_sum(d[y] & live, plus, minus, extra)
            rhs = v + value_sum(u[x] & live, col_plus[y], col_minus[y], col_extra[y])
            check(rhs == 0, "zeta times mu")
            if v == 1:
                plus |= 1 << y
                col_plus[y] |= 1 << x
            elif v == -1:
                minus |= 1 << y
                col_minus[y] |= 1 << x
            elif v:
                extra[y] = v
                col_extra[y][x] = v
            result[x, y] = v
    return result


def dense_check(mu, u, d, live):
    for i in bits(live):
        for j in bits(live):
            z = sum(mu.get((k, j), 0) for k in bits((u[i] | (1 << i)) & live))
            check(z == int(i == j), "dense inverse")
            middle = u[i] & d[j] & live
            if i != j and (i, j) in mu and not any(u[k] & middle for k in bits(middle)):
                check(mu[i, j] == pop(middle) - 1, "antichain interior")


def witness():
    h = (2, 2, 3, 5, 5)
    rook = corners(h)
    check(rook == ((0, 2), (1, 1), (2, 3), (3, 5), (4, 4)), "rook fixture")
    f = forest_of(rook)
    check(f == (0, 0, 2, 3, 3) and height_vector(f) == h, "forest fixture")
    w, u, d, live = poset(f, (1, 3, 1))
    ids = tuple(bits(live))
    strings = tuple("".join(str(t + 1) for t in w[i]) for i in ids)
    golden = ("32221", "32122", "31222", "22321", "22231", "22132", "21322", "21232")
    check(strings == golden and len(w) == 20, "eight of twenty words")
    real = by_shape(h, (3, 2, 2, 2, 1))
    check(real == tuple(tuple(t + 1 for t in w[i]) for i in ids), "positive-weight convention")
    grid = [(w[i].index(2), -w[i].index(0)) for i in ids]
    for a, i in enumerate(ids):
        for b, j in enumerate(ids):
            order = grid[a][0] <= grid[b][0] and grid[a][1] <= grid[b][1]
            check(order == (i == j or bool(u[i] & (1 << j))), "punctured product")
            check(order == threshold_leq(w[i], w[j]), "threshold comparison")
        check({w[j] for j in covers(u, d, live, i)} == minimal_steps(f, w[i]), "disorders")
    paths = tuple(maximal_chains(u, d, live, ids[0], ids[-1]))
    pcs = {tuple(ids.index(k) for k in p) for p in paths}
    expected = {(0, 1, 2, 6, 7), (0, 1, 5, 7), (0, 3, 4, 5, 7), (0, 3, 6, 7)}
    check(pcs == expected, "four facets")
    fs = facets(paths)
    check(count_orders(fs) == 0 and not has_shelling(fs), "no nonpure shelling")
    triangles = [s for s in fs if pop(s) == 3]
    check(len(triangles) == 2 and not (triangles[0] & triangles[1]), "disjoint triangles")
    mu = incidence(u, d, live)
    dense_check(mu, u, d, live)
    check(tuple(mu[ids[0], i] for i in ids) == (1, -1, 0, -1, 0, 1, 1, -1), "bottom row")
    return len(mu), sorted(Counter(mu.values()).items())


def selftest():
    check(len(set(forests(4))) == 14 and len(forests(5)) == 42, "Catalan forests")
    for f in forests(4):
        check(forest_of(corners(height_vector(f))) == f, "forest realization")
    check(set(patterns(3)) == {(1, 1, 1), (3,), (1, 2), (2, 1)}, "multiplicities")
    check(corners((1, 1, 1, 2, 2)) == ((0, 1), (3, 2)), "unused columns")
    check(by_shape((1, 1, 2), (2,)) == ((2, 0, 0), (0, 0, 2)), "padded zeros")
    check(by_shape((1, 1), (2, 1)) == (), "empty orbit")
    check(attachable((3, 6), 5) and not attachable((3, 9), 28), "facet tests")
    check(count_orders((3, 6, 12)) == 4, "path shellings")
    check(not attachable((1, 6), 15), "ridge purity")
    f = (0, 0, 2, 3)
    w, u, d, live = poset(f, (1, 2, 1))
    ids = tuple(bits(live))
    check(len(ids) == 7, "published example")
    for i in ids:
        check(minimal_steps(f, w[i]) == {w[j] for j in covers(u, d, live, i)}, "example edges")
    paths = tuple(maximal_chains(u, d, live, ids[0], ids[-1]))
    check({len(p) for p in paths} == {4, 5} and has_shelling(facets(paths)), "nongraded but shellable")
    x = [14, 8, 8, 0]
    z = [0, 1, 1, 7]
    dense_check(incidence(x, z, 15), x, z, 15)
    # Three middle elements: this shellable rank-two interval has Mobius number 2.
    x, z = [30, 16, 16, 16, 0], [0, 1, 1, 1, 15]
    mu = incidence(x, z, 31)
    check(mu[0, 4] == 2 and count_orders((2, 4, 8)) == 6, "shellable three-point interior")
    dense_check(mu, x, z, 31)
    chain_above = [62, 48, 48, 48, 32, 0]
    below = [0, 1, 1, 1, 15, 31]
    check(incidence(chain_above, below, 63)[0, 5] == 0, "nonunit coefficient propagated")
    return witness()





def lift(w, m):
    # Equal entries receive descending consecutive labels, in position order.
    next_label = [sum(m[:k + 1]) for k in range(len(m))]
    out = []
    for k in w:
        out.append(next_label[k] - 1)
        next_label[k] -= 1
    return tuple(out)


def fiber_check(f, m, mu):
    w, u, d, live = poset(f, m)
    ww, uu, dd, ll = poset(f, (1,) * len(f))
    pmu = incidence(uu, dd, ll)
    indexes = {a: i for i, a in enumerate(ww)}
    blocks = tuple(i for i, r in enumerate(m) for _ in range(r))
    fibers = {}
    for i in bits(ll):
        key = tuple(blocks[k] for k in ww[i])
        fibers.setdefault(key, []).append(i)
    for (x, y), actual in mu.items():
        yy = indexes[lift(w[y], m)]
        vals = [pmu.get((t, yy), 0) for t in fibers[w[x]]]
        check(sum(vals) == actual, "fiber convolution")
        if m.count(2) == 1 and max(m) == 2:
            nz = [t for t in vals if t]
            check(len(vals) <= 2 and not (len(nz) == 2 and nz[0] == nz[1]), "pair signs")


def shell_screen(u, d, live, mu):
    # A certificate only when two nontrivial components survive after taking longest-chain facets.
    # Every proper interval is checked; co-occurrence means lying together on a *longest* chain.
    height = {}
    for x in reversed(tuple(bits(live))):
        height[x, x] = 0
        for y in bits(u[x] & live):
            height[x, y] = 1 + max((height[x, k] for k in bits(u[x] & d[y] & live)), default=0)
    height_two = non_shell = 0
    for x, y in mu:
        h = height[x, y]
        inner = u[x] & d[y] & live
        if h == 2:
            check(pop(inner) <= 2, "height-two interval with at least three middle elements")
            height_two += 1
        if h < 3:
            continue
        top = sum(1 << k for k in bits(inner) if height[x, k] + height[k, y] == h)
        check(bool(top), "longest chain missing")
        front = top & -top
        seen = front
        while front:
            more = 0
            for k in bits(front):
                for t in bits(top & u[k]):
                    if height[x, k] + height[k, t] + height[t, y] == h:
                        more |= 1 << t
                for t in bits(top & d[k]):
                    if height[x, t] + height[t, k] + height[k, y] == h:
                        more |= 1 << t
            front = more & ~seen
            seen |= front
        non_shell += int(seen != top)
    return height_two, non_shell


def sweep():
    summary = Counter()
    for n in range(1, 8):
        for m in patterns(n):
            if max(m) < 2:
                continue
            if n == 6 and len(m) > 3:
                continue
            if n == 7 and m not in ((3, 3, 1), (2, 3, 2), (1, 5, 1), (4, 3)):
                continue
            for f in forests(n):
                w, u, d, live = poset(f, m)
                mu = incidence(u, d, live)
                summary["posets"] += 1
                summary["intervals"] += len(mu)
                summary["entries"] += pop(live)
                check(all(abs(z) <= 1 for z in mu.values()), "large coefficient in finite search")
                if n <= 5:
                    for i in bits(live):
                        check({w[j] for j in covers(u, d, live, i)} == minimal_steps(f, w[i]), "Hasse oracle")
                    ht, ns = shell_screen(u, d, live, mu)
                    summary["screened"] += len(mu)
                    summary["height2"] += ht
                    summary["top_disconnected"] += ns
                if n <= 4:
                    fiber_check(f, m, mu)
                    ids = list(bits(live))
                    # Bounded posets: use proper part, separately handle a singleton.
                    paths = tuple(maximal_chains(u, d, live, ids[0], ids[-1]))
                    check(has_shelling(facets(paths)), "small shelling certificate")
                    summary["shellable"] += 1
    return tuple(sorted(summary.items()))


def rank_bits(w):
    n = len(w); h = [0] * (max(w) + 1); s = 0
    for a in w:
        for j in range(1, a + 1):
            h[j] += 1
        for t in h[1:]:
            s = (s << n) | ((1 << t) - 1)
    return s



def between_words(x, y, f):
    # Rank cuts on each prefix prune the search, without using cover or lifting formulas.
    checks = tuple((tuple(sorted(x[:k])), tuple(sorted(y[:k]))) for k in range(1, len(x) + 1))
    left = Counter(x)
    def visit(pre):
        k = len(pre)
        if k == len(x):
            yield pre
            return
        sx, sy = checks[k]
        for a in sorted(left, reverse=True):
            if not left[a] or (f[k] < k and min(pre[f[k]:]) < a):
                continue
            z = pre + (a,)
            sg = tuple(sorted(z))
            if compare(sx, sg) and compare(sg, sy):
                left[a] -= 1
                yield from visit(z)
                left[a] += 1
    return tuple(visit(()))


def induced(w):
    s = tuple(map(rank_bits, w))
    n = len(w)
    u, d = [0] * n, [0] * n
    for j in range(n):
        for i in range(j):
            if s[i] & s[j] == s[j]:
                u[i] |= 1 << j
                d[j] |= 1 << i
    return u, d


def direct_witness(extended=False):
    x = (5, 6, 2, 3, 5, 4, 4, 1, 2)
    y = (2, 5, 1, 4, 6, 3, 5, 2, 4)
    f = forest_of(corners((1, 3, 3, 4, 6, 6, 8, 8, 9)))
    if extended:
        x = (6, 7, 3, 4, 2, 5, 6, 1, 3, 2)
        y = (3, 6, 2, 4, 1, 3, 7, 2, 6, 5)
        f = forest_of(corners((1, 3, 3, 5, 5, 6, 8, 8, 9, 10)))
    w = between_words(x, y, f)
    check(w[0] == x and w[-1] == y, "nine-letter endpoints")
    u, d = induced(w)
    live = (1 << len(w)) - 1
    mu = incidence(u, d, live)
    hist = Counter(mu.values())
    expected = (2953, 300165, 2) if extended else (443, 12174, -2)
    sizes = (len(w), len(mu), mu[0, len(w) - 1])
    check(expected == sizes, "direct witness inversion")
    return sizes, sorted(hist.items())


def ascending_standard(w):
    bases = {a: sum(t < a for t in w) + 1 for a in w}
    v = []
    for a in w:
        v.append(bases[a])
        bases[a] += 1
    return tuple(v)


def swap(z, i, j):
    w = list(z)
    w[i], w[j] = w[j], w[i]
    return tuple(w)


def inversions(z):
    return sum(a > b for k, a in enumerate(z) for b in z[k + 1:])


def ascending_bruhat(u, v):
    # Threshold counts, independent of the descending-coordinate packed-bit comparison.
    for t in set(u):
        a = b = 0
        for x, y in zip(u, v):
            a += x <= t
            b += y <= t
            if a < b:
                return False
    return True


def hand_table():
    x = (2, 1, 5, 4, 2, 3, 3, 6, 5)
    y = (5, 2, 6, 3, 1, 4, 2, 5, 3)
    lo, hi = ascending_standard(x), ascending_standard(y)
    rho = (inversions(lo), inversions(hi))
    check(rho == (9, 18), "permutation lengths")
    pairs = ((0, 4), (5, 6), (2, 8))
    starts = (1, 4, 6)
    allowed = []
    terms = []
    for m in range(8):
        z = lo
        for k, (a, b) in enumerate(pairs):
            if m & (1 << k):
                z = swap(z, a, b)
        check(ascending_bruhat(z, hi), "all eight representatives below upper lift")
        rs = []
        val = 0
        for r in range(8):
            w = z
            for k, a in enumerate(starts):
                if r & (1 << k):
                    w = swap(w, a, a + 1)
            if ascending_bruhat(w, hi):
                if r in (1, 2, 4):
                    rs.append(starts[r.bit_length() - 1] + 1)
                val += (-1) ** ((inversions(hi) - inversions(w)) % 2)
        allowed.append(tuple(rs))
        terms.append(val)
    correct = [(2, 5, 7), (7,), (2,), (), (5,), (), (), ()]
    check(allowed == correct and terms == [0, 0, 0, -1, 0, -1, -1, 1], "64 terms")
    return sum(terms)


def smoke():
    selftest()
    check(hand_table() == -2, "hand Mobius")


CASES = [
    ("yield bit.bit_length() - 1",
     "yield bit.bit_length()"),
    ("return bin(mask).count(\"1\")",
     "return bin(mask).count(\"0\")"),
    ("yield (k,) + tail",
     "yield (n,) + tail"),
    ("for l in range(n):",
     "for l in range(1, n):"),
    ("+ (l,))",
     "+ (n,))"),
    ("sum(l <= j for l in f[j + 1:])",
     "sum(l < j for l in f[j + 1:])"),
    ("if v <= h]",
     "if v < h]"),
    ("v = max(available)",
     "v = min(available)"),
    ("unused.remove(v)",
     "unused.discard(j)"),
    ("if rook[i][1] >= r]",
     "if rook[i][1] <= r]"),
    ("starts.append(above[0])",
     "starts.append(above[-1])"),
    ("yield (i,) + t",
     "yield (cnt,) + t"),
    ("all(w[i] >= w[j]",
     "all(w[i] > w[j]"),
    ("for i in range(l, j))",
     "for i in range(l + 1, j))"),
    ("sorted(w[:k]))",
     "sorted(w[k:]))"),
    ("all(x >= y for x, y",
     "all(x <= y for x, y"),
    ("sum(x >= b for x in w[:p]) <",
     "sum(x >= b for x in w[:p]) <="),
    ("sorted(words(m), reverse=True)",
     "sorted(words(m), reverse=False)"),
    ("up[i] |= 1 << j",
     "up[i] |= 1 << i"),
    ("dn[j] |= 1 << i",
     "dn[j] |= 1 << j"),
    ("out[j] = z",
     "out[0] = z"),
    ("if len(parts) > len(cols):",
     "if len(parts) >= len(cols):"),
    ("if not (u[i] & d[j] & live)",
     "if not (u[i] & d[j])"),
    ("if i >= f[j] or a <= b:",
     "if i > f[j] or a <= b:"),
    ("ok = ok and w[k] <= b",
     "ok = ok and w[k] < b"),
    ("ok = ok and w[k] >= a",
     "ok = ok and w[k] > a"),
    ("b <= w[k] <= a",
     "b < w[k] < a"),
    ("out.add(tuple(v))",
     "out.add(tuple(w))"),
    ("if j == y or d[y] & (1 << j):",
     "if j == y and d[y] & (1 << j):"),
    ("for v in path[1:-1]",
     "for v in path[1:]"),
    ("pop(c) == pop(facet) - 1",
     "pop(c) == pop(facet) - 2"),
    ("return all(any(c & r == c",
     "return all(any(c & r != c"),
    ("and attachable(past, f) and possible",
     "and not attachable(past, f) and possible"),
    ("pop(mask & pos) - pop(mask & neg)",
     "pop(mask & pos) + pop(mask & neg)"),
    ("v = -value_sum",
     "v = value_sum"),
    ("rhs = v + value_sum",
     "rhs = v - value_sum"),
    ("plus |= 1 << y",
     "plus |= 1 << x"),
    ("col_minus[y] |= 1 << x",
     "col_minus[y] |= 1 << y"),
    ("extra[y] = v",
     "extra[y] = -v"),
    ("mu.get((k, j), 0)",
     "mu.get((j, k), 0)"),
    ("pop(middle) - 1",
     "pop(middle) + 1"),
    ("bases[a] += 1",
     "bases[a] += 2"),
    ("a > b for k, a in enumerate(z)",
     "a >= b + 2 for k, a in enumerate(z)"),
    ("if a < b:",
     "if a <= b:"),
    ("inversions(hi) - inversions(w)",
     "inversions(hi) - inversions(z)"),
    ("z = swap(z, a, b)",
     "z = swap(z, a, a)"),
    ("w = swap(w, a, a + 1)",
     "w = swap(w, a, a + 2)"),
]


def test_mutations(src, loud=False):
    head = src.split("\nCASES = ", 1)[0]
    killed = 0
    for a, b in CASES:
        check(head.count(a) == 1, "mutation target not unique: " + a)
        changed = head.replace(a, b, 1)
        check(len(changed.splitlines()) == len(head.splitlines()), "single-line mutation")
        other = {"__name__": "_mutant"}
        exec(compile(changed, "<mutant>", "exec"), other)
        try:
            other["smoke"]()
        except (ValueError, IndexError, KeyError):
            killed += 1
        else:
            if loud:
                print("survived", a)
            else:
                raise ValueError("live mutation: " + a)
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    opt = sys.argv[1:]
    check(opt in ([], ["--mutate"], ["--extended"]), "usage: [--mutate|--extended]")
    smoke()
    if opt == ["--mutate"]:
        with open(__file__, "r", encoding="ascii", newline="") as stream:
            src = stream.read()
        check(src.endswith("\n") and "\r" not in src, "LF format")
        check(max(map(len, src.splitlines())) <= 115, "line width")
        print("single-line mathematical mutants rejected:", test_mutations(src))
        return
    print("five-letter interval (comparable pairs, coefficient histogram):", witness())
    print("nonpure shelling orders: 0 of 24; independent signed sum:", hand_table())
    print("nine-letter interval (size, comparable pairs, endpoint), histogram:", direct_witness())
    print("normalized forest census:", sweep())
    if opt:
        print("ten-letter cross-check:", direct_witness(True))


if __name__ == "__main__":
    main()
