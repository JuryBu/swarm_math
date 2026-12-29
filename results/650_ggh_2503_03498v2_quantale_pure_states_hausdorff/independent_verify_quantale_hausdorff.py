"""Finite, exact cross-checks; run with Python 3.9+. No author code or datasets."""
import sys
from functools import reduce
from itertools import combinations, product
from math import gcd
from operator import or_


def require(ok, label):
    if not ok:
        raise ValueError(label)


# Literal transcription of the printed nonbottom subtable in sec. 2.2, with bottom included.
Q = (0, 1, 3, 5, 7, 15)
ROWS = (
    (0, 0, 0, 0, 0, 0),
    (0, 1, 1, 5, 5, 5),
    (0, 3, 3, 15, 15, 15),
    (0, 1, 1, 5, 5, 5),
    (0, 3, 3, 15, 15, 15),
    (0, 3, 3, 15, 15, 15),
)
TAB = {(a, b): ROWS[i][j] for i, a in enumerate(Q) for j, b in enumerate(Q)}
DAG = dict(zip(Q, (0, 1, 5, 3, 7, 15)))


def union(xs):
    return reduce(or_, xs, 0)


def quantale():
    for a, b in product(Q, repeat=2):
        val = TAB[a, b]
        hi = (a & 3 == 3, b & 5 == 5)
        form = {(False, False): 1, (True, False): 3, (False, True): 5, (True, True): 15}
        require(val == (form[hi] if a and b else 0), "D representation")
        require(val == TAB[TAB[a, 15], TAB[15, b]], "factorization")
        require(DAG[val] == TAB[DAG[b], DAG[a]], "anti-multiplicativity")
        require(DAG[DAG[a]] == a and DAG[a | b] == DAG[a] | DAG[b], "dagger order")
        for c in Q:
            require(TAB[val, c] == TAB[a, TAB[b, c]], "associativity")
            require(TAB[a, b | c] == val | TAB[a, c], "left distribution")
            require(TAB[a | b, c] == TAB[a, c] | TAB[b, c], "right distribution")
    for a, b in product((0, 5, 15), (0, 3, 15)):
        pat = (a != 0 and b != 0, a == 15 and b != 0, a != 0 and b == 15, a == 15 and b == 15)
        require(tuple(bool(TAB[a, b] & (1 << k)) for k in range(4)) == pat, "four predicates")
    print("Q2: 36 products, 36 normalizations, 36 dagger pairs, 9 sided profiles verified")


def rank(rows):
    """Integer echelon form with content removal; gives rank over Q and C on integer input."""
    pivots = {}
    for row in rows:
        x = tuple(row)
        for k in sorted(pivots):
            if x[k]:
                r = pivots[k]
                x = tuple(r[k] * v - x[k] * w for v, w in zip(x, r))
                g = reduce(gcd, x, 0)
                if g:
                    x = tuple(v // g for v in x)
        if any(x):
            pivots[next(k for k, t in enumerate(x) if t)] = x
    return len(pivots)


def mul(x, y):
    a, b = x
    c, d = y
    return (a * c - b * d, a * d + b * c)


def csum(items):
    a = b = 0
    for x, y in items:
        a += x
        b += y
    return a, b


def grank(rows):
    """Expand vectors and their multiples by i over Q; no approximate complex arithmetic."""
    expanded = []
    for row in rows:
        if any(a or b for a, b in row):
            expanded.append([z for pair in row for z in pair])
            expanded.append([z for a, b in row for z in (-b, a)])
    k = rank(expanded)
    require(k % 2 == 0, "Gaussian field rank")
    return k // 2


def matrices(d, basis):
    z = (0, 0)
    return [tuple(v[j] if i == pos else z for i, j in product(range(d), repeat=2))
            for pos in range(d) for v in basis]


def mm(a, b, d):
    return tuple(csum(mul(a[i * d + k], b[k * d + j]) for k in range(d))
                 for i, j in product(range(d), repeat=2))


def ideals(d):
    vectors = [tuple((int(i == j), 0) for j in range(d)) for i in range(d)]
    vectors += [tuple((j + 1, j % 2 + 1) for j in range(d)), tuple((2 - j, 2 * j) for j in range(d))]
    bases = [u for k in range(d + 1) for u in combinations(vectors, k) if grank(u) == k]
    # The same subspace may have different presentations. Products are spans, not pointwise equalities.
    families = [(matrices(d, u), len(u) * d) for u in bases]
    count = 0
    for (a, _), (b, dim) in product(families, repeat=2):
        products = [mm(x, y, d) for x in a for y in b]
        expect = b if a else []
        require(grank(b) == dim, "dimension of row ideal")
        require(grank(products) == grank(products + expect) == (dim if a else 0), "ideal product")
        count += 1
    print("M%d(Q(i)): %d exact ordered basis-presentation products" % (d, count))


def pack(f):
    return sum(a << (4 * i) for i, a in enumerate(f))


def unpack(f, n):
    return tuple((f >> (4 * i)) & 15 for i in range(n))


def join_closure(gen):
    out = {0}
    for term in sorted(set(gen)):
        out.update([x | term for x in out])
    return out


def projective_line(n):
    # True left-kernel hits computed from rows (-x,1) on vector rays (1,y), both rational.
    h = {(0,) * n, (15,) * n}
    for x in range(n):
        h.add(tuple(15 if y - x else 3 for y in range(n)))
    direct = set()
    for left, dual in product(h, repeat=2):
        raw = tuple(TAB[DAG[r], l] for r, l in zip(dual, left))
        direct.update(pack(f) for f in (raw, tuple(TAB[t, 3] for t in raw), tuple(TAB[5, t] for t in raw),
                                        tuple(TAB[TAB[5, t], 3] for t in raw)))
    actual = join_closure(direct)
    profiles = [(False,) * n, (True,) * n] + [tuple(i != j for i in range(n)) for j in range(n)]
    rectangle = ((1, 5), (3, 15))
    proposed = join_closure(pack(tuple(rectangle[x][y] for x, y in zip(u, v)))
                            for u, v in product(profiles, repeat=2))
    require(proposed == actual, "relative open algebra")
    opens = [unpack(f, n) for f in sorted(actual)]
    require(all(pack((v,) * n) in actual for v in Q), "constants")
    require(all(pack(tuple(map(DAG.__getitem__, f))) in actual for f in opens), "open dagger closure")
    pairs = [(i, j) for i in range(n) for j in range(n) if i != j]
    forward = set()
    reverse = set()
    strong = set()
    for f, g in product(opens, repeat=2):
        diag = union(TAB[a, b] for a, b in zip(f, g))
        back = union(TAB[b, a] for a, b in zip(f, g))
        require(pack(tuple(TAB[a, b] for a, b in zip(f, g))) in actual, "open product closure")
        sided = set(f) <= {0, 5, 15} and set(g) <= {0, 3, 15}
        for i, j in pairs:
            if TAB[f[i], g[j]] & ~diag:
                forward.add((i, j))
                if sided:
                    strong.add((i, j))
            if TAB[g[j], f[i]] & ~back:
                reverse.add((i, j))
    expected = set(pairs) if n == 2 else set()
    require(forward == reverse == strong == expected, "raw two orientations and strong")
    print("CP1 n=%d: %d opens, %d ordered open pairs, %d/%d separable ordered point pairs" %
          (n, len(opens), len(opens) ** 2, len(forward), len(pairs)))


def submasks(mask):
    sub = mask
    while True:
        yield sub
        if not sub:
            break
        sub = (sub - 1) & mask


def bits(mask):
    while mask:
        b = mask & -mask
        yield b
        mask ^= b


def flats(points):
    n = len(points)
    full = (1 << n) - 1
    dims = {s: rank(p for j, p in enumerate(points) if s & (1 << j)) for s in range(full + 1)}
    hull = {s: union(i for i in bits(full) if dims[s | i] == dims[s]) for s in dims}
    return full, hull


def cover_test(s, hull):
    """Enumerate all traces of spans on the full sample, then all two-kernel covers."""
    allflats = set(hull.values())
    distinct = {(u, v) for u, v in product(bits(s), repeat=2) if u != v}
    seen = set()
    for a, b in product(allflats, repeat=2):
        if not (s & ~(a | b)):
            seen.update(product(bits(s & ~a), bits(s & ~b)))
    return distinct <= seen


def extension_locus(s, full, hull):
    """The manuscript's sets, not a refit of cover_test on extended configurations."""
    def esc(d, v):
        return union(t for t in bits(full) if not (v & hull[d | t]))

    old, new = full, full
    for u in bits(s):
        for v in bits(s ^ u):
            allowed = 0
            for a in submasks(s):
                b = s ^ a
                if a & u and b & v and not (v & hull[a] or u & hull[b]):
                    allowed |= esc(a, v) | esc(b, u)
            old &= allowed
        possible = 0
        for a in submasks(s):
            if a & u:
                possible |= (full ^ hull[a]) & esc(s ^ a, u)
        new &= possible
    return old, new


def pool(points):
    full, hull = flats(points)
    good = {s for s in submasks(full) if cover_test(s, hull)}
    maximal = set()
    for s in good:
        old, new = extension_locus(s, full, hull)
        ext = union(x for x in bits(full ^ s) if s | x in good)
        require(old & new == ext and not new & s, "old/new locus vs all direct covers")
        if not ext:
            maximal.add(s)
    hist = sorted(sum(1 for _ in bits(s)) for s in maximal)
    print("finite ambient pool n=%d: %d subsets, %d separated, maximal sizes %s" %
          (len(points), full + 1, len(good), hist))
    return maximal, good


def configs():
    square = tuple((1,) + e for e in product(range(2), repeat=2))
    require(all(rank(tri) == 3 for tri in combinations(square, 3)), "nonreduced square")
    maximal, good = pool(square + ((2, 1, 1),))
    require(15 in maximal and 19 in maximal, "size 4 and size 3 relative maximal")
    require(7 in good and 7 not in maximal and (7 | 8) in good, "triple extends by square corner")
    pool(((1, 0), (0, 1), (1, 1), (1, 2)))
    for d in range(1, 5):
        pts = tuple((1,) + e for e in product(range(2), repeat=d - 1))
        full, hull = flats(pts)
        require(cover_test(full, hull), "all-pairs two-flat criterion on cube")
        for x, y in combinations(pts, 2):
            j = next(i for i in range(1, d) if x[i] != y[i])
            require(all(p[j] * (p[j] - p[0]) == 0 for p in pts), "coordinate plane pair")
        require(len(pts) == 1 << (d - 1), "cube cardinality")
        print("cube d=%d, verified %d points" % (d, len(pts)))


def globally_maximal_seven():
    # A nonmaximum maximal example in the ENTIRE complex P^3, not just in a sampled pool.
    pts = ((0, 0, 0, 1), (0, 0, 1, 0), (0, 1, 0, 1), (0, 1, 1, 0),
           (1, 0, 0, 1), (1, 0, 1, 0), (1, 1, 0, 0))
    full, hull = flats(pts)
    require(cover_test(full, hull), "seven points are separated")
    proper = {z for z in hull.values() if z != full}
    quartets = {z for z in proper if len(tuple(bits(z))) == 4}
    require(quartets == {15, 51, 60, 85, 106}, "all four-point plane traces")
    require(all(len(tuple(bits(z))) <= 4 for z in proper), "no improper cardinality in a proper flat")
    require(all(rank(t) == 3 for t in combinations(pts, 3)), "triple spans a plane")
    # In any separated eight-set, each of two covering kernels has at most four points
    # by the ambient dim=3 trace bound. Thus both traces have four and do not intersect.
    # One contains four old points; its old complement of three must be a closed trace.
    clean = sorted(z for z in quartets if full ^ z in proper)
    require(clean == [15, 51, 60], "possible old splits of an eight-point cover")
    require(all(bool(z & 1) == bool(z & 2) for z in clean), "no split of points 0 and 1")
    print("CP3 absolute maximal seven: plane masks [15,51,60,85,106], clean [15,51,60], pair 0/1 blocks")


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    quantale()
    for d in (2, 3):
        ideals(d)
    for n in (2, 3, 4):
        projective_line(n)
    configs()
    globally_maximal_seven()
    print("PASS")


if __name__ == "__main__":
    main()
