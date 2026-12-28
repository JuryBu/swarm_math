"""Exact finite graphical ornamentations; Python 3.9+, no dependencies.

Default: primitive and raw-root oracles, two-mode physical mutation checks, atlas and named tests.
graph N MASK: construct the complete finite poset for the upper-triangular lexicographic edge mask,
compute the Hasse diagram, test all principal filter and ideal intersections; resource use can be quadratic.
interval N MASK LOW HIGH: count the closed interval between two (reflexive, row-major) relation masks.
hasse N MASK: stream the cover pairs, using graph N MASK's explicit method.
atlas: exact compressed poset counts through seven vertices, plus selected graphs on eight vertices.
named: direct all-pairs or complete Hasse cover-fork tests for selected graphs, including C8 and P8.
"""

import itertools
import math
import pathlib
import subprocess
import sys
import tempfile
from functools import lru_cache

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def check(value, message):
    if not value:
        raise Mismatch(message)


def bits(s):
    while s:
        t = s & -s
        yield t.bit_length() - 1
        s ^= t


def adj(n, mask):
    a = [0] * n
    for i, (u, v) in enumerate(itertools.combinations(range(n), 2)):
        if mask >> i & 1:  # m01
            a[u] |= 1 << v  # m02
            a[v] |= 1 << u  # m03
    return a


def grow(a, s, seed):
    seen = seed & s  # m04
    q = seen
    while q:
        t = q & -q
        q ^= t
        b = a[t.bit_length() - 1] & s & ~seen  # m05
        seen |= b
        q |= b
    return seen


def components(a):
    left = (1 << len(a)) - 1
    out = []
    while left:
        s = grow(a, left, left & -left)
        check(s != 0, "component did not contain its seed")
        out.append(s)
        left ^= s
    return tuple(out)


def connected(a):
    return [False] + [grow(a, s, s & -s) == s for s in range(1, 1 << len(a))]  # m06


def rows(n, value):
    return [(value >> (i * n)) & ((1 << n) - 1) for i in range(n)]  # m07


def put(n, i, s):
    return s << (i * n)  # m08


def pack(rr):
    return sum(put(len(rr), i, s) for i, s in enumerate(rr))


def diag(n):
    return pack([1 << i for i in range(n)])  # m09


def trans(n, r):
    a = rows(n, r)
    for k in range(n):
        for i in range(n):
            if a[i] & (1 << k):  # m10
                a[i] |= a[k]  # m11
    return pack(a)


def accepts(a, conn, comps, r):
    n = len(a)
    rr = rows(n, r)
    for c in comps:
        for i in bits(c):
            b = rr[i]
            if not (b >> i & 1) or b & ~c or not conn[b]:  # m12
                return False
            for j in bits(c ^ (1 << i)):
                if b >> j & 1:
                    if rr[j] & ~b:  # m13
                        return False
                elif (b & ~(1 << i)) & ~rr[j]:  # m14
                    return False
    return True


def chunks(n, c, conn, p, low, high):
    # Process blocks from smallest row prefix to largest. No double choice for singletons.
    left = c ^ p  # m15
    b = left
    while b:
        for solid in range(1 + int(bool(b & (b - 1)))):  # m16
            q = p | b  # m17
            part = 0
            for i in bits(b):
                r = q if solid else p | (1 << i)  # m18
                if not conn[r] or (low[i] & ~r) or (r & ~high[i]):  # m19
                    break
                part |= put(n, i, r)  # m20
            else:
                yield q, part
        b = (b - 1) & left


def num(a, lo=None, hi=None):
    n = len(a)
    cn = connected(a)
    low = rows(n, diag(n) if lo is None else lo)
    high = rows(n, (1 << (n * n)) - 1 if hi is None else hi)

    @lru_cache(None)
    def dp(c, p):
        if c == p:
            return 1  # m21
        return sum(dp(c, q) for q, part in chunks(n, c, cn, p, low, high))  # m22

    ans = math.prod(dp(c, 0) for c in components(a))  # m23
    # A lower-bound arc between components is impossible.
    if any(low[i] & ~c for c in components(a) for i in bits(c)):
        return 0
    return ans


def enumerate_poset(a):
    n = len(a)
    cn = connected(a)
    low = rows(n, diag(n))
    high = [(1 << n) - 1] * n

    def rec(c, p, old):
        if c == p:
            yield old
        else:
            for q, part in chunks(n, c, cn, p, low, high):
                yield from rec(c, q, old | part)  # m24

    pools = [list(rec(c, 0, 0)) for c in components(a)]
    data = [sum(t) for t in itertools.product(*pools)]  # m25
    return sorted(data, key=lambda x: (bin(x).count("1"), x))


def raw(a):
    # Independent definition: build roots by literal vector addition and enumerate their subsets.
    n = len(a)
    cn = connected(a)
    roots = [(i, j) for i in range(n) for j in range(n) if i != j and
             any(ok and s >> i & 1 and s >> j & 1 for s, ok in enumerate(cn))]
    rv = [tuple(int(t == j) - int(t == i) for t in range(n)) for i, j in roots]
    sums = []
    for i, x in enumerate(rv):
        for j, y in enumerate(rv):
            z = tuple(u + v for u, v in zip(x, y))
            if z in rv:
                sums.append((i, j, rv.index(z)))
    ans = set()
    for m in range(1 << len(rv)):
        if any((m >> i & 1) == (m >> j & 1) != (m >> k & 1) for i, j, k in sums):  # m26
            continue
        rr = [1 << i for i in range(n)]
        for t, (i, j) in enumerate(roots):
            if m >> t & 1:
                rr[i] |= 1 << j  # m27
        if all(cn[s] for s in rr):
            ans.add(pack(rr))
    return ans


def poset(a, emit=False, extra=False):
    e = enumerate_poset(a)
    n = len(a)
    cn, cc = connected(a), components(a)
    total = len(e)
    check(num(a) == total == len(set(e)), "number of distinct relations")
    check(all(accepts(a, cn, cc, r) for r in e), "signed partitions vs root axioms")
    # Bit k of cols[t] identifies the kth element containing root/cell t.
    lim = (1 << total) - 1
    cols = [0] * (n * n)
    for k, r in enumerate(e):
        for t in bits(r):
            cols[t] |= 1 << k  # m28
    mask = (1 << (n * n)) - 1
    up, down = [], []
    for r in e:
        u, d = lim, lim
        for t in bits(r):
            u &= cols[t]  # m29
        for t in bits(mask ^ r):
            d &= lim ^ cols[t]  # m30
        up.append(u)
        down.append(d)
    ups, dns = set(up), set(down)
    check(len(ups) == total == len(dns), "inclusion antisymmetry")
    cover_count = 0
    for k in range(total):
        todo = up[k] & ~(1 << k)  # m31
        while todo:
            b = todo & -todo
            j = b.bit_length() - 1
            check(j > k and (up[k] & down[j]).bit_length() == j + 1, "upper cover direction")
            check(up[k] & down[j] == b | (1 << k), "cover has an intermediate")
            if emit:
                print("cover", e[k], e[j])
            todo &= ~up[j]
            cover_count += 1
        for j in range(k):
            uu = up[k] & up[j]  # m32
            dd = down[k] & down[j]  # m33
            check(uu in ups and dd in dns, "nonprincipal double filter or ideal")
            if extra:
                join = e[(uu & -uu).bit_length() - 1]
                check(join == trans(n, e[k] | e[j]), "independent join vs reachability")
                check(e[dd.bit_length() - 1] == meet(a, e[k], e[j]), "independent meet vs prefix DP")
                check(num(a, e[j], e[k]) == bin(up[j] & down[k]).count("1"), "interval dynamic program")
    return total, cover_count, total * (total + 1) // 2


def labeled_orbits(n):
    # Exact orbits under adjacent transpositions; table maps 8-bit edge chunks.
    edges = list(itertools.combinations(range(n), 2))
    m = len(edges)
    moves = []
    width = (m + 7) // 8
    for k in range(n - 1):
        p = list(range(n))
        p[k], p[k + 1] = p[k + 1], p[k]
        perm = [edges.index(tuple(sorted((p[i], p[j])))) for i, j in edges]
        tabs = []
        for t in range(width):
            tabs.append([sum(1 << perm[8 * t + i] for i in bits(b) if 8 * t + i < m) for b in range(256)])
        while len(tabs) < 3:
            tabs.append([0] * 256)
        moves.append(tabs)
    seen = bytearray(1 << m)
    for g in range(1 << m):
        if seen[g]:
            continue
        seen[g] = 1
        todo = [g]
        while todo:
            h = todo.pop()
            x, y, z = h & 255, (h >> 8) & 255, h >> 16
            for a, b, c in moves:
                t = a[x] | b[y] | c[z]
                if not seen[t]:
                    seen[t] = 1
                    todo.append(t)
        yield g


def from_edges(n, edges):
    s = set(tuple(sorted(pair)) for pair in edges)
    return sum(1 << i for i, pair in enumerate(itertools.combinations(range(n), 2)) if pair in s)


def examples():
    def cycle(n):
        return [(i, (i + 1) % n) for i in range(n)]

    def k(a, b):
        return list(itertools.product(range(a), range(a, a + b)))

    prism = cycle(3) + [(x + 3, y + 3) for x, y in cycle(3)] + [(i, i + 3) for i in range(3)]
    cube = [(i, i ^ d) for i in range(8) for d in (1, 2, 4) if i < (i ^ d)]
    return [(s, n, from_edges(n, edges)) for s, n, edges in [
        ("C4", 4, cycle(4)), ("C5", 5, cycle(5)), ("K23", 5, k(2, 3)), ("K33", 6, k(3, 3)),
        ("prism", 6, prism), ("C6+chord", 6, cycle(6) + [(0, 3)]), ("C8", 8, cycle(8)),
        ("K44", 8, k(4, 4)), ("cube", 8, cube), ("P8", 8, [(i, i + 1) for i in range(7)]),
        ("cut8", 8, cycle(4) + [(0, 4), (4, 5), (5, 6), (6, 7), (7, 4)]),
        ("chord8", 8, cycle(8) + [(0, 3)]), ("star8", 8, [(0, i) for i in range(1, 8)])]]


def row_audit(a):
    # Exhaust the graph-variable part of the join invariant: all overlapping connected subsets.
    cn = connected(a)
    good = [s for s in range(1, len(cn)) if cn[s]]
    for i, x in enumerate(good):
        for y in good[:i]:
            if x & y:
                check(cn[x | y], "disconnected expansion")
    cc = components(a)
    for i in range(len(a)):
        actual = 0
        for s in good:
            if s >> i & 1:
                actual |= s
        check(actual == next(c for c in cc if c >> i & 1), "root universe is not component-full")


def cut_audit(n):
    # A counterexample would have cuts A=Reach(x), B=Reach(y), y in B-A, z in A-B and z != x.
    # Maximize the combined relation subject only to successor-closedness of A,B and one coclosure pass.
    # This overapproximates EVERY input pair simultaneously, not just the generated signed partitions.
    full = (1 << n) - 1
    tested = 0
    for a in range(1, full + 1):
        for b in range(1, full + 1):
            if not (b & ~a) or not (a & ~b):
                continue
            allowed = [(a if a >> i & 1 else full) & (b if b >> i & 1 else full) for i in range(n)]
            may = list(allowed)
            for i in range(n):
                for k in bits(full ^ allowed[i]):
                    may[i] &= allowed[k] | (1 << i)
            reach = rows(n, trans(n, pack(may)))
            for x in bits(a):
                check(not (reach[x] & a & ~b & ~(1 << x)), "surviving obstruction path")
            tested += 1
    return tested


def meet(a, u, v):
    # Union over all acceptable signed-block paths in the two operands' common lower interval.
    # None denotes no legal suffix; zero denotes the unique empty suffix.
    n = len(a)
    low, high = rows(n, diag(n)), rows(n, u & v)
    cn = connected(a)
    rr = 0
    for c in components(a):
        @lru_cache(None)
        def pool(p):
            if p == c:
                return 0
            val = None
            for q, part in chunks(n, c, cn, p, low, high):
                t = pool(q)
                if t is not None:
                    val = (0 if val is None else val) | t | part
            return val
        t = pool(0)
        check(t is not None, "no bottom")
        rr |= t
    return trans(n, rr)


def atlas():
    for n in range(9):
        print("cut-certificate", n, cut_audit(n))
    for n in range(8):
        count = elements = pairs = direct = hasse = 0
        for g in labeled_orbits(n):
            a = adj(n, g)
            row_audit(a)
            size = num(a)
            count += 1
            elements += size
            pairs += size * (size + 1) // 2
            if n <= 5:
                total, h, tested = poset(a)
                direct += tested
                hasse += h
        check(count == (1, 1, 2, 4, 11, 34, 156, 1044)[n], "graph orbit count")
        print("atlas", n, count, elements, pairs, "explicit-pairs", direct, "explicit-covers", hasse)
    for s, n, g in examples():
        row_audit(adj(n, g))
        print("interval-DP", s, n, g, num(adj(n, g)))


def forks(a):
    # Finite least-element poset: existence of joins for every cover fork implies all joins.
    e = enumerate_poset(a)
    n, m = len(a), len(e)
    check(m == num(a) == len(set(e)), "poset enumeration")
    lim = (1 << m) - 1
    cols = [0] * (n * n)
    for k, r in enumerate(e):
        for t in bits(r):
            cols[t] |= 1 << k
    up = []
    for r in e:
        u = lim
        for t in bits(r):
            u &= cols[t]
        up.append(u)
    ups = set(up)
    check(up[0] == lim and len(ups) == m, "missing bottom or antisymmetry")
    edges = tested = 0
    for k in range(m):
        todo = up[k] ^ (1 << k)
        out = []
        while todo:
            j = (todo & -todo).bit_length() - 1
            out.append(j)
            todo &= ~up[j]
        edges += len(out)
        for i, j in itertools.combinations(out, 2):
            check((up[i] & up[j]) in ups, "nonprincipal bounds of cover fork")
            tested += 1
    return m, edges, tested


def named():
    for s, n, g in examples():
        if n <= 5:
            print("direct", s, *poset(adj(n, g)))
        elif n == 6 or s in ("P8", "C8"):
            print("explicit-Hasse-forks", s, *forks(adj(n, g)))


def tiny():
    a = adj(3, 5)
    check(a == [2, 5, 2], "edge decoding")
    check(grow(a, 5, 1) == 1 and grow(a, 7, 1) == 7, "induced reachability")
    check(grow(a, 2, 1) == 0, "outside seed")
    check(connected(a) == [False, True, True, True, True, False, True, True], "connected masks")
    check(components(adj(4, 33)) == (3, 12), "two components")
    check(rows(3, 273) == [1, 2, 4] and put(3, 2, 4) == 256 and diag(3) == 273, "row packing")
    check(trans(3, pack([3, 6, 4])) == pack([7, 6, 4]), "two-step path")
    for n, g in [(0, 0), (1, 0), (2, 0), (2, 1), (3, 1), (3, 5), (3, 7), (4, 33), (4, 41)]:
        a = adj(n, g)
        rr = raw(a)
        ee = enumerate_poset(a)
        cc, cn = components(a), connected(a)
        check(set(ee) == rr and len(ee) == len(rr) == num(a), "literal vector enumeration")
        if n <= 3:
            by_axioms = {x for x in range(1 << (n * n)) if accepts(a, cn, cc, x)}
            check(rr == by_axioms, "literal vector vs row predicates")
        total, h, pairs = poset(a, extra=n <= 3)
        if n == 2 and g == 1:
            check((total, h, pairs) == (4, 4, 10), "two-point diamond")
        if n == 3 and g == 5:
            # An embedded meet need not be graph-admissible; joins are checked above.
            whole = set(enumerate_poset(adj(3, 7)))
            check(rr < whole, "connected graph ambient inclusion")
    # A cross-component nonempty relation need not embed by literal zero-extension into the full root system.
    check(not accepts(adj(3, 7), connected(adj(3, 7)), (7,), pack([3, 2, 4])), "missing cross roots")
    print("ordinary checks passed")


MUT = {
    1: ("& 1:", "& 0:"), 2: ("<< v", "<< u"), 3: ("<< u", "<< v"), 4: ("seed & s", "seed"),
    5: (" & s &", " &"), 6: ("== s", "!= s"), 7: ("i * n", "i + n"), 8: ("i * n", "i + n"),
    9: ("1 << i", "1"), 10: ("1 << k", "1 << i"), 11: ("|= a[k]", "&= a[k]"),
    12: ("not conn[b]", "False"), 13: ("rr[j] & ~b", "b & ~rr[j]"), 14: ("~(1 << i)", "~(1 << j)"),
    15: ("c ^ p", "c & p"), 16: ("1 + int", "1 - int"), 17: ("p | b", "p | left"),
    18: ("q if solid", "p if solid"), 19: ("(r & ~high[i])", "(r & high[i])"),
    20: ("put(n, i, r)", "put(n, i, b)"), 21: ("return 1", "return 0"),
    22: ("dp(c, q)", "int(q == c)"), 23: ("math.prod", "sum"),
    24: ("old | part", "old & part"), 25: ("sum(t)", "sum(t) + 1"),
    26: (" != ", " == "), 27: ("<< j", "<< i"), 28: ("1 << k", "1 << t"),
    29: ("u &= cols[t]", "u &= lim ^ cols[t]"), 30: ("lim ^ cols[t]", "cols[t]"),
    31: ("~(1 << k)", "(1 << k)"), 32: ("up[k] & up[j]", "up[k] ^ up[j]"),
    33: ("down[k] & down[j]", "down[k] ^ down[j]"),
}


def mutations():
    original = pathlib.Path(__file__).read_bytes()
    with tempfile.TemporaryDirectory() as td:
        path = pathlib.Path(td, "physical.py")
        for k, (before, after) in sorted(MUT.items()):
            lines = original.decode("ascii").splitlines()
            targets = [i for i, line in enumerate(lines) if line.endswith("  # m%02d" % k)]
            check(len(targets) == 1, "physical mutation site")
            i = targets[0]
            check(lines[i].count(before) == 1, "physical mutation match")
            lines[i] = lines[i].replace(before, after)
            mutant = ("\n".join(lines) + "\n").encode("ascii")
            path.write_bytes(mutant)
            check(path.read_bytes() == mutant, "physical write")
            for flags in [[], ["-O"]]:
                cmd = [sys.executable, "-B", "-S"] + flags + [str(path), "tiny"]
                p = subprocess.run(cmd, capture_output=True, timeout=30)
                check(p.returncode == 17 and p.stdout.startswith(b"REJECT ") and not p.stderr,
                      "mutant %d did not fail a mathematical check: %r %r" % (k, p.stdout, p.stderr[:160]))
    print("physical mutants rejected in both modes", len(MUT))


def main(args):
    if not args:
        tiny()
        mutations()
        atlas()
        named()
    elif args == ["tiny"]:
        tiny()
    elif args == ["mutations"]:
        mutations()
    elif len(args) == 3 and args[0] == "forks":
        print(*forks(adj(int(args[1]), int(args[2]))))
    elif args == ["atlas"]:
        atlas()
    elif args == ["named"]:
        named()
    elif len(args) == 3 and args[0] in ("graph", "hasse"):
        n, m = map(int, args[1:])
        check(n >= 0 and 0 <= m < (1 << (n * (n - 1) // 2)), "invalid graph")
        print(*poset(adj(n, m), emit=args[0] == "hasse"))
    elif len(args) == 5 and args[0] in ("interval", "cover", "bounds"):
        n, g, lo, hi = map(int, args[1:])
        a = adj(n, g)
        if args[0] == "interval":
            print(num(a, lo, hi))
        else:
            cn, cc = connected(a), components(a)
            check(all(accepts(a, cn, cc, x) and 0 <= x < (1 << (n * n)) for x in (lo, hi)), "invalid endpoint")
            if args[0] == "cover":
                print(int(not (lo & ~hi) and num(a, lo, hi) == 2))
            else:
                print(trans(n, lo | hi), meet(a, lo, hi))
    else:
        raise SystemExit("use graph, hasse, interval, atlas, named, tiny, mutations, or no arguments")


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except Mismatch as error:
        print("REJECT", error)
        sys.exit(17)
