"""Independent finite audits. No solver or author's certificate is read. Run with Python 3.9+."""
import argparse
import ast
from collections import Counter
import hashlib
from heapq import heapify, heappop, heappush, nlargest
from itertools import combinations, permutations, product
from math import comb
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Check(Exception):
    pass


def need(condition, name):
    if not condition:
        raise Check(name)


def bits(indices):
    return sum(1 << i for i in indices)


def pc(x):
    return bin(x).count("1")


def sets(n, k):
    return [bits(p) for p in combinations(range(n), k)]


def pattern(x, pair):
    i, j = pair
    return ((x >> i) & 1) + 2 * ((x >> j) & 1)


def ordered(q):
    b = q + 1
    types = (0, 1, 2, 4, 3, 5, 6)
    fine = [v for v in types for _ in range(b * (q if pc(v) == 2 else 1))]
    m = 3 * q + 4
    need(len(fine) == b * m, "ordered.number")
    rows = [bits(j for j, v in enumerate(fine) if (v >> i) & 1) for i in range(3)]
    need({pc(x) for x in rows} == {b * (2 * q + 1)}, "ordered.mass")
    need(len(set(rows)) == 3 and not (rows[0] & rows[1] & rows[2]), "ordered.rows")
    # Non-interval fine cells, uniform size 3. Sorting by minimum in the underlying set, not group id.
    n = len(fine)
    cell = [((j, 2 * n - 1 - j, 2 * n + ((j + 7) % n))) for j in range(n)]
    for i, j in combinations(range(3), 2):
        bins = []
        widths = (2, b, b, q)
        for v, f in enumerate(widths):
            occ = [u for u, a in enumerate(fine) if pattern(a, (i, j)) == v]
            need(len(occ) == b * f, "ordered.label_totals")
            bins.extend([occ[h::f] for h in range(f)])
        bins.sort(key=lambda xs: min(y for z in xs for y in cell[z]))
        need(len(bins) == m and all(len(t) == b for t in bins), "ordered.equal")
        need(sorted(z for t in bins for z in t) == list(range(n)), "ordered.partition")
        code = [v for v, f in enumerate(widths) for _ in range(f)]
        got = [bits(z for c, t in zip(code, bins) if c & flag for z in t) for flag in (1, 2)]
        need(got == [rows[i], rows[j]], "ordered.decoder")
        need(got[0] & got[1], "ordered.not_disjoint")
    return len(fine), pc(rows[0])


def test_order():
    for q in list(range(1, 21)) + [31, 48]:
        ordered(q)
    need(ordered(3) == (52, 28), "ordered.q3")


def test_prefix():
    head = [x for x in range(64) if pc(x) <= 2]
    need(len(head) == 22, "prefix.head")
    for i, j in combinations(range(6), 2):
        need(Counter(pattern(v, (i, j)) for v in head) == dict(enumerate([11, 5, 5, 1])), "prefix.pair")
    for q in (1, 2, 3, 8):
        for a, b, c in combinations(range(6), 3):
            word = [((v >> a) & 1) | (((v >> b) & 1) << 1) | (((v >> c) & 1) << 2) for v in head]
            types = (0, 1, 2, 4, 3, 5, 6)
            need([word.count(x) for x in types] == [7, 4, 4, 4, 1, 1, 1], "prefix.triple")
            for v in types:
                goal = 7 * (q if pc(v) == 2 else 1)
                word.extend([v] * (goal - word.count(v)))
            need(len(word) == 7 * (3 * q + 4) and 7 not in word, "prefix.completion")
            # A nontrivial common balanced surjection: identity, then reversal.
            pi = list(range(len(word))) + list(reversed(range(len(word))))
            need(pi[:22] == list(range(22)) and set(Counter(pi).values()) == {2}, "prefix.pi")
            pulled = [word[i] for i in pi]
            for pair in combinations(range(3), 2):
                obs = Counter(pattern(v, pair) for v in pulled)
                need([obs[i] for i in range(4)] == [28, 14 * (q + 1), 14 * (q + 1), 14 * q], "prefix.pull")


def trimmed(x, a, k):
    t = (k + a - 1) // a
    old = [j for j in range(x.bit_length()) if (x >> j) & 1]
    return bits(t * j + u for i, j in enumerate(old) for u in range(k // a + (i < k % a)))


def test_lift():
    for n, a in ((4, 2), (6, 3), (5, 4)):
        fam = sets(n, a)
        for k in range(a, 4 * a + 2):
            t = (k + a - 1) // a
            f = [trimmed(x, a, k) for x in fam]
            need(len(set(f)) == len(fam) and all(pc(v) == k and v < 1 << (n * t) for v in f), "lift.size")
            for v, x in zip(f, fam):
                pr = bits(i for i in range(n) if v & (((1 << t) - 1) << (i * t)))
                need(pr == x, "lift.projection")
            for i, j, h in combinations(range(len(fam)), 3):
                if not fam[i] & fam[j] & fam[h]:
                    need(not f[i] & f[j] & f[h], "lift.triple")
    for q in range(1, 32):
        m, u = 3 * q + 4, 2 * q + 1
        need(2 * m - 3 * u == 5, "lift.slope")
        for c in (q + 1, 9 * (q + 1)):
            n, a = c * m, c * u
            for k in (a, a + 1, 5 * a - 1, 7 * (n + 1), 7 * (n + 1) + 1):
                t = (k + a - 1) // a
                need(a * (t - 1) < k <= a * t, "lift.ceiling")
                need(a * t * n < k * n + a * n, "lift.slack")
                if q == 3 and k >= 7 * (n + 1):
                    need(t * n <= 2 * k - 1, "lift.eventual")
                # Illustrate epsilon=P/Q: if slope gap fits half of epsilon, k large handles the ceiling.
                p, den = 1, 4
                if 5 * den <= p * u and 2 * n * den <= p * k:
                    need(2 * den * t * n <= (3 * den + 2 * p) * k, "lift.epsilon")


def rot(x, n):
    return ((x << 1) & ((1 << n) - 1)) + (x >> (n - 1))


def low_checks():
    for r in (1, 2, 3):
        n = 3 * r
        comp = sets(n, r)
        cover = []
        for i, j, k in combinations(range(len(comp)), 3):
            if comp[i] | comp[j] | comp[k] == (1 << n) - 1:
                cover.append((i, j, k))
        count = Counter(p for tr in cover for p in combinations(tr, 2))
        red = {tr[:2] for tr in cover}
        need(max(count.values()) == 1, "low.unique")
        need(all(sum(e in red for e in combinations(t, 2)) == 1 for t in cover), "low.endpoint")
    u = sets(5, 2)
    hist = Counter(sum(not (x & y) for x, y in combinations(t, 2)) for t in combinations(u, 3)
                   if t[0] | t[1] | t[2] == 31)
    need(hist == {2: 30}, "low.three")
    verts = sets(7, 4)
    d = {}
    norb = 0
    for a, b in combinations(verts, 2):
        if tuple(sorted((a, b))) in d:
            continue
        for _ in range(7):
            d[tuple(sorted((a, b)))] = norb
            a, b = rot(a, 7), rot(b, 7)
        norb += 1
    seed = 0x10c06504b060c672640001
    hist = Counter()
    for a, b, c in combinations(verts, 3):
        if not a & b & c:
            hist[sum((seed >> d[tuple(sorted(p))]) & 1 for p in combinations((a, b, c), 2))] += 1
    need((norb, len(d)) == (85, 595), "low.orbits")
    need(hist == {1: 413, 2: 532}, "low.four")


def edges_and_triples(w):
    pair = {(j, i): v for v, (j, i) in enumerate((j, i) for j in range(len(w)) for i in range(j))}
    tri = [(pair[k, j], pair[k, i], pair[j, i]) for i, j, k in combinations(range(len(w)), 3)
           if (w[i] & w[j] & w[k]) == 0]
    return len(pair), tri


# Referee's newly found families. Low six bits followed by 8 high bits; third family uses 10 bits only.
MIX = (
    967, 15416, 1479, 14904, 2531, 13852, 1753, 4811, 11572, 3299, 13084, 5331, 11052, 6371,
    10012, 2924, 4941, 11442, 6501, 9882, 3689, 12694, 5721, 10662, 7281, 9102, 5526, 10857,
    6566, 9817, 6826, 9557, 7736, 8647,
)
FIVE = (
    454, 569, 457, 566, 167, 856, 465, 558, 364, 659, 118, 905, 199, 824, 488, 535, 279, 744,
    428, 595, 109, 914, 205, 818, 151, 872, 302, 721, 348, 675, 468, 555, 230, 793, 395, 628,
    158, 865, 242, 781, 121, 902, 94, 929,
)


def shapes():
    need(len(MIX) == 34 and len({v >> 6 for v in MIX}) == 34, "shape.mixed_injective")
    need(all(pc(x & 63) == 3 and pc(x >> 6) == 4 and x < 1 << 14 for x in MIX), "shape.mixed_sizes")
    need(len(set(FIVE)) == 44 and all(pc(x) == 5 and x < 1024 for x in FIVE), "shape.five")
    need(len(sets(6, 3)) == 20, "shape.three")
    for k in range(3, 150):
        rep = k % 3 == 0 or k == 5 or any((k - 4 * t) % 3 == 0 for t in range(1, k // 4 + 1))
        need(rep, "shape.semigroup")
    # One representative for each residue, then add more threes.
    need([3 * s + 4 * t for s, t in ((2, 1), (1, 2), (0, 3))] == [10, 11, 12], "shape.residues")


def excluded(n, tri):
    """Return (no avoiding coloring, proved exclusions, decisions). Search never authorizes a proof.

    Literal 2*v+b means edge v is set to b. A forbidden pattern is a set of simultaneous literals.
    Valid binary rule: if D+x and E+opposite(x) are forbidden, so is D union E.
    Separate integer-bit pattern bookkeeping checks each such inference. Observed root assignments
    are logical consequences of the single color symmetry unit; backtracking never changes them.
    """
    f = []
    proof = []
    watch = [[] for _ in range(2 * n)]
    rank = [0] * n

    def record(p):
        i = len(f)
        f.append(p)
        proof.append(bits(p))
        if len(p) > 1:
            watch[p[0]].append(i)
            watch[p[1]].append(i)
        return i

    for t in tri:
        for v in t:
            rank[v] += 1
        for b in (0, 1):
            record([2 * v + b for v in t])
    marks, depth, cause = ([-1] * n for _ in range(3))
    trail, start = [], []
    cursor = 0
    fixed = 0

    def put(x, why):
        nonlocal fixed
        v = x >> 1
        need(marks[v] < 0, "proof.double_assign")
        if not start:
            # The other literals of the certified pattern already hold at root.
            p = proof[why]
            need(p & (1 << (x ^ 1)) and not p & ~(fixed | (1 << (x ^ 1))), "proof.root_unit")
            fixed |= 1 << x
        marks[v], depth[v], cause[v] = x & 1, len(start), why
        trail.append(x)

    def propagate():
        nonlocal cursor
        while cursor < len(trail):
            x = trail[cursor]
            cursor += 1
            wl, j = watch[x], 0
            while j < len(wl):
                i = wl[j]
                p = f[i]
                if p[0] == x:
                    p[0], p[1] = p[1], p[0]
                u = p[0]
                c = marks[u >> 1]
                if c == ((u & 1) ^ 1):
                    j += 1
                    continue
                z = 2
                while z < len(p) and marks[p[z] >> 1] == (p[z] & 1):
                    z += 1
                if z < len(p):
                    p[1], p[z] = p[z], p[1]
                    watch[p[1]].append(i)
                    wl[j] = wl[-1]
                    wl.pop()
                    continue
                if c >= 0:
                    return i
                put(u ^ 1, i)
                j += 1
        return -1

    queue = [(-r, v) for v, r in enumerate(rank)]
    heapify(queue)
    step, fails, guesses, next_reset, after = 4, 0, 0, 64, 64
    prev = [0] * n

    def back(d):
        nonlocal cursor
        if len(start) <= d:
            return
        pos = start[d]
        del start[d:]
        for y in trail[pos:]:
            v = y >> 1
            prev[v] = y & 1
            marks[v], depth[v], cause[v] = -1, -1, -1
            heappush(queue, (-rank[v], v))
        del trail[pos:]
        cursor = pos

    first = 2 * max(range(n), key=rank.__getitem__)
    put(first, record([first ^ 1]))
    seen = [-1] * n
    while True:
        i = propagate()
        if i < 0:
            if fails == next_reset:
                back(0)
                after += after // 8
                next_reset += after
                continue
            while queue:
                r, v = heappop(queue)
                if -r == rank[v] and marks[v] < 0:
                    break
            else:
                need(min(marks) >= 0 and all(len({marks[v] for v in t}) == 2 for t in tri), "proof.witness")
                return False, fails, guesses
            guesses += 1
            start.append(len(trail))
            put(2 * v + prev[v], -1)
            continue
        fails += 1
        blocked = proof[i]
        if not start:
            need(not blocked & ~fixed, "proof.root_conflict")
            return True, fails, guesses
        now, pending, new, j, skip = len(start), 0, [-1], len(trail) - 1, -1
        while True:
            for x in f[i]:
                v = x >> 1
                if v == skip or seen[v] == fails or depth[v] == 0:
                    continue
                seen[v] = fails
                rank[v] += step
                if depth[v] == now:
                    pending += 1
                else:
                    new.append(x)
            while seen[trail[j] >> 1] != fails:
                j -= 1
            x = trail[j]
            j -= 1
            pending -= 1
            if pending == 0:
                break
            skip = x >> 1
            i = cause[skip]
            need(i >= 0 and (blocked >> x) & 1 and (proof[i] >> (x ^ 1)) & 1, "proof.pivot")
            # Independent proof algebra on immutable bit masks, not the watch lists or search assignment.
            need(not (blocked >> (x ^ 1)) & 1 and not (proof[i] >> x) & 1, "proof.unambiguous_pivot")
            blocked = (blocked | proof[i]) & ~(3 << (2 * skip))
        new[0] = x
        need(bits(new) == blocked & ~fixed, "proof.exact_conclusion")
        if len(new) > 1:
            h = max(range(1, len(new)), key=lambda k: depth[new[k] >> 1])
            new[1], new[h] = new[h], new[1]
            d = depth[new[1] >> 1]
        else:
            d = 0
        back(d)
        put(x ^ 1, record(new))
        if fails % 20 == 0:
            step += max(1, step // 2)
        if step.bit_length() > 60:
            step = max(1, step >> 38)
            rank[:] = [u >> 38 for u in rank]
            queue = [(-rank[v], v) for v in range(n) if marks[v] < 0]
            heapify(queue)


def mini():
    # Exhaustive finite oracle on every subhypergraph of the four-edge index set.
    cand = list(combinations(range(4), 3))
    for s in range(16):
        triples = [t for j, t in enumerate(cand) if s & (1 << j)]
        ok = any(all(len({col[i] for i in t}) != 1 for t in triples) for col in product(range(2), repeat=4))
        need(excluded(4, triples)[0] != ok, "mini.exhaustive")
    fano = [(a - 1, b - 1, (a ^ b) - 1) for a, b in combinations(range(1, 8), 2) if b < (a ^ b)]
    need(len(fano) == 7 and excluded(7, fano)[0], "mini.fano")
    # Directly enumerate all 2^15 edge colorings of six vertices: 2 is the least mono count.
    es = list(combinations(range(6), 2))
    ts = [bits(es.index(e) for e in combinations(t, 2)) for t in combinations(range(6), 3)]
    least = min(sum((c & t) in (0, t) for t in ts) for c in range(1 << 15))
    need(least == 2, "mini.ramsey")


def plain_three():
    # Literal branch tree, no learned patterns, CNF, solver, or certificate.
    n, ts = edges_and_triples(sets(6, 3))
    pair = [[] for _ in range(n)]
    for a, b, c in ts:
        for v, e in ((a, (b, c)), (b, (c, a)), (c, (a, b))):
            pair[v].append(e)
    order = sorted(range(n), key=lambda i: -len(pair[i]))
    col = [0] * n

    def branch(j, x):
        stack, changed = [(j, x)], []
        try:
            while stack:
                v, y = stack.pop()
                if col[v] == -y:
                    return 1, True
                if col[v]:
                    continue
                col[v] = y
                changed.append(v)
                for a, b in pair[v]:
                    if col[a] == y:
                        stack.append((b, -y))
                    elif col[b] == y:
                        stack.append((a, -y))
            options = [i for i in order if not col[i]]
            if not options:
                return 1, False
            v = max(options, key=lambda h: sum((col[b] == 0) != (col[a] == 0) for a, b in pair[h]))
            a, red = branch(v, 1)
            b, blue = branch(v, -1)
            return a + b + 1, red and blue
        finally:
            for v in changed:
                col[v] = 0
    number, result = branch(order[0], 1)
    need(result and number == 3599, "plain.exhaustive")
    return number


def finite():
    shapes()
    print("direct 3-of-6 color tree:", plain_three(), "nodes")
    for name, w in (("three", sets(6, 3)), ("mixed", MIX), ("five", FIVE)):
        n, ts = edges_and_triples(w)
        no, fails, guesses = excluded(n, ts)
        need(no, "finite." + name)
        print(name, "vertices", len(w), "edges", n, "eligible", len(ts), "conflicts", fails, "branches", guesses)


def compose(g, h):
    return tuple(g[z] for z in h)


def test_group():
    # Scalar expansion and orbit decoder from the projection induction, including repeated letters.
    for u in ((0, 1), (0, 1, 0), (1, 3, 2, 1), (2, 2, 0, 1, 0)):
        a, b = sorted(set(u))[:2]
        shorter = list(u)
        shorter.remove(a)
        shorter.remove(b)
        rho = {}
        for z in sorted(set(permutations(u))):
            for j, c in enumerate(z):
                p = z[:j] + z[j + 1:]
                v = (c,) + tuple(shorter)
                o = tuple(sorted((tuple(sorted(p)), tuple(sorted(v)))))
                need(rho.setdefault(c, o) == o, "group.orbit")
                need(Counter(p + v) == Counter(z + tuple(shorter)), "group.expansion")
        need(rho[a] == rho[b] and len(set(rho.values())) < len(set(u)), "group.reduction")
    # Check left-vs-right order in the amplification against all S3 multipliers.
    g = list(permutations(range(3)))
    ident = (0, 1, 2)
    for r, h, t in product(g, repeat=3):
        inv = tuple(t.index(j) for j in range(3))
        v = compose(h, inv)
        need(compose(compose(r, v), t) == compose(r, h), "group.amplification")
        need(compose(t, inv) == ident, "group.inverse")
    for r in (1, 2, 4, 6):
        table = list(product(range(2), repeat=r + 1))
        for i, j in combinations(range(r + 1), 2):
            need(2 * sum(z[i] != z[j] for z in table) == len(table), "group.involution")
    # Concrete prefix-balancing check: m=3, V=7, H=2 gives mH<V; D=4=alphabet size.
    const = (1, 1, 3, 2, 4, 3)
    for tail in product(range(1, 5), repeat=3):
        blocks = const + tuple(x for j in range(7) for x in (tail[j % 3:] + tail[:j % 3]))
        residue = [blocks.count(i) % 7 for i in range(1, 5)]
        need(residue == [const.count(i) for i in range(1, 5)] and sum(residue) == 6, "group.residue")
    nr = [const.count(i) for i in range(1, 5)]
    prepend = list(range(1, 5)) + [i for i in range(1, 5) for _ in range(6 - nr[i - 1])]
    tail = (5, 6, 7)
    pi = prepend + list(const) + [v for j in range(7) for v in (tail[j % 3:] + tail[:j % 3])]
    need(len(pi) == 49 and pi[:4] == [1, 2, 3, 4] and set(Counter(pi).values()) == {7}, "group.balance")



def exhaustive_family(w):
    """SAT-free second route. Only two equal colors on a target triangle force the third.

    Lookahead scores select branches but never certify a contradiction. A failed probe must
    have conflicted through actual triangle placements. No learned constraint is used.
    """
    n, tri = edges_and_triples(w)
    links = [[] for _ in range(n)]
    for a, b, c in tri:
        links[a].append((b, c))
        links[b].append((c, a))
        links[c].append((a, b))
    col, path = [0] * n, []
    score = [len(t) for t in links]
    nodes, probes = 0, 0

    def place(v, y):
        pending = [(v, y)]
        while pending:
            v, y = pending.pop()
            if col[v]:
                if col[v] != y:
                    return False
                continue
            col[v] = y
            path.append(v)
            ok = True
            for a, b in links[v]:
                ca, cb = col[a], col[b]
                if not ca and not cb:
                    score[a] += 16
                    score[b] += 16
                elif ca == y:
                    if cb == y:
                        ok = False
                    elif not cb:
                        pending.append((b, -y))
                elif cb == y and not ca:
                    pending.append((a, -y))
            if not ok:
                return False
        return True

    def undo(j):
        while len(path) > j:
            v = path.pop()
            col[v] = 0
            for a, b in links[v]:
                if not col[a] and not col[b]:
                    score[a] -= 16
                    score[b] -= 16

    def visit():
        nonlocal nodes, probes
        nodes += 1
        if len(path) == n:
            need(all(len({col[v] for v in t}) == 2 for t in tri), "tree.model")
            return False
        # Ties use increasing edge index. Probe only to find forced moves or a strong split.
        top = nlargest(10, (v for v in range(n) if not col[v]), key=score.__getitem__)
        value, start = -1, len(path)
        for v in top:
            sizes = []
            for x in (1, -1):
                good = place(v, x)
                sizes.append(len(path) - start)
                undo(start)
                probes += 1
                if not good:
                    outcome = not place(v, -x) or visit()
                    undo(start)
                    return outcome
            z = 16 * sizes[0] * sizes[1] + sum(sizes)
            if z > value:
                value, best = z, v
        for x in (1, -1):
            outcome = not place(best, x) or visit()
            undo(start)
            if not outcome:
                return False
        return True

    need(place(max(range(n), key=score.__getitem__), 1), "tree.symmetry")
    need(visit(), "tree.avoider")
    return nodes, probes


QUICK = {"order": test_order, "prefix": test_prefix, "lift": test_lift, "low": low_checks, "shape": shapes,
         "group": test_group, "mini": mini, "plain": plain_three}


def style(path):
    s = path.read_bytes()
    need(s.endswith(b"\n") and b"\r" not in s and max(map(len, s.splitlines())) <= 115, "style.LF_width")
    need(not s.startswith(b"#!") and max(s) < 128, "style.ascii")
    tree = ast.parse(s)
    need(not any(isinstance(x, (ast.Assert, ast.Div)) for x in ast.walk(tree)), "style.ast")
    real = (x for x in ast.walk(tree) if isinstance(x, ast.Constant))
    need(all(isinstance(x.value, (str, bytes, int)) or x.value is None for x in real), "style.scalar")
    need(not any(isinstance(x, ast.Attribute) and x.attr == "write" + "_text" for x in ast.walk(tree)), "style.io")


# Mutation corpus: all are applied only to the operational source above this marker.
MUT = (
    ("order", "b = q + 1", "b = q + 2"),
    ("order", "(0, 1, 2, 4, 3, 5, 6)", "(0, 2, 1, 4, 3, 5, 6)"),
    ("order", "3 * q + 4\n", "3 * q + 3\n"),
    ("order", "occ[h::f]", "occ[0::f]"),
    ("order", "min(y for z in xs for y in cell[z])", "-min(y for z in xs for y in cell[z])"),
    ("order", "for flag in (1, 2)", "for flag in (2, 1)"),
    ("order", "widths = (2, b, b, q)", "widths = (1, b, b, q + 1)"),
    ("prefix", "if pc(x) <= 2", "if pc(x) < 2"),
    ("prefix", "7 * (q if pc(v) == 2 else 1)", "7 * (q if pc(v) == 1 else 1)"),
    ("prefix", "goal - word.count(v)", "goal + word.count(v)"),
    ("prefix", "list(reversed(range(len(word))))", "list(reversed(range(1, len(word))))"),
    ("prefix", "((v >> b) & 1) << 1", "((v >> a) & 1) << 1"),
    ("lift", "range(k // a + (i < k % a))", "range(k // a + (i <= k % a))"),
    ("lift", "t * j + u", "t * i + u"),
    ("lift", "t = (k + a - 1) // a", "t = k // a"),
    ("lift", "range(k // a + (i < k % a))", "range(k // a)"),
    ("lift", "3 * q + 4, 2 * q + 1", "3 * q + 5, 2 * q + 1"),
    ("low", "(x >> (n - 1))", "(x >> n)"),
    ("low", "seed = 0x10c06504b060c672640001", "seed = 0x10c06504b060c672640000"),
    ("low", "norb += 1", "norb += 2"),
    ("low", "red = {tr[:2] for tr in cover}", "red = {tr[::2] for tr in cover} | {tr[:2] for tr in cover}"),
    ("low", "sum(not (x & y) for x, y in combinations(t, 2))", "sum(bool(x & y) for x, y in combinations(t, 2))"),
    ("low", "u = sets(5, 2)", "u = sets(5, 3)"),
    ("shape", "967, 15416, 1479", "967, 967, 1479"),
    ("shape", "967, 15416, 1479", "966, 15416, 1479"),
    ("shape", "454, 569, 457", "454, 568, 457"),
    ("shape", "454, 569, 457", "454, 454, 457"),
    ("shape", "or k == 5 or", "or k == 4 or"),
    ("shape", "range(1, k // 4 + 1)", "range(1, k // 4)"),
    ("group", "return tuple(g[z] for z in h)", "return tuple(g[z] for z in g)"),
    ("group", "z[:j] + z[j + 1:]", "z[:j] + z[j:]"),
    ("group", "tuple(sorted((tuple(sorted(p)), tuple(sorted(v)))))", "(tuple(sorted(p)), tuple(sorted(v)))"),
    ("group", "v = compose(h, inv)", "v = compose(inv, h)"),
    ("group", "blocks.count(i) % 7", "blocks.count(i) % 6"),
    ("group", "range(6 - nr[i - 1])", "range(7 - nr[i - 1])"),
    ("mini", "record([2 * v + b for v in t])", "record([2 * v for v in t])"),
    ("mini", "blocked = (blocked | proof[i])", "blocked = (blocked & proof[i])"),
    ("mini", "put(u ^ 1, i)", "put(u, i)"),
    ("mini", "fixed |= 1 << x", "fixed |= 1 << (x ^ 1)"),
    ("plain", "red and blue", "red and not blue"),
)


def mutations():
    src = Path(__file__).read_bytes()
    before, after = src.split(b"\n# Mutation corpus:", 1)
    changes = set()
    with tempfile.TemporaryDirectory() as tmp:
        for i, (kind, old, new) in enumerate(MUT, 1):
            a, b = old.encode(), new.encode()
            need(a in before and a != b, "mutation.needle." + str(i))
            edit = before.replace(a, b, 1) + b"\n# Mutation corpus:" + after
            fingerprint = hashlib.sha256(edit).hexdigest()
            need(fingerprint not in changes, "mutation.duplicate")
            changes.add(fingerprint)
            path = Path(tmp, "mut_%02d.py" % i)
            path.write_bytes(edit)
            need(path.read_bytes() == edit, "mutation.physical")
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            out = subprocess.run(cmd + [str(path), "--case", kind], capture_output=True, timeout=30)
            need(out.returncode == 1 and out.stdout.startswith(b"FAIL ") and not out.stderr,
                 "mutation.survived.%02d" % i)
            print("%02d" % i, kind, fingerprint, out.stdout.decode().strip())
    print("distinct physical mutants killed:", len(changes))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--case", choices=tuple(QUICK))
    p.add_argument("--mutations", action="store_true")
    p.add_argument("--plain", choices=("three", "mixed", "five", "all"))
    args = p.parse_args()
    if args.case:
        QUICK[args.case]()
        print("PASS", args.case)
    elif args.plain:
        for tag, w in (("three", sets(6, 3)), ("mixed", MIX), ("five", FIVE)):
            if args.plain in (tag, "all"):
                print(tag, "SAT-free color tree: nodes, trial placements", *exhaustive_family(w), flush=True)
    elif args.mutations:
        mutations()
    else:
        style(Path(__file__))
        for tag in QUICK:
            if tag != "plain":
                QUICK[tag]()
        print("PASS profiles, stabilization, trimming, endpoint, cyclic witness, semigroup, small oracles")
        finite()
        print("PASS independent finite forcing; integer proof only")


if __name__ == "__main__":
    try:
        main()
    except (Check, IndexError, ValueError, RecursionError) as e:
        print("FAIL", str(e))
        sys.exit(1)
