#!/usr/bin/env python3
"""Independent small-graph oracle, strict move constructor, replay and mutation audit.
Run: PYTHONUTF8=0 python -B -S this_file.py   (also add -O).
No input, network, packages, cache, or output files are required.
"""
import ast
import sys
from collections import Counter, deque
from itertools import combinations
from math import gcd
from pathlib import Path
from random import Random

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class CheckError(Exception):
    pass


def ck(ok, why):
    if not ok:
        raise CheckError(why)


# Production kernels. No constructor routine consults the graph oracle.
def partitions(n, k, lo=1):
    if k == 1:
        if n >= lo:
            yield (n,)
        return
    for x in range(lo, n // k + 1):
        for tail in partitions(n - x, k - 1, x):
            yield (x,) + tail


def edges(s, allow_zero):
    out = set()
    # Multiset states, in increasing order; equal donors are interchangeable.
    for i, j in combinations(range(len(s)), 2):
        x, y = s[i], s[j]
        if x == 0 or (x == y and not allow_zero):
            continue
        ns = list(s)
        ns[i], ns[j] = x + x, y - x
        ck(min(ns) >= 0 and sum(ns) == sum(s), "edge escaped finite simplex")
        out.add(tuple(sorted(ns)))
    return out


def bfs(start, allow_zero):
    root = tuple(sorted(start))
    queue = deque([root])
    visited = {root}
    best = root[-1] - root[0]
    while queue:
        s = queue.popleft()
        best = min(best, s[-1] - s[0])
        for v in edges(s, allow_zero):
            if v not in visited:
                visited.add(v)
                queue.append(v)
    return best, len(visited)


def orbit(n, x):
    best = n
    w = x
    for _ in range(n):
        if w != 0:
            best = min(best, abs(n - 2 * w))
        w = (2 * w) % n
    return best


def predict(start):
    k = len(start)
    if k == 1:
        return 0
    if k == 2:
        return orbit(sum(start), start[0])
    g = gcd(*start)
    b = tuple(x // g for x in start)
    q, r = divmod(sum(b), k)
    if r == 0:
        return 0 if (q & (q - 1)) == 0 else 2 * g
    need = r if q % 2 == 0 else k - r
    return g if sum(x % 2 for x in b) >= need else 2 * g


def move(h, f, p, log):
    ck(0 <= f < len(h) and 0 <= p < len(h) and f != p, "move labels")
    a, b = h[f], h[p]
    ck(a > b >= 1, "strict move")
    h[f], h[p] = a - b, b + b
    log.append((f, p))


def replay(start, log):
    h = list(start)
    for i, j in log:
        ck(0 <= i < len(h) and 0 <= j < len(h) and i != j, "replay labels")
        debt = h[j]
        ck(debt >= 1 and h[i] - debt >= 1, "replay illegal")
        h[j] += debt
        h[i] -= debt
        ck(sum(h) == sum(start) and min(h) > 0, "replay invariant")
    return tuple(h)


def pair_until(h, x, y, want, log):
    total = h[x] + h[y]
    ck(x != y and total % 2 == 1 and 0 < want < total, "pair pre")
    for _ in range(total):
        if h[x] == want:
            return
        if h[x] > h[y]:
            move(h, x, y, log)
        else:
            move(h, y, x, log)
    raise CheckError("pair target not in orbit")


def absorb(h, p, u, v, d, log):
    m = h[p]
    ck(len({p, u, v}) == 3 and d >= 1 and m > 0, "absorb identities")
    ck(h[u] > d * m and h[v] > (d - 1) * m, "absorb budget")
    before = tuple(h)
    for j in range(d.bit_length()):
        f = u if (d >> j) & 1 else v
        move(h, f, p, log)
    ck(h[p] == m << d.bit_length() and h[u] == before[u] - m * d, "absorb result")


def one(h, active, log):
    ck(len(active) >= 3 and sum(h[i] for i in active) % 2 == 1
       and gcd(*(h[i] for i in active)) == 1, "one pre")
    while True:
        p = min(active, key=h.__getitem__)
        m = h[p]
        if m == 1:
            return p
        u = next(i for i in active if h[i] % m != 0)
        v = next(i for i in active if i != u and i != p)
        if h[v] < h[u]:
            if h[v] % m:
                u, v = v, u
            else:
                while h[u] > h[v]:
                    move(h, u, v, log)
        if h[u] >= m:
            absorb(h, p, u, v, h[u] // m, log)
        ck(min(h[i] for i in active) < m, "one minimum did not fall")


def freeze(h, active, t, log, reorder=False):
    ck(t >= 2 and t % 2 == 0 and len(active) >= 3, "freeze pre")
    ck(sum(h[i] for i in active) >= len(active) * t - 1, "freeze mass")
    p = one(h, active, log)
    ranks = sorted((i for i in active if i != p), key=h.__getitem__)
    u, v = ranks[-2], ranks[-1]
    while h[u] < t:
        move(h, v, u, log)
    if reorder and h[v] < h[u]:
        u, v = v, u
    ck(t <= h[u] and h[v] >= t, "failed to prepare pair")
    d = h[u] - t
    if d:
        absorb(h, p, u, v, d, log)
    rem = tuple(i for i in active if i != u)
    ck(h[u] == t and h[p] & (h[p] - 1) == 0, "wrong frozen value or bank")
    ck(sum(h[i] for i in rem) % 2 == 1 and gcd(*(h[i] for i in rem)) == 1,
       "lost primitive odd remainder")
    return rem, p


def finish(h, active, retire, low, log, seed=None, reorder=False):
    ck(len(active) == len(retire) + 2 and
       sum(h[i] for i in active) == sum(retire) + 2 * low + 1, "finish pre")
    original = tuple(active)
    p = seed
    for t in retire:
        active, p = freeze(h, active, t, log, reorder)
    ck(p in active and h[p] & (h[p] - 1) == 0, "final power witness")
    y = next(i for i in active if i != p)
    pair_until(h, p, y, low + 1, log)
    ck(sorted(h[i] for i in original) == sorted(tuple(retire) + (low, low + 1)),
       "wrong one-odd target")


def cup(h, z, f, p, log):
    c = h[z]
    ck(len({z, f, p}) == 3 and c > 0 and c % 2 == 0 and h[f] > c
       and h[p] % 2 == 1, "cup pre")
    before = list(h)
    move(h, f, z, log)
    pair_until(h, z, p, c, log)
    before[f] -= c
    before[p] += c
    ck(h == before, "cup endpoint")


def two(h, active, log):
    odds = [i for i in active if h[i] % 2]
    ck(2 <= len(odds) < len(active) and gcd(*(h[i] for i in active)) == 1, "two pre")
    count = len(odds)
    while True:
        ev = [i for i in active if h[i] % 2 == 0]
        z = min(ev, key=h.__getitem__)
        c = h[z]
        if c == 2:
            return z
        f = next((i for i in ev if h[i] % c != 0), None)
        odd_source = f is None
        if odd_source:
            f = next(i for i in active if h[i] % 2 and 2 * (h[i] % c) != c)
        p = next(i for i in active if h[i] % 2 and i != f)
        while h[f] > c:
            cup(h, z, f, p, log)
        if odd_source:
            rho = h[f]
            move(h, z, f, log)
            if 2 * rho > c:
                move(h, f, z, log)
        ck(sum(h[i] % 2 for i in active) == count and
           min(h[i] for i in active if h[i] % 2 == 0) < c, "two descent")


def trim(h, active, log):
    while True:
        odds = [i for i in active if h[i] % 2 == 1]
        count = len(odds)
        ck(count >= 2 and count % 2 == 0, "trim count")
        if count == 2:
            return
        i = odds[0]
        j = next((j for j in odds if h[j] != h[i]), None)
        if j is None:
            z = next(z for z in active if h[z] % 2 == 0 and h[z] != 2 * h[i])
            if h[z] > h[i]:
                move(h, z, i, log)
                i = z
            else:
                move(h, i, z, log)
            j = odds[1]
        f, p = (i, j) if h[i] > h[j] else (j, i)
        move(h, f, p, log)
        ck(sum(h[j] % 2 for j in active) == count - 2 and
           gcd(*(h[j] for j in active)) == 1, "trim result")


def construct(start):
    g = gcd(*start)
    h = [x // g for x in start]
    k = len(h)
    total = sum(h)
    q, r = divmod(total, k)
    s = k - r
    active = tuple(range(k))
    log = []
    ck(k >= 3 and predict(start) == 2 * g, "not in hard branch")
    if total % 2:
        if q % 2 == 0:
            e, a, c = q, k - (r + 1) // 2, (r - 1) // 2
            tag = "Oe"
        else:
            e, a, c = q - 1, (s - 1) // 2, r + (s - 1) // 2
            tag = "Oo"
        ck(a >= 1 and c >= 1 and e >= 2 and e % 2 == 0, "odd parameters")
        finish(h, active, (e,) * a + (e + 2,) * (c - 1), e + 1, log)
    else:
        trim(h, active, log)
        z = two(h, active, log)
        p, y = tuple(i for i in active if h[i] % 2 == 1)
        if q % 2 == 0 and r == 0:
            t, tag = q - 1, "Ei"
            retire, low = (q,) * (k - 3), q
        elif q % 2 == 0:
            t, tag = q + 1, "Eii"
            a, c = k - 1 - r // 2, r // 2 - 1
            retire, low = (q,) * a + (q + 2,) * (c - 1), q + 1
        else:
            t, tag = q, "Eiii"
            a, c = (s - 2) // 2, r + (s - 2) // 2
            retire, low = (q - 1,) * a + (q + 1,) * (c - 1), q
        while h[p] > t:
            cup(h, z, p, y, log)
        while h[p] < t:
            f = next(i for i in active if i != z and i != p and h[i] >= 3)
            cup(h, z, f, p, log)
        rem = tuple(i for i in active if i != p)
        ck(h[p] == t and h[z] == 2 and sum(h[i] % 2 for i in rem) == 1
           and gcd(*(h[i] for i in rem)) == 1, "residual invariant")
        finish(h, rem, retire, low, log, z, tag == "Ei")
    ck(max(h) - min(h) == 2 and min(h) >= 1, "construct spread")
    end = tuple(g * x for x in h)
    ck(replay(start, log) == end, "scaled replay mismatch")
    return tag, end, log


# Audit harness (not used to produce predictions or to find construction moves).
# Exactly two distinct, unique-in-function source replacements per production kernel.
# Each replacement changes behavior; reachability mutants leave sums unchanged.
MUTATIONS = {
    "partitions": [("if n >= lo:", "if n > lo:"), ("n // k + 1", "n // k")],
    "edges": [("x == y and not allow_zero", "x == y"), ("x + x, y - x", "x, y")],
    "bfs": [("min(best, s[-1] - s[0])", "max(best, s[-1] - s[0])"),
            ("queue.append(v)", "pass")],
    "orbit": [("abs(n - 2 * w)", "abs(n - w)"), ("(2 * w) % n", "w % n")],
    "predict": [("else 2 * g\n    need", "else g\n    need"),
                ("for x in b) >= need", "for x in b) > need")],
    "move": [("a - b, b + b", "b + b, a - b"), ("log.append((f, p))", "log.append((p, f))")],
    "replay": [("h[j] += debt", "h[j] -= debt"), ("h[i] -= debt", "h[i] += debt")],
    "pair_until": [("if h[x] == want:", "if h[y] == want:"),
                   ("move(h, x, y, log)", "move(h, y, x, log)")],
    "absorb": [("if (d >> j) & 1 else", "if not (d >> j) & 1 else"),
               ("range(d.bit_length())", "range(d.bit_length() - 1)")],
    "one": [("if m == 1:", "if m <= 2:"), ("h[u] // m, log", "h[u] // m + 1, log")],
    "freeze": [("d = h[u] - t", "d = h[u] - t + 1"),
               ("return rem, p", "return rem, u")],
    "finish": [("low + 1, log)", "low, log)"), ("for t in retire:", "for t in ():")],
    "cup": [("move(h, f, z, log)", "move(h, z, f, log)"),
            ("pair_until(h, z, p, c, log)", "pair_until(h, z, p, c + 1, log)")],
    "two": [("if c == 2:", "if c <= 4:"),
            ("move(h, z, f, log)", "move(h, f, z, log)")],
    "trim": [("if count == 2:", "if count <= 4:"),
             ("move(h, f, p, log)", "move(h, p, f, log)")],
    "construct": [('t, tag = q - 1, "Ei"', 't, tag = q + 1, "Ei"'),
                  ("k - (r + 1) // 2", "k - (r - 1) // 2")],
}


def probes(key):
    if key == "partitions":
        ck(list(partitions(6, 3)) == [(1, 1, 4), (1, 2, 3), (2, 2, 2)], "parts")
    elif key == "edges":
        ck(edges((2, 2), True) == {(0, 4)} and not edges((2, 2), False)
           and edges((1, 6), True) == {(2, 5)} and not edges((0, 4), True), "edges")
    elif key == "bfs":
        ck(bfs((1, 6), False) == (1, 3) and bfs((2, 2), True) == (0, 2), "bfs")
    elif key == "orbit":
        ck(orbit(7, 1) == 1 and orbit(4, 2) == 0 and orbit(17, 3) == 3, "orbit")
    elif key == "predict":
        ck(predict((1, 1, 7)) == 2 and predict((1, 1, 2)) == 1, "predict")
    elif key == "move":
        v, log = [9, 2, 3], []
        move(v, 0, 1, log)
        ck(v == [7, 4, 3] and log == [(0, 1)], "move")
    elif key == "replay":
        ck(replay((9, 2, 3), [(0, 1), (1, 2)]) == (7, 1, 6), "replay")
    elif key == "pair_until":
        v = [4, 3]
        pair_until(v, 0, 1, 2, [])
        ck(v == [2, 5], "pair")
    elif key == "absorb":
        v = [1, 8, 6]
        absorb(v, 0, 1, 2, 6, [])
        ck(v == [8, 2, 5], "absorb")
    elif key == "one":
        v = [2, 3, 4]
        p = one(v, (0, 1, 2), [])
        ck(v[p] == 1, "one")
    elif key == "freeze":
        v = [1, 5, 7]
        rem, p = freeze(v, (0, 1, 2), 4, [])
        ck(v == [2, 4, 7] and rem == (0, 2) and p == 0, "freeze")
    elif key == "finish":
        v = [2, 5]
        finish(v, (0, 1), (), 3, [], 0)
        # The final unordered target alone would not detect swapping the prescribed bank.
        ck(v == [4, 3], "finish labeled target")
        v = [1, 5, 7]
        finish(v, (0, 1, 2), (4,), 4, [])
        ck(sorted(v) == [4, 4, 5], "finish three")
    elif key == "cup":
        v = [9, 2, 3]
        cup(v, 1, 0, 2, [])
        ck(v == [7, 2, 5], "cup")
    elif key == "two":
        for start in [(4, 3, 1), (6, 8, 5, 7), (6, 5, 7)]:
            v = list(start)
            p = two(v, tuple(range(len(v))), [])
            ck(v[p] == 2 and sum(x % 2 for x in v) == 2, "two")
    elif key == "trim":
        for start in [(5, 5, 5, 5, 2), (1, 1, 1, 1, 8), (1, 3, 5, 7)]:
            v = list(start)
            trim(v, tuple(range(len(v))), [])
            ck(sum(x % 2 for x in v) == 2 and min(v) > 0, "trim")
    elif key == "construct":
        for start, tag in [((1, 2, 15), "Ei"), ((1, 2, 2, 4, 4), "Oe")]:
            branch, out, _ = construct(start)
            ck(branch == tag and max(out) - min(out) == 2, "construct")
    else:
        raise CheckError("undeclared production kernel")


def engineering(src):
    ck(b"\r" not in src and src.endswith(b"\n"), "not UTF-8 LF")
    tree = ast.parse(src.decode("utf-8"), feature_version=(3, 9))
    for node in ast.walk(tree):
        ck(not isinstance(node, (ast.Div, ast.Assert)), "division/assert")
        ck(not isinstance(node, ast.Constant) or not isinstance(node.value, (float, complex)),
           "non-integer literal")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            ck(isinstance(node.right, ast.Constant) and type(node.right.value) is int
               and node.right.value >= 0, "unchecked exponent")
    lines = src.decode("utf-8").splitlines(keepends=True)
    defs = {x.name: x for x in tree.body if isinstance(x, ast.FunctionDef)}
    kernel_names = {name for name, node in defs.items()
                    if defs["partitions"].lineno <= node.lineno <= defs["construct"].lineno}
    ck(kernel_names == set(MUTATIONS), "kernel roster mismatch")
    killed = 0
    for key, changes in MUTATIONS.items():
        fn = defs[key]
        body = "".join(lines[fn.lineno - 1:fn.end_lineno])
        ck(len(set(a for a, b in changes)) == len(changes) >= 2, "mutation uniqueness")
        real = globals()[key]
        probes(key)
        for old, new in changes:
            ck(old != new and body.count(old) == 1, "nonunique anchor: " + key)
            try:
                exec(compile(body.replace(old, new), "<mutant>", "exec"), globals())
                try:
                    probes(key)
                except CheckError:
                    killed += 1
                else:
                    raise CheckError("mutant survived: " + key + " / " + old)
            finally:
                globals()[key] = real
    return len(kernel_names), killed



def independent_checks():
    # Count sorted partitions independently by stars-and-bars cut sets (k<=5).
    # Rebuild the labelled one-step oracle by donor/receiver ORDERED loops.
    nstates = 0
    for k, upper in ((2, 60), (3, 24), (4, 18), (5, 16)):
        for n in range(k, upper + 1):
            expected = set()
            for cuts in combinations(range(1, n), k - 1):
                ends = (0,) + cuts + (n,)
                comp = tuple(ends[i+1] - ends[i] for i in range(k))
                expected.add(tuple(sorted(comp)))
            got = list(partitions(n, k))
            ck(len(got) == len(expected) and set(got) == expected, "partition completeness")
            # The zero-padded multisets are obtained by shifting all coordinates
            # in partitions(n+k,k) down by one. Compare edges for BOTH rules.
            for st in partitions(n + k, k):
                h = tuple(t - 1 for t in st)
                for empties in (False, True):
                    truth = set()
                    for f in range(k):
                        for p in range(k):
                            if f == p or h[p] < 1 or h[f] < h[p] + (not empties):
                                continue
                            result = list(h)
                            result[f] -= h[p]
                            result[p] += h[p]
                            truth.add(tuple(sorted(result)))
                    ck(truth == edges(h, empties), "ordered edge mismatch")
                nstates += 1
    return nstates

def exhaustive():
    rows = []
    for k, upper in ((2, 60), (3, 24), (4, 18), (5, 16)):
        starts = sums_pos = sums_zero = hard = 0
        for n in range(k, upper + 1):
            group = ((x, n - x) for x in range(1, n)) if k == 2 else partitions(n, k)
            for s in group:
                want = predict(s)
                a, av = bfs(s, False)
                b, bv = bfs(s, True)
                ck(a == want == b, "oracle mismatch " + str((s, want, a, b)))
                if k >= 3 and want == 2 * gcd(*s):
                    construct(s)
                    hard += 1
                starts += 1
                sums_pos += av
                sums_zero += bv
        rows.append((k, upper, starts, sums_pos, sums_zero, hard))
    ck(predict((37,)) == 0 and bfs((37,), True) == (0, 1), "one field")
    return rows


def adversaries():
    rng = Random(27901)
    tags = ("Oe", "Oo", "Ei", "Eii", "Eiii")
    counts, uniq, examples = Counter(), set(), []
    # Draw strata before drawing entries, not by mining BFS or constructor output.
    # Prescribe o odd coordinates, use positive minima and distribute pairs.
    for _ in range(120000):
        if all(counts[b] >= 180 for b in tags):
            break
        k = rng.randrange(3, 13)
        g = rng.choice((1, 1, 1, 2, 3))
        n = rng.randrange(2 * k + 1, 200 // g + 1)
        q, r = divmod(n, k)
        if r == 0:
            if q & (q - 1) == 0:
                continue
            possible = list(range(1 if n % 2 else 2, k + 1, 2))
        else:
            needed = r if q % 2 == 0 else k - r
            possible = list(range(1 if n % 2 else 2, needed, 2))
        if not possible:
            continue
        if n % 2:
            tag = "Oe" if q % 2 == 0 else "Oo"
        else:
            tag = ("Ei" if r == 0 else "Eii") if q % 2 == 0 else "Eiii"
        if counts[tag] >= 180:
            continue
        o = rng.choice(possible)
        v = [1] * o + [2] * (k - o)
        pairs = (n - sum(v)) // 2
        # Alternate concentrated, dispersed and nearly-uniform starts.
        order = list(range(k))
        rng.shuffle(order)
        style = rng.randrange(3)
        for j in range(pairs):
            idx = order[0] if style == 0 else (rng.randrange(k) if style == 1 else order[j % k])
            v[idx] += 2
        if gcd(*v) != 1:
            continue
        key = tuple(sorted(g * x for x in v))
        if key in uniq:
            continue
        uniq.add(key)
        rng.shuffle(v)
        examples.append((tag, tuple(g * x for x in v)))
        counts[tag] += 1
    ck(all(counts[t] == 180 for t in tags), "insufficient adversaries")
    # Explicit k=12 and N=200 boundary; M=100, q=8, r=4, 2 odd < 4.
    examples.append(("Eii", tuple(2 * x for x in [1, 1] + [2] * 9 + [80])))
    num = maxlen = maxk = maxn = scaled = 0
    strata = Counter()
    for tag, s in examples:
        got, end, log = construct(s)
        ck(got == tag and max(end) - min(end) == 2 * gcd(*s), "adversarial endpoint")
        num += len(log)
        maxlen = max(maxlen, len(log))
        maxk = max(maxk, len(s))
        maxn = max(maxn, sum(s))
        scaled += gcd(*s) > 1
        strata[tag] += 1
    ck(maxk == 12 and maxn == 200 and scaled > 0, "coverage boundary")
    return sorted(strata.items()), num, maxlen, scaled


def main():
    src = Path(__file__).read_bytes()
    functions, killed = engineering(src)
    oracle_states = independent_checks()
    rows = exhaustive()
    strata, steps, longest, scaled = adversaries()
    print("CHECKED kernels=%d destructive_mutants=%d" % (functions, killed))
    print("ordered_edge_crosscheck_states=%d both_semantics" % oracle_states)
    print("k Nmax starts positive_visits nonnegative_visits hard_constructed")
    for row in rows:
        print(*row)
    print("adversarial", *("%s:%d" % p for p in strata))
    print("strict_steps=%d longest=%d scaled_starts=%d max_k=12 max_N=200" %
          (steps, longest, scaled))
    print("PASS")


if __name__ == "__main__":
    main()
