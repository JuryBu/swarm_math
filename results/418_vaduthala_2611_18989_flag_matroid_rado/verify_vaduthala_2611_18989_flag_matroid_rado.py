from __future__ import annotations

import itertools
import os
import subprocess
import sys
import tempfile
from fractions import Fraction


def check(ok, label):
    if not ok:
        raise RuntimeError("REJECT: " + label)


def size(x):
    return bin(x).count("1")


def subsets(n):
    return range(1 << n)


def restr(a, b):
    return a & b == a


def ranks_from_bases(m, bases):
    bases = set(bases)
    check(bool(bases), "empty list of bases")
    total = 1 << m
    check(all(0 <= b < total for b in bases), "base outside ground")
    check(len({size(b) for b in bases}) == 1, "bases have unequal size")
    for a in bases:
        for b in bases:
            for i in range(m):
                if (a & ~b) >> i & 1:
                    ok = any(((b & ~a) >> j & 1) and (a ^ (1 << i) ^ (1 << j)) in bases for j in range(m))
                    check(ok, "basis exchange")
    return tuple(max(size(mask & b) for b in bases) for mask in subsets(m))


def uniform(m, r):
    return ranks_from_bases(m, [s for s in subsets(m) if size(s) == r])


def optional_matchings(n, right_rank, edges):
    by = [[] for _ in range(n)]
    for e, edge in enumerate(edges):
        by[edge[0]].append(e)

    def go(i, used, ids):
        if i == n:
            yield ids
            return
        yield from go(i + 1, used, ids)
        for e in by[i]:
            bit = 1 << edges[e][1]
            enlarged = used | bit
            if not used & bit and right_rank[enlarged] == size(enlarged):
                yield from go(i + 1, enlarged, ids + (e,))

    return list(go(0, 0, ()))


def domain(edges, ids):
    return sum(1 << edges[e][0] for e in ids)


def envelope(n, matches, edges, weights):
    best = [0] * (1 << n)
    for ids in matches:
        d = domain(edges, ids)
        w = sum(weights[e] for e in ids)
        best[d] = max(best[d], w)
    for i in range(n):
        bit = 1 << i
        for s in subsets(n):
            if s & bit:
                best[s] = max(best[s], best[s ^ bit])
    return tuple(best)


def independent_graph_rank(n, matches, edges, threshold):
    eligible = [ids for ids in matches if all(edges[e][2] > threshold for e in ids)]
    return envelope(n, eligible, edges, [1] * len(edges))


def offset_value(f, n, t):
    return tuple(max(f[d] - t * size(d) for d in subsets(n) if restr(d, s)) for s in subsets(n))


def flagsum(flags, a):
    return tuple(sum(x * r[s] for x, r in zip(a, flags)) for s in range(len(flags[0])))


def cuts(a):
    return tuple(sum(a[j + 1:]) for j in range(len(a)))


def snap(w, a, b):
    return sum(y for t, y in zip(cuts(a), b) if w > t)


def split_flag(f, n):
    levels = sorted({f[s | (1 << i)] - f[s] for s in subsets(n) for i in range(n) if not s >> i & 1} - {0})
    if not levels:
        return (), ()
    check(levels[0] > 0, "nonmonotone test data")
    flags = []
    for val in reversed(levels):
        r = [0] * len(f)
        for s in range(1, len(f)):
            t = s & (s - 1)
            r[s] = r[t] + int(f[s] - f[t] >= val)
        for s in subsets(n):
            for i in range(n):
                t = s | (1 << i)
                if r[t] - r[s] != int(f[t] - f[s] >= val):
                    return None
        flags.append(tuple(r))
    a = tuple(reversed([y - x for x, y in zip([0] + levels, levels)]))
    return tuple(flags), a


def verify(n, right, edges, matches, f, flags, a, alternatives):
    check(flagsum(flags, a) == f, "wrong flag sum")
    original = [edge[2] for edge in edges]
    cut = cuts(a)
    for i, t in enumerate(cut):
        v = flagsum(flags[:i + 1], a[:i + 1])
        check(offset_value(f, n, t) == v, "uniform price or prefix")
        check(envelope(n, matches, edges, [w - t for w in original]) == v, "edge-tax identity")
        check(independent_graph_rank(n, matches, edges, t) == flags[i], "strict threshold rank")
    witnessed = set()
    for ids in matches:
        d = domain(edges, ids)
        counts = tuple(sum(original[e] > t for e in ids) for t in cut)
        for s in subsets(n):
            if restr(d, s):
                targets = tuple(r[s] for r in flags)
                check(all(c <= r for c, r in zip(counts, targets)), "matching upper bounds")
                if counts == targets and all(snap(original[e], a, a) == original[e] for e in ids):
                    witnessed.add(s)
    check(len(witnessed) == 1 << n, "missing simultaneous exact-level witness")
    for b in alternatives:
        w = [snap(x, a, b) for x in original]
        check(envelope(n, matches, edges, w) == flagsum(flags, b), "changed coefficients")


def block_fixture(n):
    groups = [0, 1, 2, 3, 4, 5, 0, 1, 3, -1]
    m = len(groups)
    bases = [s for s in subsets(m) if size(s) == 6
             and {groups[j] for j in range(m) if s >> j & 1} == set(range(6))]
    right = ranks_from_bases(m, bases)
    weights = [9, 5, 2, 5, 2, 2, 6, 3, 1, 99]
    edges = []
    for i in range(n):
        choices = (0, 1, 2, 6, 7, 9) if i < 3 else (3, 4, 8, 9) if i < 5 else (5, 9)
        edges.extend((i, j, weights[j]) for j in choices)
    flags = []
    for cap in ((1, 0, 0), (2, 1, 0), (3, 2, 1)):
        flags.append(tuple(sum(min(size(s & g), c) for c, g in zip(cap, (7, 24, 32))) for s in subsets(n)))
    return right, edges, tuple(flags), (4, 3, 2)


def check_blocks(n):
    right, edges, flags, a = block_fixture(n)
    matches = optional_matchings(n, right, edges)
    f = envelope(n, matches, edges, [x[2] for x in edges])
    check(split_flag(f, n) == (flags, a), "inferred flag")
    b = (Fraction(1, 17), Fraction(23, 5), Fraction(3, 4))
    verify(n, right, edges, matches, f, flags, a, [(1, 73, 101), (101, 7, 1), b])
    return len(matches)


def probe():
    check(size(11) == 3 and size(0) == 0 and list(subsets(2)) == [0, 1, 2, 3], "mask arithmetic")
    check(restr(2, 6) and not restr(4, 3) and not restr(3, 1), "subset relation")
    check(uniform(3, 2) == (0, 1, 1, 2, 1, 2, 2, 2), "right rank")
    try:
        ranks_from_bases(4, [3, 12])
    except RuntimeError as ex:
        check("basis exchange" in str(ex), "unexpected malformed basis diagnostic")
    else:
        check(False, "accepted broken basis exchange")
    edges = [(0, 0, 9), (0, 1, 6), (1, 0, 4), (2, 2, -3)]
    right = uniform(3, 2)
    matches = optional_matchings(3, right, edges)
    check(len(matches) == 9, "count matchings")
    check(domain(edges, (1, 2)) == 3, "left domain")
    f = envelope(3, matches, edges, [x[2] for x in edges])
    check(f == (0, 9, 4, 10, 0, 9, 4, 10), "weighted optional matching")
    check(independent_graph_rank(3, matches, edges, 4) == (0, 1, 0, 1, 0, 1, 0, 1), "strict cut")
    check(offset_value(f, 3, 4) == (0, 5, 0, 5, 0, 5, 0, 5), "upper envelope price")
    check(split_flag(f, 3) is None, "reject order-sensitive assignment")
    check(cuts((4, 3, 2)) == (5, 2, 0), "suffix thresholds")
    check([snap(w, (4, 3, 2), (1, 7, 11)) for w in (-1, 0, 1, 2, 3, 5, 6, 9)]
          == [0, 0, 11, 11, 18, 18, 19, 19], "open cut and closed ceiling")
    right, edges, flags, a = block_fixture(3)
    check(flagsum(flags, a) == (0, 9, 9, 14, 9, 14, 14, 16), "direct sum rank table")
    check_blocks(3)
    # A flag of threshold matroids without simultaneous saturation is not sufficient on a fixed graph.
    bad = [(0, 0, 3), (0, 1, 1), (1, 0, 1)]
    m = optional_matchings(2, uniform(2, 2), bad)
    check(independent_graph_rank(2, m, bad, 1) == (0, 1, 0, 1), "threshold lower rank in near-miss")
    check(independent_graph_rank(2, m, bad, 0) == (0, 1, 1, 2), "threshold upper rank in near-miss")
    check(envelope(2, m, bad, (3, 1, 1))[3] == 3, "unsaturated nested cuts")
    # Identical consecutive constituents need not produce distinct bundle marginals.
    copy = [(0, 0, 8), (1, 0, 8)]
    k = optional_matchings(2, uniform(1, 1), copy)
    identical = ((0, 1, 1, 1), (0, 1, 1, 1), (0, 1, 1, 1))
    verify(2, uniform(1, 1), copy, k, (0, 8, 8, 8), identical, (2, 1, 5), [(9, 7, 2)])
    return True


def exhaustive(n, m, r, alphabet):
    edges = [(i, j, 0) for i in range(n) for j in range(m)]
    right = uniform(m, r)
    matches = optional_matchings(n, right, edges)
    possible = 0
    selected = 0
    zero = 0
    for w in itertools.product(alphabet, repeat=len(edges)):
        possible += 1
        f = envelope(n, matches, edges, w)
        result = split_flag(f, n)
        if result is None:
            continue
        flags, a = result
        if not a:
            zero += 1
            continue
        selected += 1
        current = [(i, j, x) for (i, j, _), x in zip(edges, w)]
        b = tuple(2 ** (2 * j + 1) for j in range(len(a)))
        verify(n, right, current, matches, f, flags, a, [b])
    return possible, selected, zero


MUTATIONS = (
    ('count("1")', 'count("0")'),
    ('range(1 << n)', 'range((1 << n) - 1)'),
    ('a & b == a', 'a & b == b'),
    ('and (a ^ (1 << i) ^ (1 << j)) in bases', 'or (a ^ (1 << i) ^ (1 << j)) in bases'),
    ('max(size(mask & b)', 'min(size(mask & b)'),
    ('if size(s) == r]', 'if size(s) == 0]'),
    ('by[edge[0]].append(e)', 'by[edge[1] % n].append(e)'),
    ('yield from go(i + 1, used, ids)', 'yield from ()'),
    ('not used & bit and right_rank', 'right_rank'),
    ('right_rank[enlarged] == size(enlarged)', 'right_rank[enlarged] <= size(enlarged)'),
    ('sum(1 << edges[e][0] for e in ids)', 'sum(1 << edges[e][1] for e in ids)'),
    ('w = sum(weights[e] for e in ids)', 'w = max((weights[e] for e in ids), default=0)'),
    ('best[d] = max(best[d], w)', 'best[d] = min(best[d], w)'),
    ('best[s] = max(best[s], best[s ^ bit])', 'best[s] = best[s]'),
    ('all(edges[e][2] > threshold', 'all(edges[e][2] >= threshold'),
    ('[1] * len(edges)', '[2] * len(edges)'),
    ('f[d] - t * size(d)', 'f[d] + t * size(d)'),
    ('if restr(d, s)) for s', 'if restr(s, d)) for s'),
    ('sum(x * r[s] for x, r', 'sum(x + r[s] for x, r'),
    ('sum(a[j + 1:])', 'sum(a[j:])'),
    ('if w > t)', 'if w >= t)'),
    ('for val in reversed(levels):', 'for val in levels:'),
    ('int(f[s] - f[t] >= val)', 'int(f[s] - f[t] > val)'),
    ('r[t] - r[s] != int(f[t] - f[s] >= val)', 'r[t] - r[s] == int(f[t] - f[s] >= val)'),
    ('[y - x for x, y in zip', '[y + x for x, y in zip'),
)


def mutations():
    with open(__file__, encoding="ascii", newline="") as fh:
        src = fh.read()
    head, delim, tail = src.partition("MUTATIONS = (")
    check(bool(delim), "mutation table partition")
    with tempfile.TemporaryDirectory(prefix="flag-ranks-") as tmp:
        path = os.path.join(tmp, "changed.py")
        for old, new in MUTATIONS:
            check(head.count(old) == 1, "mutation anchor: " + old)
            changed = head.replace(old, new, 1) + delim + tail
            with open(path, "w", encoding="ascii", newline="\n") as fh:
                fh.write(changed)
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [path, "--probe"]
            proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            check(proc.returncode != 0 and b"RuntimeError: REJECT:" in proc.stderr, "mutant survived: " + old)
    return len(MUTATIONS)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    probe()
    if sys.argv[1:] == ["--probe"]:
        print("probe passed")
        return
    check(not sys.argv[1:], "unexpected arguments")
    print("optional independent matching and rank-circuit probes passed")
    for n in (5, 6):
        print("partition fixture: n=%d matchings=%d" % (n, check_blocks(n)))
    for n, m, r, abc in ((4, 2, 2, (0, 1, 3)), (3, 3, 2, (0, 2))):
        total, selected, zero = exhaustive(n, m, r, abc)
        print("n=%d m=%d rank=%d tables=%d nonzero-flags=%d zero=%d" % (n, m, r, total, selected, zero))
    print("physical mutants killed: %d" % mutations())


if __name__ == "__main__":
    main()
