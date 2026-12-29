"""Independent finite checks for semigroup gap equidistribution; Python 3.9+, offline."""
from collections import Counter
from functools import lru_cache
from itertools import permutations, product
from math import gcd, prod
from random import Random
import sys


def check(test, *detail):
    if not test:
        raise ValueError(repr(detail))


@lru_cache(None)
def gaps(gens):
    # Stop at a full block of min(gens) consecutive hits, not a predicted genus/conductor.
    check(gens and min(gens) > 0 and gcd(*gens) == 1, gens)
    a = min(gens)
    hit = [True]
    run = 1
    holes = []
    while run < a:
        x = len(hit)
        ok = any(x >= g and hit[x - g] for g in gens)
        hit.append(ok)
        if ok:
            run += 1
        else:
            run = 0
            holes.append(x)
    return tuple(holes)


def counts(items, m):
    freq = [0] * m
    for x in items:
        freq[x % m] += 1
    return tuple(freq)


def sig(items, m):
    fold, upper = [], []
    for x in items:
        r = x % m
        s = min(r, m - r)
        fold.append(s)
        if 2 * r > m:
            upper.append(s)
    return sorted(fold), len(upper) % 2, sum(upper) % m


def signed_divisor(left, right, m):
    # Enumerate only branches whose current difference gcd could have divisor m.
    # The terminal check uses the actual integer b_(pi,e), not a folded signature.
    def visit(i, remaining, neg, total, common):
        if not remaining:
            return neg % 2 == 0 and gcd(common, total) % m == 0
        for j, b in enumerate(remaining):
            rest = remaining[:j] + remaining[j + 1:]
            for e in (1, -1):
                nxt = gcd(common, left[i] - e * b)
                if nxt % m == 0 and visit(i + 1, rest, neg + (e < 0), total + (b if e < 0 else 0), nxt):
                    return True
        return False
    return visit(0, tuple(right), 0, 0, 0)


def literal_gcd_set(left, right):
    values = set()
    for bs in permutations(right):
        for es in product((1, -1), repeat=len(left)):
            if sum(e < 0 for e in es) % 2:
                continue
            t = sum(b for e, b in zip(es, bs) if e < 0)
            values.add(gcd(t, *(a - e * b for a, b, e in zip(left, bs, es))))
    return values


def subsets(items):
    even, odd = (0,), ()
    for x in items:
        even, odd = even + tuple(x + y for y in odd), odd + tuple(x + y for y in even)
    return even, odd


def vertices(tree, scale=1):
    if tree is None:
        return
    a, b, lt, rt = tree
    if a == 1:
        yield from vertices(lt, scale)
    elif b == 1:
        yield from vertices(rt, scale)
    else:
        yield scale, a, b
        yield from vertices(lt, scale * a)
        yield from vertices(rt, scale * b)


def chain(pairs):
    tree = None
    for a, b in pairs:
        tree = a, b, tree, None
    return tree


def is_member(y, gs):
    possible = [True]
    for x in range(1, y + 1):
        possible.append(any(x >= a and possible[x - a] for a in gs))
    return possible[y]


def minimal(gs):
    unique = sorted(set(gs))
    return tuple(x for x in unique if not is_member(x, tuple(a for a in unique if a < x)))


def telescopic(gs):
    d = gs[0]
    for i, y in enumerate(gs[1:], 1):
        e = gcd(d, y)
        if not is_member((d // e) * y, gs[:i]):
            return False
        d = e
    return d == 1


def free_tree(gs):
    pairs = []
    d = gs[0]
    for i, y in enumerate(gs[1:], 1):
        e = gcd(d, y)
        c, z = d // e, y // e
        check(gcd(c, z) == 1 and is_member(z, tuple(w // d for w in gs[:i])), gs, i)
        pairs.append((c, z))
        d = e
    check(d == 1, gs)
    return chain(pairs)


def compound(aa, bb):
    bs = [prod(bb[:i]) for i in range(len(aa) + 1)]
    gs = tuple(b * prod(aa[i:]) for i, b in enumerate(bs))
    tree = chain(tuple(zip(aa, bs[1:])))
    return gs, tree


def check_box(aa, gs, holes):
    g = gs[0]
    box = [sum(z * x for z, x in zip(row, gs[1:])) for row in product(*(range(a) for a in aa))]
    check(len(box) == g and len(set(x % g for x in box)) == g, aa, gs)
    hs = set(holes)
    check(all(x not in hs and (x < g or x - g in hs) for x in box), gs, box)
    n = 0
    for d in range(2, min(g, 36) + 1):
        if g % d:
            continue
        # Evaluate the pole formula without complex arithmetic:
        # (1-x)(g*H - sum(w*x**w)) - g vanishes modulo 1+x+...+x**(d-1).
        c = [g * v for v in counts(holes, d)]
        for w in box:
            c[w % d] -= w
        diff = [c[i] - c[i - 1] - (g if i == 0 else 0) for i in range(d)]
        check(len(set(diff)) == 1, "pole", gs, d)
        n += 1
    return n


def bulk():
    rng = Random(482159)
    totals = Counter()
    seen_gaps = set()
    accepted = Counter()

    def examine(family, gs, tree, aa=None):
        holes = gaps(tuple(sorted(set(gs))))
        seen_gaps.add(holes)
        vs = tuple(vertices(tree))
        d = prod(a * b for t, a, b in vs)
        u = tuple(x for t, a, b in vs for x in (t, t * a * b))
        v = tuple(x for t, a, b in vs for x in (t * a, t * b))
        check(sum(t * (a - 1) * (b - 1) for t, a, b in vs) == 2 * len(holes), gs)
        if aa is not None:
            totals["pole_instances"] += check_box(aa, gs, holes)
        eu, ou = subsets(u)
        ev, ov = subsets(v)
        lhs, rhs = eu + ov, ou + ev
        bg = literal_gcd_set(u, v) if len(u) <= 4 else None
        if vs and bg is not None:
            check(0 not in bg, "zero", vs)
        for m in range(1, 37):
            oracle = len(set(counts(holes, m))) == 1
            unit = gcd(d, m) == 1
            a1 = unit and (m == 1 or sig(u, m) == sig(v, m))
            a2 = unit and signed_divisor(u, v, m)
            a3 = unit and counts(lhs, m) == counts(rhs, m)
            check(oracle == a1 == a2 == a3, family, gs, m, oracle, a1, a2, a3)
            if bg is not None:
                check(oracle == (unit and any(b % m == 0 for b in bg)), gs, m, bg)
            if oracle:
                check(len(holes) % m == 0, gs, m)
                accepted[family] += 1
            totals[family] += 1
        return holes, u, v

    datasets = {((), ())}
    for k in (1, 2):
        for aa in product(range(1, 5), repeat=k):
            for bb in product(range(1, 6), repeat=k):
                if all(gcd(aa[i], prod(bb[:i + 1])) == 1 for i in range(k)):
                    datasets.add((aa, bb))
    for k in (3, 4):
        for _ in range(250):
            aa, bb = [], []
            for i in range(k):
                b = rng.randint(1, 5)
                bb.append(b)
                aa.append(rng.choice([x for x in range(1, 6) if gcd(x, prod(bb)) == 1]))
            datasets.add((tuple(aa), tuple(bb)))
    datasets.update([((2, 5), (3, 3)), ((2, 2), (3, 3)), ((2, 3), (1, 5)), ((2, 1), (3, 2))])
    examples = {}
    for aa, bb in sorted(datasets):
        gs, tree = compound(aa, bb)
        res = examine("compound", gs, tree, aa)
        if (aa, bb) in [((2, 3), (1, 5)), ((2, 5), (3, 3)), ((2, 2), (3, 3))]:
            examples[gs] = res
    holes, u, v = examples[(6, 3, 5)]
    box = [i * 3 + j * 5 for i in range(2) for j in range(3)]
    check(holes == (1, 2, 4, 7) and sum(w * (-1) ** w for w in box) == -3, "ex1")
    check(counts(holes, 2) == (2, 2) and counts(holes, 4) == (1, 1, 1, 1), "ex1 uniform")
    holes, u, v = examples[(10, 15, 9)]
    check(tuple(x % 7 for x in u) == (1, 3, 5, 2) and tuple(x % 7 for x in v) == (5, 2, 3, 1), "ex2")
    check(counts(holes, 7) == (3,) * 7, "ex2 counts")
    for pair in ((2, 3), (5, 9)):
        check(len(set(counts(gaps(pair), 7))) > 1, "ex2 local", pair)
    holes, u, v = examples[(4, 6, 9)]
    check(sig(u, 7) == ([1, 2, 2, 3], 0, 5) and sig(v, 7) == ([1, 2, 2, 3], 0, 4), "ex3 folds")
    check(holes == (1, 2, 3, 5, 7, 11) and counts(holes, 6) == (0, 2, 1, 1, 0, 2), "ex3")

    frees = {(120, 180, 100, 55, 22), (12, 18, 13), (8, 4, 2, 5), (8, 12, 3), (6, 9, 15, 2)}
    for _ in range(140):
        gs = (1,)
        for i in range(rng.randint(2, 4)):
            b = sum(rng.choice(gs) for j in range(rng.randint(1, 3)))
            a = rng.choice([x for x in range(1, 6) if gcd(x, b) == 1])
            gs = tuple(a * z for z in gs) + (b,)
        frees.add(gs)
    for gs in sorted(frees):
        check(telescopic(gs), gs)
        examine("free", gs, free_tree(gs))

    two = ((2, 3), (2, 5), (3, 4), (3, 5))
    nf = set()
    for l, r in product(two, repeat=2):
        for a in range(4, 12):
            for b in range(4, 12):
                if gcd(a, b) != 1 or not is_member(a, r) or not is_member(b, l):
                    continue
                gs = tuple(a * x for x in l) + tuple(b * x for x in r)
                lt, rt = (*l, None, None), (*r, None, None)
                examine("binary", gs, (a, b, lt, rt))
                mins = minimal(gs)
                if len(mins) == 4 and not any(telescopic(s) for s in permutations(mins)):
                    nf.add(mins)
    check((10, 14, 15, 21) in nf, "missing non-free CI witness")
    # Both orientations, with nonempty but trivial presentations inside discarded edges.
    # Such a discarded sibling must represent N_0; nested degenerate presentations can do so.
    lt = (2, 3, None, None)
    trivial = (2, 1, None, (1, 3, None, None))
    examine("contraction", (2, 3), (1, 2, lt, trivial))
    examine("contraction", (2, 3), (2, 1, trivial, lt))
    # Nontrivial competing matchings, m=2 midpoint, and fake primitive-only equality at m=6.
    for m, u, v, expected in [(7, (2, 5), (2, 5), True), (7, (2, 2), (5, 5), False),
                               (6, (5, 5, 5), (1, 1, 1), False), (2, (1, 3), (3, 5), True)]:
        check((sig(u, m) == sig(v, m)) == expected == signed_divisor(u, v, m), "phase", m)
    print("families_pairs", sorted((k, n) for k, n in totals.items() if k != "pole_instances"))
    print("uniform_by_family", sorted(accepted.items()))
    print("distinct_gap_sets", len(seen_gaps), "distinct_S_m", len(seen_gaps) * 36)
    print("nonfree_minimal_sets", len(nf), "compound_pole_checks", totals["pole_instances"])
    print("all_three_methods_match_exact_gap_counts; examples_and_edges_OK")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    bulk()
