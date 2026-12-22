"""Exact small-case controls for rank-reduction and quadratic exchange."""
import itertools
import random
import sys
from collections import defaultdict
from functools import lru_cache


def require(test, message):
    if not test:
        raise RuntimeError(message)


def size(mask):
    return bin(mask).count("1")


def bits(mask):
    while mask:
        low = mask & -mask
        yield low
        mask ^= low


def memberships(mask):
    return tuple(low.bit_length() - 1 for low in bits(mask))


def enc(indices):
    return sum(1 << i for i in indices)


def mask_choices(mask, count):
    for indices in itertools.combinations(memberships(mask), count):
        yield enc(indices)


def valid_basis_axiom(bases, n, r):
    if not bases or any(size(a) != r or a >= (1 << n) or a < 0 for a in bases):
        return False
    for a in bases:
        allowed = {}
        for x in bits(a):
            allowed[x] = sum(y for y in bits(((1 << n) - 1) ^ a) if (a ^ x ^ y) in bases)
        for b in bases:
            if any(not (allowed[x] & b) for x in bits(a & ~b)):
                return False
    return True


def rank_oracle(columns, p):
    @lru_cache(maxsize=None)
    def rank(mask):
        pivots = {}
        for j in memberships(mask):
            v = list(columns[j])
            for i, val in enumerate(v):
                if not val:
                    continue
                if i in pivots:
                    w = pivots[i]
                    for h in range(i, len(v)):
                        v[h] = (v[h] - val * w[h]) % p
                else:
                    w = pow(val, p - 2, p)
                    pivots[i] = tuple(t * w % p for t in v)
                    break
        return len(pivots)
    return rank


def basis_set(n, r, rank):
    return {a for a in mask_choices((1 << n) - 1, r) if rank(a) == r}


def fiber(bases, full):
    result = set()
    for a in sorted(bases):
        if not (a & 1):
            continue
        spare = full ^ a
        if not spare:
            continue
        anchor = spare & -spare
        for b in mask_choices(spare, size(a)):
            if b & anchor and b in bases and (spare ^ b) in bases:
                result.add(tuple(sorted((a, b, spare ^ b))))
    return result


def share_graph(vertices):
    groups = defaultdict(set)
    for vertex in vertices:
        for row in vertex:
            groups[row].add(vertex)
    return {v: set.union(*(groups[a] for a in v)) - {v} for v in vertices}


def symmetric_neighbors(v, bases):
    for i, j in itertools.combinations(range(3), 2):
        a, b = v[i], v[j]
        for x in bits(a):
            for y in bits(b):
                aa, bb = a ^ x ^ y, b ^ x ^ y
                if aa in bases and bb in bases:
                    z = tuple(sorted((aa, bb, v[3 - i - j])))
                    if v != z:
                        yield z


def explicit_quadratic_neighbors(v, bases):
    for i, j in itertools.combinations(range(3), 2):
        a, b = v[i], v[j]
        for aa in mask_choices(a | b, size(a)):
            bb = (a | b) ^ aa
            if aa < bb and aa in bases and bb in bases:
                z = tuple(sorted((aa, bb, v[3 - i - j])))
                if z != v:
                    yield z


def components(graph):
    unknown = set(graph)
    total = 0
    while unknown:
        total += 1
        todo = [unknown.pop()]
        while todo:
            incoming = graph[todo.pop()] & unknown
            todo.extend(incoming)
            unknown.difference_update(incoming)
    return total


def point_difference(columns, p, pair):
    a, b = memberships(pair)
    return tuple((y - x) % p for x, y in zip(columns[a], columns[b]))


def different_directions(a, b, p):
    return rank_oracle((a, b), p)(3) == 2


def make_lifts(v, h_mask, markers, pair, triple, c_mask):
    """Actual lifted rows, in original labels, for one reduced vertex."""
    both = markers[0] | markers[1]
    h_rows = [row & h_mask for row in v]
    profile = [row & both for row in v]
    if both in profile:
        heavy = profile.index(both)
        singles = [i for i in range(3) if i != heavy]
        lifts = []
        for labels in itertools.permutations(tuple(bits(c_mask ^ triple))):
            rows = h_rows[:]
            rows[heavy] |= triple
            for i, x in zip(singles, labels):
                rows[i] |= x
            lifts.append(tuple(sorted(rows)))
        return set(lifts)
    patterns = {markers[0]: pair[0], markers[1]: pair[1], 0: c_mask ^ pair[0] ^ pair[1]}
    return {tuple(sorted(row | patterns[pat] for row, pat in zip(h_rows, profile)))}


def test_chart(columns, p, n, r, h_mask, c_mask, rank, bases, graph, pair):
    directions = tuple(point_difference(columns, p, q) for q in pair)
    reduced = columns[:size(h_mask)] + directions
    markers = (1 << size(h_mask), 1 << (size(h_mask) + 1))
    full = h_mask | markers[0] | markers[1]
    small_rank = rank_oracle(reduced, p)
    small_bases = basis_set(n - 3, r - 1, small_rank)
    small_vertices = fiber(small_bases, full)
    require(small_vertices, "nonempty chart")
    require(valid_basis_axiom(small_bases, n - 3, r - 1), "chart basis axiom")
    triple = next(q for q in mask_choices(pair[0] | pair[1], 3) if rank(q) == 3)
    lifts = {v: make_lifts(v, h_mask, markers, pair, triple, c_mask) for v in small_vertices}
    inverse = set()
    for choices in lifts.values():
        require(choices <= graph.keys(), "downstairs vertex lifting")
        require(all(a == b or b in graph[a] for a in choices for b in choices), "within projected vertex")
        require(not (inverse & choices), "projection unique in chart")
        inverse.update(choices)
    independently = {
        v for v in graph if (triple in tuple(a & c_mask for a in v))
        or all(q in tuple(a & c_mask for a in v) for q in pair)
    }
    require(inverse == independently, "complete chart image")
    lower_graph = share_graph(small_vertices)
    require(components(lower_graph) == 1, "lower graph components")
    edge_types = set()
    for a in lower_graph:
        for b in lower_graph[a]:
            if a >= b:
                continue
            require(any(y in graph[x] for x in lifts[a] for y in lifts[b]), "downstairs Q edge lifting")
            types = [int(any((row & ~h_mask) == sum(markers) for row in v)) for v in (a, b)]
            edge_types.add(tuple(sorted(types)))
    return edge_types


def complete_rank_axiom(rank, n):
    full = (1 << n) - 1
    if rank(0) != 0:
        return False
    for x in range(full + 1):
        z = rank(x)
        for a in bits(full ^ x):
            if rank(x | a) - z not in (0, 1):
                return False
        for a, b in itertools.combinations(bits(full ^ x), 2):
            if rank(x | a) + rank(x | b) < z + rank(x | a | b):
                return False
    return True


def candidate_chart(rank, p1, p2, h_mask, c_mask):
    a, b = h_mask + 1, 2 * (h_mask + 1)
    vals = [0] * (h_mask + a + b + 1)
    obstructed = False
    for x in range(h_mask + 1):
        vals[x] = rank(x)
        vals[x | a] = rank(x | p1) - 1
        vals[x | b] = rank(x | p2) - 1
        vals[x | a | b] = rank(x | c_mask) - 1
        obstructed |= vals[x | a | b] == vals[x] + 1 and vals[x | a] == vals[x | b] == vals[x]
    valid = complete_rank_axiom(vals.__getitem__, (h_mask + a + b).bit_length())
    require(valid != obstructed, "abstract chart rank axiom vs single diamond obstruction")
    return valid


def check_geometry(h, points, p, label):
    r = len(h[0]) + 1
    columns = tuple(v + (0,) for v in h) + tuple(v + (1,) for v in points)
    n = len(columns)
    h_mask = (1 << len(h)) - 1
    c_mask = ((1 << n) - 1) ^ h_mask
    rank = rank_oracle(columns, p)
    require(n == 3 * r and len(points) == 5, "geometry parameters")
    require(rank(h_mask) == r - 1 and rank(c_mask) == 3, "hyperplane and local rank")
    require(all(rank(h_mask | a) == r for a in bits(c_mask)), "hyperplane maximal")
    bs = basis_set(n, r, rank)
    require(valid_basis_axiom(bs, n, r), "full independent verification of basis axiom")
    vertices = fiber(bs, (1 << n) - 1)
    require(vertices, "model admits full cubic partition")
    graph = share_graph(vertices)
    require(all(set(explicit_quadratic_neighbors(v, bs)) == graph[v] for v in vertices), "independent Q construction")
    require(components(graph) == 1, "full graph components")
    require(components({v: set(symmetric_neighbors(v, bs)) for v in vertices}) == 1, "full symmetric graph components")
    strict = all(size(s) < 3 * rank(s) for s in range(1, 1 << len(h)) if rank(s))
    triples = {row & c_mask for v in vertices for row in v if size(row & c_mask) == 3}
    independent_triples = {q for q in mask_choices(c_mask, 3) if rank(q) == 3}
    require(not strict or triples == independent_triples, "strict means every C basis supports a 311 partition")
    directions = {q: point_difference(columns, p, q) for q in mask_choices(c_mask, 2) if rank(q) == 2}
    matching = {
        (a, b) for a, b in itertools.combinations(sorted(directions), 2)
        if not a & b and different_directions(directions[a], directions[b], p)
    }
    require(matching, "independent matching exists")
    valid_candidates = sum(
        candidate_chart(rank, a, b, h_mask, c_mask)
        for a, b in itertools.combinations(sorted(directions), 2) if not a & b
    )
    all_candidates = sum(not a & b for a, b in itertools.combinations(sorted(directions), 2))
    parallel = 0
    for v in vertices:
        pairs = tuple(sorted(row & c_mask for row in v if size(row & c_mask) == 2))
        if pairs and pairs not in matching:
            parallel += 1
            require(any(
                sorted(row & h_mask for row in u) == sorted(row & h_mask for row in v)
                and tuple(sorted(row & c_mask for row in u if size(row & c_mask) == 2)) in matching
                for u in symmetric_neighbors(v, bs)
            ), "parallel 221 has an H-body preserving genuine swap")
    edge_types = set()
    if triples:
        require(triples == independent_triples or not strict, "all C triples")
        for pair in sorted(matching):
            edge_types.update(test_chart(columns, p, n, r, h_mask, c_mask, rank, bs, graph, pair))
    print("%s GF(%d) rank=%d vertices=%d strict=%d triples=%d parallel221=%d charts=%d Q=S=1 candidate-ranks=%d/%d" %
          (label, p, r, len(vertices), strict, len(triples), parallel, len(matching) if triples else 0,
           valid_candidates, all_candidates))
    return strict, parallel, edge_types, valid_candidates, all_candidates


def control(label, condition):
    require(condition, label)
    print("PASS", label)


def graph_controls():
    for n in range(3, 8):
        for r in range(1, n):
            if (n + r) % 2:
                continue
            full = (1 << n) - 1
            all_bases = set(mask_choices(full, r))
            control("uniform U(%d,%d) basis axiom" % (r, n), valid_basis_axiom(all_bases, n, r))
    control("reject empty basis list", not valid_basis_axiom(set(), 4, 2))
    control("reject unequal cardinalities", not valid_basis_axiom({3, 4}, 4, 2))
    control("reject invalid ground bit", not valid_basis_axiom({3, 17}, 4, 2))
    control("reject missing exchange", not valid_basis_axiom({3, 12}, 4, 2))
    control("valid loopy rank two", valid_basis_axiom({3, 5, 6}, 4, 2))

    row_part = {7, 56, 448}
    col_part = {73, 146, 292}
    bases = row_part | col_part
    vertices = fiber(bases, 511)
    control("reject synthetic two-component family as matroid", not valid_basis_axiom(bases, 9, 3))
    control("synthetic Q disconnected, exactly two vertices", len(vertices) == 2 and components(share_graph(vertices)) == 2)
    bases = {15, 240, 51, 204, 3840}
    vertices = fiber(bases, 4095)
    control("synthetic S-disconnected is Q-connected", len(vertices) == 2 and components(share_graph(vertices)) == 1
            and components({v: set(symmetric_neighbors(v, bases)) for v in vertices}) == 2)
    control("repartition controls exact", all(set(explicit_quadratic_neighbors(v, bases)) == share_graph(vertices)[v] for v in vertices))


def partitions(n):
    def extend(parts):
        if len(parts) == n:
            yield parts
        else:
            for j in range(max(parts) + 2):
                yield from extend(parts + (j,))
    yield from extend((0,))


def rank2_matchings():
    total = nonempty = 0
    for n in (5, 6, 7):
        for parts in partitions(n):
            total += 1
            pairs = [enc((a, b)) for a, b in itertools.combinations(range(n), 2) if parts[a] != parts[b]]
            matchings = {(a, b) for a, b in itertools.combinations(sorted(pairs), 2) if not a & b}
            if matchings:
                nonempty += 1
                graph = {v: {u for u in matchings if u != v and set(u) & set(v)} for v in matchings}
                require(components(graph) == 1, "abstract rank-two matching obstruction")
    print("abstract rank-two matching profiles=%d nonempty=%d all connected" % (total, nonempty))



def mixed_plates():
    families = list(partitions(5))
    options = {}
    for a in families:
        options[a] = [enc((i, j)) for i, j in itertools.combinations(range(5), 2) if a[i] != a[j]]
    empty = live = biggest = 0
    for a in families:
        for b in families:
            rows = [(p, q, 31 ^ p ^ q) for p in options[a] for q in options[b] if not p & q]
            if not rows:
                empty += 1
                continue
            live += 1
            biggest = max(biggest, len(rows))
            graph = {s: {t for t in rows if s != t and any(x == y for x, y in zip(s, t))} for s in rows}
            require(components(graph) == 1, "disconnected two-quotient boundary")
    control("all Bell(5)^2 classified D plates", (len(families), empty, live, biggest) == (52, 108, 2596, 30))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    graph_controls()
    rank2_matchings()
    mixed_plates()
    results = []
    data = (
        (((1, 0), (0, 1), (1, 1), (1, 0)), ((0, 0), (0, 1), (1, 0), (1, 1), (0, 0)), 2),
        (((1, 0), (0, 1), (1, 1), (1, 2)), ((0, 0), (0, 1), (1, 0), (1, 1), (2, 0)), 3),
        (((1, 0), (1, 0), (1, 0), (0, 1)), ((0, 0), (0, 1), (1, 0), (1, 1), (0, 0)), 2),
        (tuple(v for v in itertools.product(range(2), repeat=3) if any(v)),
         ((0, 0, 0), (0, 0, 1), (0, 1, 0), (0, 1, 1), (0, 0, 0)), 2),
        (((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (0, 1, 2), (2, 1, 1)),
         ((0, 0, 0), (0, 0, 1), (0, 1, 0), (0, 1, 1), (0, 2, 0)), 3),
    )
    for i, (h, points, prime) in enumerate(data, 1):
        results.append(check_geometry(h, points, prime, "model-%02d" % i))
    control("strict and non-strict both exercised", any(t[0] for t in results) and any(not t[0] for t in results))
    control("genuine parallel 221 repair exercised", any(t[1] for t in results))
    control("all profile transition types exercised", set.union(*(t[2] for t in results)) == {(0, 0), (0, 1), (1, 1)})
    plane = ((0, 0), (0, 1), (1, 0), (1, 1))
    control("GF(2) parallelogram blocks disjoint nonparallel matching on four points", all(
        not different_directions(point_difference(plane, 2, a), point_difference(plane, 2, 15 ^ a), 2)
        for a in mask_choices(15, 2)
    ))
    control("candidate chart rank criterion accepts and rejects charts",
            any(t[3] for t in results) and any(t[3] < t[4] for t in results))
    # Repeat with nontrivial invertible basis/line translations over GF(3).
    rng = random.Random(247)
    h, points, p = data[1]
    for i in range(4):
        a, b, t = rng.randrange(3), rng.randrange(3), rng.randrange(3)
        hh = tuple(((x + a * y) % p, y) for x, y in h)
        cc = tuple(((x + a * y + b) % p, (y + t) % p) for x, y in points)
        results.append(check_geometry(hh, cc, p, "coordinate-control-%02d" % i))
    control("full-rank geometry model count", len(results) == 9)
    print("quadratic_white_rank6 exact verification PASS")


if __name__ == "__main__":
    main()
