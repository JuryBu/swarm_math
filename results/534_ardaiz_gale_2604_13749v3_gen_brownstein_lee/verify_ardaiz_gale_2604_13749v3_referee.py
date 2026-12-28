"""Independent integral checks. Run directly; add --mutations for physical source perturbations."""
import ast
import itertools as it
import os
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from functools import lru_cache
from math import comb, gcd

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(test, label):
    if not test:
        raise ValueError(label)


def ix(mask):
    return (i for i in range(mask.bit_length()) if mask & (1 << i))


def weight(mask):
    return bin(mask).count("1")


def powers(mask):
    sub = mask
    while sub:
        yield sub
        sub = (sub - 1) & mask


def graph(n, edges):
    rows = [0] * n
    for u, v in edges:
        rows[u] |= 1 << v
        rows[v] |= 1 << u
    return tuple(rows)


def core(rows):
    allv = (1 << len(rows)) - 1
    keep = [i for i, row in enumerate(rows) if row | (1 << i) != allv]
    return tuple(sum(1 << b for b, j in enumerate(keep) if rows[i] & (1 << j)) for i in keep)


def components(rows, mask):
    result = []
    while mask:
        comp = mask & -mask
        todo = comp
        while todo:
            i = (todo & -todo).bit_length() - 1
            adj = rows[i] & mask & ~comp
            comp |= adj
            todo = (todo & (todo - 1)) | adj
        result.append(comp)
        mask ^= comp
    return tuple(result)


def domains(g):
    return tuple(components(g, ((1 << len(g)) - 1) & ~r & ~(1 << i)) for i, r in enumerate(g))


def cliques(g):
    ans = Counter({0: 1})
    for s in powers((1 << len(g)) - 1):
        if all(not (s & ~(g[u] | (1 << u))) for u in ix(s)):
            ans[weight(s)] += 1
    return ans


def parts(cells):
    if not cells:
        yield ()
        return
    u, *rest = cells
    for p in parts(rest):
        yield (u,) + p
        for i in range(len(p)):
            yield p[:i] + (p[i] | u,) + p[i + 1:]


def essential(g):
    opts = [list(parts(c)) for c in domains(g)]
    split = {}
    for u, ps in enumerate(opts):
        minimal = min(ix(sum(domains(g)[u])))
        for i, p in enumerate(ps):
            split[u, i] = [j for j, q in enumerate(ps) if len(q) == len(p) + 1 and
                           all(any(x & y == x for y in p) for x in q) and
                           next(y for y in p if y & (1 << minimal)) in q]

    @lru_cache(None)
    def fits(u, i, v, j):
        if g[u] & (1 << v):
            return True
        return not any(a & b for a in opts[u][i] if not a & (1 << v)
                       for b in opts[v][j] if not b & (1 << u))

    counts = Counter()

    def build(seq, rank):
        u = len(seq)
        if u == len(g):
            for v, i in enumerate(seq):
                for j in split[v, i]:
                    if all(v == w or fits(v, j, w, k) for w, k in enumerate(seq)):
                        return
            counts[rank] += 1
            return
        for i, p in enumerate(opts[u]):
            if all(fits(v, j, u, i) for v, j in enumerate(seq)):
                build(seq + (i,), rank + len(p) - 1)
    build((), 0)
    return counts


def signature(a, b):
    n = sum(weight(b & ((1 << i) - 1)) for i in ix(a))
    return -1 if n % 2 else 1


def relation_data(g):
    ds = domains(g)
    letters = [(i, a) for i, l in enumerate(ds) for a in l]
    loc = {x: 1 << t for t, x in enumerate(letters)}
    zero = []
    three = []
    for u, v in it.combinations(range(len(g)), 2):
        if g[u] & (1 << v):
            continue
        du = next(a for a in ds[u] if a & (1 << v))
        dv = next(a for a in ds[v] if a & (1 << u))
        x, y = loc[u, du], loc[v, dv]
        zero.append(x | y)
        for c in set(ds[u]) & set(ds[v]):
            e, f = loc[u, c], loc[v, c]
            three.append(((e | f, 1), (e | y, -1), (x | f, -1)))
    return letters, zero, three


def smith(mat):
    # Euclidean row/column additions, interchanges, and pivot sign normalization.
    a = [r[:] for r in mat]
    k = 0
    ans = []
    while a and k < min(len(a), len(a[0])):
        spots = [(abs(a[i][j]), i, j) for i in range(k, len(a)) for j in range(k, len(a[0])) if a[i][j]]
        if not spots:
            break
        _, i, j = min(spots)
        a[k], a[i] = a[i], a[k]
        for row in a:
            row[k], row[j] = row[j], row[k]
        while True:
            i = next((i for i in range(k + 1, len(a)) if a[i][k]), None)
            if i is not None:
                t = a[i][k] // a[k][k]
                a[i] = [x - t * y for x, y in zip(a[i], a[k])]
                if a[i][k]:
                    a[k], a[i] = a[i], a[k]
                continue
            j = next((j for j in range(k + 1, len(a[0])) if a[k][j]), None)
            if j is not None:
                t = a[k][j] // a[k][k]
                for row in a:
                    row[j] -= t * row[k]
                if a[k][j]:
                    for row in a:
                        row[k], row[j] = row[j], row[k]
                continue
            i = next((i for i in range(k + 1, len(a)) if any(x % a[k][k] for x in a[i][k + 1:])), None)
            if i is None:
                break
            a[k] = [x + y for x, y in zip(a[k], a[i])]
        ans.append(abs(a[k][k]))
        k += 1
    return ans


def reduce_row(r, pivs):
    # A stored row is monic in its least column. Elimination need not clear earlier rows.
    while r:
        k = min(r)
        if k not in pivs:
            break
        c = r.pop(k)
        for j, v in pivs[k].items():
            t = r.get(j, 0) - c * v
            if t:
                r[j] = t
            else:
                r.pop(j, None)
    return r


def integral_degree(data, q):
    letters, zero, three = data
    n = len(letters)
    if q < 2:
        return comb(n, q), []
    cols = {sum(1 << i for i in x) for x in it.combinations(range(n), q)}
    allowed = {s for s in cols if all(s & z != z for z in zero)}
    units = len(cols) - len(allowed)
    pivs = {}
    pending = []
    for s in it.combinations(range(n), q - 2):
        b = sum(1 << i for i in s)
        for rel in three:
            r = {a | b: c * signature(a, b) for a, c in rel if not a & b and a | b in allowed}
            r = reduce_row(r, pivs)
            if r:
                k = min(r)
                if abs(r[k]) == 1:
                    c = r.pop(k)
                    pivs[k] = {j: c * v for j, v in r.items()}
                else:
                    pending.append(r)
    residual = []
    for r in pending:
        for k in sorted(pivs):
            if k in r:
                c = r.pop(k)
                for j, v in pivs[k].items():
                    r[j] = r.get(j, 0) - c * v
        if any(r.values()):
            residual.append(r)
    keys = sorted({k for r in residual for k, v in r.items() if v})
    extra = smith([[r.get(k, 0) for k in keys] for r in residual])
    diag = [1] * (units + len(pivs)) + extra
    return len(cols) - len(diag), diag


def four(g):
    for s in it.combinations(range(len(g)), 4):
        if any(g[i] & (1 << j) for i, j in it.combinations(s, 2)):
            continue
        common = (1 << len(g)) - 1
        for i in s:
            common &= g[i]
        cc = components(g, ((1 << len(g)) - 1) ^ common)
        if len({next(c for c in cc if c & (1 << i)) for i in s}) == 4:
            return True
    return False


def vec(c):
    return tuple(c[i] for i in range(max(c, default=0) + 1))


def convolution(k, n):
    t = Counter()
    for i, a in k.items():
        for j, b in n.items():
            t[i + j] += a * b
    return t


def ring_audit(g, label, want=None):
    h = core(g)
    k, n = essential(h), cliques(h)
    pred = convolution(k, n)
    data = relation_data(h)
    end = min(len(data[0]), max(pred) + 1)
    actual = {}
    for q in range(end + 1):
        free, diag = integral_degree(data, q)
        check(free == pred[q] and all(d == 1 for d in diag), label + ": ring or torsion at " + str(q))
        actual[q] = (len(diag), free)
    if want is not None:
        check((vec(k), vec(n)) == want, label + ": independently known polynomials")
    return vec(k), vec(n), actual


def inverse(w):
    return tuple(-x for x in reversed(w))


@lru_cache(maxsize=12000)
def normal(g, word):
    # RAAG piling: a letter occupies its own stack and locks every noncommuting stack with a zero.
    piles = [[] for _ in g]
    locks = [[j for j in range(len(g)) if i != j and not (g[i] & (1 << j))] for i in range(len(g))]
    for x in word:
        i = abs(x) - 1
        sign = 1 if x > 0 else -1
        if piles[i] and piles[i][-1] == -sign:
            piles[i].pop()
            for j in locks[i]:
                check(piles[j].pop() == 0, "piling cancellation")
        else:
            piles[i].append(sign)
            for j in locks[i]:
                piles[j].append(0)
    ans = []
    while any(piles):
        i = next(i for i, p in enumerate(piles) if p and p[-1])
        ans.append((i + 1) * piles[i].pop())
        for j in locks[i]:
            check(piles[j].pop() == 0, "piling extraction")
    return tuple(reversed(ans))


def fine(g):
    return [(i, a) for i, ds in enumerate(domains(g)) for a in ds]


def coarse(g, v, preserves, trivial):
    sets = list(domains(g)[v])
    for t in trivial + [t for t in preserves if not t & (1 << v)]:
        touched = [x for x in sets if x & t]
        if touched:
            sets = [x for x in sets if x not in touched] + [sum(touched)]
    return sorted(sets)


def characters(g, preserves, trivial):
    letters = fine(g)
    out = []
    multis = 0
    for v in range(len(g)):
        blocks = coarse(g, v, preserves, trivial)
        positions = [[i for i, (u, a) in enumerate(letters) if v == u and a & b] for b in blocks]
        for j in range(len(blocks) - 1):
            ch = [0] * len(letters)
            ch[positions[j][0]] = 1
            ch[positions[-1][0]] = -1
            for t, sub in enumerate(positions):
                check(sum(ch[i] for i in sub) == int(t == j) - int(t == len(blocks) - 1), "coarse lift")
            out.append(ch)
        multis += sum(len(b) > 1 for b in positions)
    return out, multis


def eval_ops(g, letters, ops, word):
    for op in reversed(ops):
        u, a = letters[abs(op) - 1]
        b = (u + 1) * (1 if op > 0 else -1)
        word = normal(g, tuple(y for x in word for y in ((b, x, -b) if a & (1 << (abs(x) - 1)) else (x,))))
    return word


def rel_audit(g, preserves, trivial):
    letters = fine(g)
    chars, multi = characters(g, preserves, trivial)
    idx = {x: i + 1 for i, x in enumerate(letters)}
    counts = Counter()

    def test(w, inner, name):
        for ch in chars:
            val = sum(ch[abs(x) - 1] * (1 if x > 0 else -1) for x in w)
            check(val == 0, "ambient character on " + name)
        for x in range(1, len(g) + 1):
            expect = inner + (x,) + inverse(inner)
            check(eval_ops(g, letters, w, (x,)) == normal(g, expect), "group word " + name)
        counts[name] += 1

    def commute(a, b, name):
        test(a + b + inverse(a) + inverse(b), (), name)

    for i, (u, a) in enumerate(letters):
        for j, (v, b) in enumerate(letters[:i]):
            t, s = (i + 1,), (j + 1,)
            if u == v or g[u] & (1 << v):
                commute(t, s, "star")
            elif ((not (a & b) and not (a & (1 << v)) and not (b & (1 << u))) or
                  (a & b == a and b & (1 << u) and not a & (1 << v)) or
                  (a & b == b and a & (1 << v) and not b & (1 << u))):
                commute(t, s, "disjoint-nested")
            elif a == b:
                dv = next(c for c in domains(g)[v] if c & (1 << u))
                du = next(c for c in domains(g)[u] if c & (1 << v))
                commute(t + (idx[u, du],), s, "product")
                commute(s + (idx[v, dv],), t, "product")
    for u in range(len(g)):
        ops = tuple(i + 1 for i, (v, _) in enumerate(letters) if v == u)
        test(ops, (u + 1,), "inner")
    return counts, len(chars), multi


# S = (F(a,b) x <z>) * F(d,e) * <f,h | fh=hf>.
sg = graph(7, ((0, 2), (1, 2), (5, 6)))
fac = (0, 0, 0, 1, 1, 2, 2)


def image(f, w):
    return normal(sg, tuple(y for x in w for y in f[fac[abs(x) - 1]] + (x,) + inverse(f[fac[abs(x) - 1]])))


def compose(f, h):
    return tuple(normal(sg, image(f, a) + b) for a, b in zip(h, f))


def inner_by(w, f):
    return tuple(normal(sg, w + c) for c in f)


def images(f):
    return tuple(image(f, (x,)) for x in range(1, 8))


def section(f, second=1):
    fixed = inner_by(inverse(f[0]), f)
    exponent = sum((x == 3) - (x == -3) for x in fixed[second])
    z = ((-3,) if exponent > 0 else (3,)) * abs(exponent)
    return inner_by(z, fixed)


def section_audit():
    one = ((), (), ())
    gens = [one, ((4,), (), ()), ((), (3,), ()), ((), (1, 2), ()), ((), (), (5,)),
            ((), (6,), ()), ((), (), (3,)), ((), (4,), ()), ((), (), (7,))]
    gens += [compose(gens[1], gens[3]), compose(gens[4], gens[5]), compose(gens[2], gens[6])]
    pairs = unequal = 0
    for f in gens:
        sf = section(f)
        check(all(image(sf, (i,)) == (i,) for i in (1, 2, 3)), "pointwise first factor")
        check(images(section(inner_by((4, -2, 6, 3), f))) == images(sf), "outer representative")
        ambiguous = (f[0] + (3,), f[1], f[2] + (6, -7))
        check(images(section(ambiguous)) == images(sf), "central right ambiguity")
        check(images(compose(f, one)) == images(f), "identity composition")
        for h in gens:
            lhs = images(section(compose(f, h)))
            rhs = images(compose(sf, section(h)))
            check(lhs == rhs, "section multiplication")
            check(all(image(compose(f, h), (x,)) == image(f, image(h, (x,))) for x in (2, 4, 6)), "word order")
            unequal += lhs != images(section(compose(h, f)))
            t = section(f, 2)
            check(images(t) == images(section(ambiguous, 2)), "second factor central ambiguity")
            check(images(section(compose(f, h), 2)) == images(compose(t, section(h, 2))), "other factor order")
            pairs += 1
    check(unequal > 0, "test must see noncommuting outer products")
    return pairs, unequal


def forest_measures(edges, m):
    reach = [set() for _ in range(m)]
    for a, b, _ in edges:
        reach[a].add(b)
    for k in range(m):
        for i in range(m):
            if k in reach[i]:
                reach[i].update(reach[k])
    if any(i in r for i, r in enumerate(reach)):
        return None
    miss = m * (m - 1) - sum(map(len, reach))
    ancestors = sum(b in r for a, b, label in edges for r in reach)
    return miss, ancestors


def forest_check():
    # Source zero has clique labels 0,1; source one has two noncommuting labels; source two is cyclic.
    m = 3
    alphabet = [(a, b, i) for a in range(m) for b in range(m) if a != b
                for i in range(1 if a == 2 else 2)]
    forests = Counter()
    branches = equals = 0
    for d in range(len(alphabet) + 1):
        for w in it.combinations(alphabet, d):
            v = forest_measures(w, m)
            if v is None:
                continue
            pairs = [(x, y) for x, y in it.combinations(w, 2) if x[1] == y[1] and x[0] != y[0]]
            if not pairs and not any((1, b, 0) in w and (1, b, 1) in w for b in range(m)):
                forests[d] += 1
            for x, y in pairs:
                for old, other in ((x, y), (y, x)):
                    new = (old[0], other[0], old[2])
                    if new in w:
                        continue
                    after = forest_measures(tuple(e for e in w if e != old) + (new,), m)
                    if after is not None:
                        check(after < v, "forest descent")
                        equals += after[0] == v[0]
                        branches += 1
    check(vec(forests) == (1, 10, 27, 10, 1), "weighted forest enumerator")
    check(0 < equals < branches, "both forest descents")
    return branches, equals


def canon(g):
    # Sort vertices into invariant degree blocks. Only permutations within each block need to be tried.
    blocks = defaultdict(list)
    for i, r in enumerate(g):
        blocks[weight(r)].append(i)
    pp = [it.permutations(blocks[k]) for k in sorted(blocks)]
    out = None
    for order in it.product(*pp):
        key = tuple(x for group in order for x in group)
        rep = tuple(sum(1 << j for j, v in enumerate(key) if g[u] & (1 << v)) for u in key)
        if out is None or rep < out:
            out = rep
    return out


def atlas(bound):
    level = {()}
    yield level
    for n in range(bound):
        level = {canon(tuple(g[i] | (1 << n if mask & (1 << i) else 0) for i in range(n)) + (mask,))
                 for g in level for mask in range(1 << n)}
        yield level


def census():
    tab = []
    eligible = big = 0
    for n, level in enumerate(atlas(7)):
        nd = nw = nb = 0
        mask = (1 << n) - 1
        for g in level:
            comp = tuple(mask ^ (1 << u) ^ r for u, r in enumerate(g))
            direct = n > 1 and len(components(g, mask)) == len(components(comp, mask)) == 1
            obs = four(g)
            nd += direct
            nw += obs
            nb += direct and obs
            if not direct:
                if len(fine(core(g))) <= 18:
                    eligible += 1
                else:
                    big += 1
        tab.append((len(level), nd, nw, nb))
    check(tab == [(1, 0, 0, 0), (1, 0, 0, 0), (2, 0, 0, 0), (4, 0, 0, 0),
                  (11, 1, 1, 0), (34, 8, 3, 0), (156, 68, 11, 1), (1044, 662, 49, 13)], "graph census")
    check((eligible, big) == (464, 50), "decomposition threshold")
    print("graph census", tab, "decomposition threshold", eligible, big)


def factor_quadrics():
    # Three factors: a commuting pair, a noncommuting pair, and a single vertex.
    sizes = (2, 2, 1)
    letters = [(a, b, u) for a, size in enumerate(sizes) for b in range(3) if a != b for u in range(size)]
    idx = {e: 1 << i for i, e in enumerate(letters)}
    zero = []
    three = []
    for p, q in it.combinations(letters, 2):
        a, b, u = p
        c, d, v = q
        if (a == d and b == c) or (a == c == 1 and b == d):
            zero.append(idx[p] | idx[q])
        if a != c and b == d:
            three.append(((idx[p] | idx[q], 1), (idx[p] | idx[c, a, v], -1), (idx[a, c, u] | idx[q], -1)))
    ranks = []
    for q in range(6):
        f, ds = integral_degree((letters, zero, three), q)
        check(all(x == 1 for x in ds), "factor torsion")
        ranks.append(f)
    check(ranks == [1, 10, 27, 10, 1, 0], "factor quadratic algebra")
    return tuple(ranks)


def smith_controls():
    for a, b, c, d in it.product(range(-2, 3), repeat=4):
        z = gcd(gcd(a, b), gcd(c, d))
        det = abs(a * d - b * c)
        expect = [] if not z else [z] + ([det // z] if det else [])
        check(smith([[a, b], [c, d]]) == expect, "determinantal divisors")


def full_small():
    memo = {}
    direct = small = skipped = 0
    for n, graphs in enumerate(atlas(7)):
        maxletters = 0
        for g in sorted(graphs):
            mask = (1 << n) - 1
            comp = tuple(mask ^ (1 << u) ^ r for u, r in enumerate(g))
            both = n > 1 and len(components(g, mask)) == len(components(comp, mask)) == 1
            m = len(fine(core(g)))
            if not both and m > 18:
                skipped += 1
                continue
            direct += both
            small += not both
            h = canon(core(g))
            if h not in memo:
                memo[h] = ring_audit(h, str(h))
            maxletters = max(maxletters, m)
        print("full audit through", n, "direct,core,over-limit,unique", direct, small, skipped, len(memo),
              "largest basis size at order", maxletters, flush=True)
    check((direct, small, skipped) == (739, 464, 50), "full audit coverage")


def quick():
    f4 = graph(4, [])
    edge = graph(5, ((0, 1),))
    claw = graph(6, ((0, 1), (0, 2), (0, 3), (0, 4), (4, 5)))
    cycle = graph(4, ((0, 1), (1, 2), (2, 3), (0, 3)))
    cone = graph(5, [(0, i) for i in range(1, 5)])
    check(weight(13) == 3 and tuple(ix(10)) == (1, 3), "mask cardinality or vertices")
    check(set(powers(7)) == set(range(1, 8)), "subsets")
    check(graph(3, [(0, 1)]) == (2, 1, 0), "edge incidence")
    check(core(cone) == f4 and core(cycle) == cycle, "central deletion")
    check(components(edge, 31) == (3, 4, 8, 16), "graph components")
    check(domains(edge)[2] == (3, 8, 16), "star complement")
    check(vec(cliques(cycle)) == (1, 4, 4), "clique polynomial")
    check(len(list(parts((1, 2, 4, 8)))) == 15, "partition number")
    check(vec(essential(f4)) == (1, 8, 16), "essential ranks")
    check(four(f4) and four(cone) and four(claw) and not four(cycle), "witness")
    check(signature(2, 1) == -1 and signature(1, 2) == 1, "exterior parity")
    check(relation_data(graph(2, [])) == ([(0, 2), (1, 1)], [3], []), "opposite arrows")
    rel = relation_data(graph(3, []))[2]
    check(rel[0] == ((10, 1), (6, -1), (9, -1)), "shared quadratic signs")
    check(smith([[6, 0], [0, 10]]) == [2, 30], "Smith nondivisibility")
    check(smith([[0, 4, 4], [-6, 10, 0]]) == [2, 4], "rectangular Smith")
    check(smith([[-7, 0], [0, 0]]) == [7], "positive Smith sign")
    check(reduce_row({1: 3, 3: 4}, {1: {2: 2}, 2: {3: -1}}) == {3: -2}, "integral elimination")
    check(integral_degree(relation_data(f4), 2) == (48, [1] * 18), "degree two Smith")
    check(vec(convolution(Counter({0: 1, 1: 2}), Counter({0: 1, 1: 3}))) == (1, 5, 6), "convolution")
    check(inverse((1, 2, -3)) == (3, -2, -1), "inverse order")
    check(normal(sg, (1, 3, -1)) == (3,) and normal(sg, (1, 4, -1)) != (4,), "RAAG word")
    check(coarse(f4, 0, [], [6]) == [6, 8], "merge controlled components")
    c, m = characters(f4, [], [6])
    check(len(c) == 6 and m == 2 and c[0][:3] == [1, 0, -1], "integral block inclusion")
    check(image(((), (1,), ()), (4,)) == (1, 4, -1), "conjugator action")
    check(images(section(((), (3,), ()))) == images(((), (), (-3,))), "central normalization")
    check(section_audit() == (144, 52), "noncommuting section samples")
    check(forest_check()[0] > 0, "decorated forest samples")
    return f4, edge, claw, cycle, cone


def audit():
    smith_controls()
    print("factor ring Smith ranks", factor_quadrics(), "2x2 Smith controls", 625)
    f4, edge, claw, cycle, cone = quick()
    zero = ((1,), (1,))
    part = [("empty", (), zero), ("complete", graph(3, it.combinations(range(3), 2)), zero),
            ("four isolated", f4, ((1, 8, 16), (1, 4))),
            ("edge and three isolated", edge, ((1, 10, 27, 10, 1), (1, 5, 1))),
            ("subdivided claw", claw, ((1, 8, 16), (1, 6, 5))), ("join square", cycle, ((1,), (1, 4, 4))),
            ("cone over four points", cone, ((1, 8, 16), (1, 4)))]
    for name, g, expected in part:
        print(name, "K,N,degree:(unit elementary divisors,free rank)", ring_audit(g, name, expected))
    count = 0
    for graphs in atlas(5):
        for g in sorted(graphs):
            ring_audit(g, str(g))
            count += 1
    print("all graph classes through order five:", count)
    counts = Counter()
    chars = merged = 0
    for g in (f4, edge, claw, cycle, cone):
        for p, t in (([], []), ([3], [6]), ([], [6, 12])):
            c, h, b = rel_audit(g, p, t)
            counts.update(c)
            chars += h
            merged += b
    print("actual presentation words", sorted(counts.items()), "lifted basis characters", chars, "merges", merged)
    print("section pairs, noncommuting", section_audit(), "forest descents and tie-breaks", forest_check())


# Mutation catalogue. Edits address the implementation only, never a fixture, expectation or test.
edits = (
    ('cardinality', 'bin(mask).count("1")', 'bin(mask).count("1") + 1'),
    ('subset-origin', 'sub = mask', 'sub = mask & (mask - 1)'),
    ('edge-incidence', 'rows[v] |= 1 << u', 'rows[v] |= 1 << v'),
    ('central-deletion', 'row | (1 << i) != allv', 'row | (1 << i) == allv'),
    ('connectivity', 'adj = rows[i] & mask & ~comp', 'adj = 0'),
    ('clique-gain', 'ans[weight(s)] += 1', 'ans[weight(s)] += 2'),
    ('degree-zero', 'ans = Counter({0: 1})', 'ans = Counter({0: 0})'),
    ('partition-singletons', 'yield (u,) + p', 'yield (u,) + p + (0,)'),
    ('cover-refinement', 'len(q) == len(p) + 1', 'len(q) == len(p) + 2'),
    ('crossing', 'return not any(a & b for a', 'return not any((a & b) and False for a'),
    ('outer-rank', 'rank + len(p) - 1', 'rank + len(p)'),
    ('essential-weight', 'counts[rank] += 1', 'counts[rank] += 2'),
    ('wedge-sign', 'return -1 if n % 2 else 1', 'return 1 if n % 2 else -1'),
    ('dominant-pair', 'zero.append(x | y)', 'zero.append(x)'),
    ('shared-first', '(e | f, 1)', '(e | f, -1)'),
    ('shared-second', '(e | y, -1)', '(e | y, 1)'),
    ('shared-third', '(x | f, -1)', '(x | f, 1)'),
    ('smith-positivity', 'ans.append(abs(a[k][k]))', 'ans.append(-abs(a[k][k]))'),
    ('smith-divisibility', 'if any(x % a[k][k] for x', 'if any(False and x % a[k][k] for x'),
    ('pivot-sign', 't = r.get(j, 0) - c * v', 't = r.get(j, 0) + c * v'),
    ('dominant-ideal', 'if all(s & z != z for z', 'if all(s != z for z'),
    ('smith-count', 'len(cols) - len(diag), diag', 'len(cols) - len(diag) + 1, diag'),
    ('common-link', 'common &= g[i]', 'common &= 0'),
    ('four-distinct', 'for i in s}) == 4', 'for i in s}) == 3'),
    ('product-rank', 't[i + j] += a * b', 't[i + j] += a + b'),
    ('inverse', 'tuple(-x for x in reversed(w))', 'tuple(-x for x in w)'),
    ('block-gluing', '[sum(touched)]', 'touched'),
    ('lift-positive', 'ch[positions[j][0]] = 1', 'ch[positions[j][0]] = -1'),
    ('lift-negative', 'ch[positions[-1][0]] = -1', 'ch[positions[-1][0]] = 1'),
    ('action-order', 'image(f, a) + b', 'b + image(f, a)'),
    ('first-factor', 'fixed = inner_by(inverse(f[0]), f)', 'fixed = f'),
    ('central-coordinate', '(x == 3) - (x == -3)', '(x == 2) - (x == -2)'),
    ('central-correction', 'if exponent > 0 else', 'if exponent < 0 else'),
    ('ancestor-count', 'ancestors = sum(b in r', 'ancestors = sum(a in r'),
    ('forest-sign', 'return miss, ancestors', 'return miss, -ancestors'),
    ('forest-clique', 'if not pairs and not any(', 'if not pairs and not all('),
)
boundary = "# Mutation catalogue. Edits"


def source_gates(src):
    raw = src.encode("ascii")
    check(src.endswith("\n") and b"\r" not in raw and not raw.startswith(b"#!"), "encoding or shebang")
    check(max(map(len, src.splitlines())) <= 115, "source width")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        check(type(node).__name__ not in ("As" + "sert", "D" + "iv"), "unsupported syntax")
        check(not isinstance(node, ast.Constant) or type(node.value).__name__ != "fl" + "oat", "inexact literal")
        bad = ("write_" + "text", "bit_" + "count")
        check(not isinstance(node, ast.Attribute) or node.attr not in bad, "bad API")


def mutation_run(src):
    code, tail = src.split(boundary, 1)
    flags = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    args = (["-B"] if flags[0] else []) + (["-S"] if flags[1] else []) + (["-O"] * flags[2])
    env = dict(os.environ, REFEREE_FLAGS=",".join(str(int(x)) for x in flags))
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, "mutant.py")
        for label, old, new in edits:
            check(code.count(old) == 1, "ambiguous edit: " + label)
            changed = code.replace(old, new) + boundary + tail
            check(sum(a != b for a, b in zip(src.splitlines(), changed.splitlines())) == 1, "not single-line")
            ast.parse(changed)
            with open(path, "wb") as out:
                out.write(changed.encode("ascii"))
            proc = subprocess.run([sys.executable] + args + [path, "--child"], env=env,
                                  stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=30)
            check(proc.returncode == 41 and proc.stdout.startswith(b"KILLED ") and not proc.stderr,
                  "mutant survived or had non-mathematical failure: " + label + " " + repr(proc.stderr[:100]))
            print(label, proc.stdout.decode("ascii").strip())
    print("physical mathematical mutants killed:", len(edits))


def main():
    mode = sys.argv[1:]
    if mode == ["--child"]:
        flags = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        check(os.environ["REFEREE_FLAGS"] == ",".join(str(int(x)) for x in flags), "child interpreter flags")
        try:
            quick()
            # The ideal must include higher exterior multiples, even when their other terms vanish.
            check(integral_degree(relation_data(graph(4, [])), 3) == (64, [1] * 156), "cubic multiples")
        except ValueError as e:
            print("KILLED", str(e))
            return 41
        print("SURVIVED")
        return 0
    check(mode in ([], ["--mutations"], ["--census"], ["--full-small"]), "use --mutations or --census")
    with open(__file__, "rb") as f:
        src = f.read().decode("ascii")
    source_gates(src)
    audit()
    if mode == ["--mutations"]:
        mutation_run(src)
    if mode == ["--census"]:
        census()
    if mode == ["--full-small"]:
        full_small()
    return 0


if __name__ == "__main__":
    sys.exit(main())
