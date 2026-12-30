import itertools
import os
import random
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(ok, label):
    if not ok:
        raise ValueError("check failed: " + label)


def pop(x):
    return bin(x).count("1")


def bits(x):
    while x:
        one = x & -x
        yield one.bit_length() - 1
        x ^= one


def mask(vertices):
    return sum(1 << v for v in vertices)


def size(k, i):
    return k + 2 * i - 1


def goal(k, i):
    return k + i


def graph(n, pairs):
    g = [0] * n
    for u, v in pairs:
        g[u] |= 1 << v
        g[v] |= 1 << u
    return tuple(g)


def good_graph(g):
    full = (1 << len(g)) - 1
    for u, row in enumerate(g):
        if row & ~full or row & (1 << u):
            return False
        for v in bits(row):
            if not g[v] & (1 << u):
                return False
            if g[v] & row:
                return False
    return True


def sparse(g, s, k):
    return all(pop(g[u] & s) <= k for u in bits(s))


def witness(g, k, i):
    n = len(g)
    heavy = [u for u in range(n) if pop(g[u]) > k]
    hm = mask(heavy)
    j = goal(k, i)
    for u in heavy:
        cand = g[u] & hm
        if cand:
            v = next(bits(cand))
            left = list(bits(g[u]))[:k]
            right = list(bits(g[v]))[:i]
            return mask(left + right), "edge"
    if len(heavy) < i:
        light = [u for u in range(n) if u not in heavy]
        return mask(light[:j]), "light"
    seed = heavy[:i]
    add = [u for u in range(n) if u not in seed]
    return mask(seed + add[:k]), "independent"


def valid_witness(g, k, i):
    w, case = witness(g, k, i)
    check(0 <= w < (1 << len(g)), "domain")
    check(pop(w) == goal(k, i) and sparse(g, w, k), "witness")
    return case


def oracle(g, k, target):
    # False twins may be selected in prefix order without changing induced degrees.
    types = {}
    for u, row in enumerate(g):
        types.setdefault(row, []).append(u)
    classes = sorted(types.values(), key=lambda cl: (-len(cl), -pop(g[cl[0]]), cl[0]))
    suffix = [0] * (len(classes) + 1)
    for t in reversed(range(len(classes))):
        suffix[t] = suffix[t + 1] + len(classes[t])

    def visit(t, s, need):
        if need == 0:
            return s
        if suffix[t] < need:
            return None
        cl = classes[t]
        least = max(0, need - suffix[t + 1])
        most = min(need, len(cl))
        for take in range(most, least - 1, -1):
            new = s | mask(cl[:take])
            if not sparse(g, new, k):
                continue
            ans = visit(t + 1, new, need - take)
            if ans is not None:
                return ans
        return None

    return visit(0, 0, target)


def brute(g, k, t):
    for v in itertools.combinations(range(len(g)), t):
        if all(sum((g[x] >> y) & 1 for y in v) <= k for x in v):
            return True
    return False


def lift(base, sizes):
    copies = [r for r, a in enumerate(sizes) for _ in range(a)]
    pairs = ((u, v) for u, v in itertools.combinations(range(len(copies)), 2)
             if (base[copies[u]] >> copies[v]) & 1)
    return graph(len(copies), pairs)


def balanced(n, q):
    return [n // q + (c < n % q) for c in range(q)]


def bip(a, b):
    return lift((2, 1), (a, b))


def cycle(n):
    return graph(n, ((x, (x + 1) % n) for x in range(n)))


def andrasfai(r):
    m = 3 * r - 1
    return graph(m, ((x, (x + d) % m) for x in range(m) for d in range(1, m, 3)))


def clebsch():
    return graph(16, ((x, x ^ d) for x in range(16) for d in (1, 2, 4, 8, 15)))


def groetzsch():
    edges = [(v, (v + 1) % 5) for v in range(5)]
    edges += [(5 + v, (v + d) % 5) for v in range(5) for d in (-1, 1)]
    edges += [(10, 5 + v) for v in range(5)]
    return graph(11, edges)


def cayley13():
    return graph(13, ((x, (x + d) % 13) for x in range(13) for d in (1, 5)))


def higman_sims():
    # Independently verify the derived Steiner triple-incidence condition below.
    generator = mask([11, 9, 7, 6, 5, 1, 0])
    blocks = []
    for m in range(4096):
        w = 0
        for shift in bits(m):
            w ^= generator << shift
        w |= (pop(w) % 2) << 23
        if pop(w) == 8 and w & 3 == 3:
            blocks.append(w >> 2)
    check(len(set(blocks)) == len(blocks) == 77, "hexad count")
    for triple in itertools.combinations(range(22), 3):
        t = mask(triple)
        check(sum((b & t) == t for b in blocks) == 1, "Steiner incidence")
    edges = [(0, p + 1) for p in range(22)]
    edges += [(p + 1, 23 + b) for b, block in enumerate(blocks) for p in bits(block)]
    edges += [(23 + b, 23 + c) for b, c in itertools.combinations(range(77), 2) if not blocks[b] & blocks[c]]
    g = graph(100, edges)
    check({pop(row) for row in g} == {22} and good_graph(g), "Higman-Sims degrees")
    for u, v in itertools.combinations(range(100), 2):
        check(pop(g[u] & g[v]) == (0 if g[u] & (1 << v) else 6), "Higman-Sims parameters")
    return g


def induced(g, vertices):
    return graph(len(vertices), ((u, v) for u, v in itertools.combinations(range(len(vertices)), 2)
                                 if g[vertices[u]] & (1 << vertices[v])))


def maximal_random(n, seed):
    edges = list(itertools.combinations(range(n), 2))
    random.Random(seed).shuffle(edges)
    g = [0] * n
    for u, v in edges:
        if not g[u] & g[v]:
            g[u] |= 1 << v
            g[v] |= 1 << u
    return tuple(g)


def balanced_pentagon_max(a, k):
    return max(2 * a, a + 2 * min(a, k), min(5 * a, (5 * k) // 2))


def boundary_example(k):
    # Six small-side vertices, five disjoint missing pairs, last row universal.
    return graph(k + 12, ((h, 6 + l) for h in range(6) for l in range(k + 6)
                          if h == 5 or l not in (2 * h, 2 * h + 1)))


def extreme_shape(g, k, i):
    h = mask(u for u in range(len(g)) if pop(g[u]) > k)
    l = ((1 << len(g)) - 1) ^ h
    return pop(h) == i - 1 and sparse(g, h, 0) and sparse(g, l, 0)


def probes():
    check(pop(14) == 3 and list(bits(26)) == [1, 3, 4] and mask([0, 4]) == 17, "bits")
    check(size(7, 5) == 16 and goal(7, 5) == 12, "parameters")
    check(graph(3, [(0, 2)]) == (4, 0, 1), "symmetric")
    check(not good_graph((1,)) and not good_graph((2, 0)), "simple")
    check(not good_graph((6, 5, 3)) and good_graph(cycle(5)), "triangle")
    check(sparse((2, 1), 3, 1) and not sparse((2, 1), 3, 0), "sparsity")
    check(balanced(14, 5) == [3, 3, 3, 3, 2], "capacities")
    check(bip(2, 3) == (28, 28, 3, 3, 3), "blowup")
    check(cycle(5) == (18, 5, 10, 20, 9), "cycle")
    check(len(andrasfai(4)) == 11 and set(map(pop, andrasfai(4))) == {4}, "regularity")
    check(set(map(pop, clebsch())) == {5} and clebsch()[0] == 33046 and good_graph(clebsch()), "clebsch")
    check(list(map(pop, groetzsch())) == [4] * 5 + [3] * 5 + [5], "mycielski")
    check(set(map(pop, cayley13())) == {4} and good_graph(cayley13()), "circulant")
    check(good_graph(maximal_random(10, 23)), "random")
    for a, b, k, i, tag in [(4, 4, 3, 3, "edge"), (2, 6, 3, 3, "light"),
                             (3, 5, 3, 3, "independent"), (4, 3, 2, 2, "edge")]:
        check(valid_witness(bip(a, b), k, i) == tag, "heavy cases")
    check(valid_witness((0,) * 5, 2, 2) == "light", "empty")
    for g in (cycle(5), bip(3, 4), graph(4, [(0, 1), (2, 3)]), (0,) * 5):
        for k in range(4):
            for t in range(len(g) + 2):
                w = oracle(g, k, t)
                check((w is not None) == brute(g, k, t), "exact decision")
                if w is not None:
                    check(pop(w) == t and sparse(g, w, k), "exact set")
    check(balanced_pentagon_max(2, 3) == 7 and balanced_pentagon_max(9, 3) == 18, "pentagon")
    check(balanced_pentagon_max(7, 4) == 15, "isolated plus edge")
    check(balanced_pentagon_max(2, 6) == 10, "all vertices")
    a, b = boundary_example(7), boundary_example(8)
    check(len(defect_patterns(3)) == 7, "small complement patterns")
    check(good_graph(a) and len(a) == 19 and extreme_shape(a, 7, 7), "boundary")
    check(list(map(pop, a[:6])) == [11] * 5 + [13], "omissions")
    check(oracle(a, 7, 14) is None and oracle(b, 8, 15) is not None, "extension")


def labeled(n):
    # Incremental construction by increasing largest vertex, each graph exactly once.
    if n == 0:
        yield ()
        return
    for g in labeled(n - 1):
        for neigh in range(1 << (n - 1)):
            if any(neigh & g[u] for u in bits(neigh)):
                continue
            yield tuple(row | (((neigh >> v) & 1) << (n - 1)) for v, row in enumerate(g)) + (neigh,)


def small():
    counts = []
    exact = shape = 0
    for n in range(1, 7):
        total = 0
        for g in labeled(n):
            total += 1
            check(good_graph(g), "generated simple and triangle-free")
            for k in range(2, n):
                for i in range(2, k + 1):
                    if n == size(k, i):
                        valid_witness(g, k, i)
                    if n in (size(k, i), size(k, i) - 1):
                        w = oracle(g, k, k + i)
                        yes = brute(g, k, k + i)
                        check(yes == (w is not None), "independent enumeration")
                        exact += 1
                        if not yes:
                            check(n + 1 == size(k, i) and extreme_shape(g, k, i), "boundary form")
                            shape += 1
        counts.append(total)
    check(counts == [1, 2, 7, 41, 388, 5789], "labeled totals")
    print("Labeled n=1..6:", counts, "exact decisions:", exact, "extremal labeled:", shape)


def sweep():
    templates = (cycle(5), andrasfai(3), andrasfai(4), clebsch(), groetzsch(), cayley13())
    hs = higman_sims()
    cases = {"edge": 0, "light": 0, "independent": 0}
    pairs = yes = no = 0
    for k in range(2, 21):
        for i in range(2, k + 1):
            pairs += 1
            n, j = size(k, i), goal(k, i)
            neg = bip(i - 1, k + i - 1)
            check(len(neg) == n - 1 and good_graph(neg) and extreme_shape(neg, k, i), "lower order")
            check(oracle(neg, k, j) is None, "lower exact")
            no += 1
            rows = [lift(b, balanced(n, len(b))) for b in templates]
            rows += [bip(i, j - 1), bip(i - 1, j)]
            rng = random.Random(20261230 + 317 * k + i)
            rows.append(induced(hs, rng.sample(range(100), n)))
            for _ in range(2):
                weights = [1] * 5
                for _ in range(n - 5):
                    weights[rng.randrange(5)] += 1
                rows.append(lift(templates[0], weights))
            rows += [maximal_random(n, (k * 257 + i) * 3 + a) for a in range(2)]
            for g in rows:
                check(len(g) == n and good_graph(g), "lift hypotheses")
                cases[valid_witness(g, k, i)] += 1
                w = oracle(g, k, j)
                check(w is not None and pop(w) == j and sparse(g, w, k), "upper exact")
                yes += 1
    print("k<=20 pairs:", pairs, "positive:", yes, "negative:", no, "branches:", cases)


def pentagons():
    trials = 0
    for a in range(1, 9):
        g = lift(cycle(5), [a] * 5)
        for k in range(2, 15):
            t = balanced_pentagon_max(a, k)
            check(oracle(g, k, t) is not None and oracle(g, k, t + 1) is None, "exact optimum")
            trials += 1
    print("Balanced pentagon exact optima:", trials)


def representatives(n):
    for a in range(1, n // 5 + 1):
        for b in range(a, n - 4 * a + 1):
            for c in range(a, n - 3 * a - b + 1):
                for d in range(a, n - a - 2 * b - c + 1):
                    e = n - a - b - c - d
                    if e < b:
                        break
                    w = (a, b, c, d, e)
                    if min(b, c, d, e) == a or b == e:
                        rev = w[::-1]
                        if any((w[r:] + w[:r]) < w or (rev[r:] + rev[:r]) < w for r in range(5)):
                            continue
                    yield w


def all_pentagons():
    import math
    pairs = {n: [(k, i) for k in range(2, 21) for i in range(2, k + 1) if size(k, i) == n]
             for n in range(5, 60)}
    count = strata = 0
    routes = [0] * 5
    for n, pars in pairs.items():
        if not pars:
            continue
        q = 0
        for w in representatives(n):
            q += 1
            v = w + w
            sums = [v[r] + v[r + 2] for r in range(5)]
            maxdeg = max(sums)
            for k, i in pars:
                j = k + i
                if maxdeg <= k:
                    route = 0
                elif maxdeg >= j:
                    route = 1
                elif any(min(k, sums[r]) + min(k, sums[(r + 1) % 5]) >= j for r in range(5)):
                    route = 2
                elif any(v[r] + min(k, v[r + 2]) + min(k, v[r + 3]) >= j for r in range(5)):
                    route = 3
                else:
                    g = lift(cycle(5), w)
                    sol = oracle(g, k, j)
                    check(sol is not None and sparse(g, sol, k) and pop(sol) == j, "pentagon residual")
                    route = 4
                routes[route] += 1
        m = (n - 1) // 2
        fixed = math.comb(n - 1, 4) + 4 * (n % 5 == 0) + 5 * math.comb(m, 2)
        check(q * 10 == fixed, "dihedral enumeration")
        count += q
        strata += len(pars) * q
    print("All positive pentagons by dihedral orbit:", count, "parameter-tests:", strata, "routes:", routes)


def defect_patterns(p):
    # A column is encoded by the bit mask of its non-neighbours on the ordered small side.
    # Omit complete columns. Append one row of prescribed degree in all possible ways.
    seen = set()

    def extend(cols, r, cap):
        if r == p:
            degrees = tuple(sum((v >> j) & 1 for v in cols) for j in range(p))
            groups = [list(group) for _, group in itertools.groupby(range(p), key=lambda j: degrees[j])]
            best = cols
            for pieces in itertools.product(*(itertools.permutations(g) for g in groups)):
                perm = sum(pieces, ())
                permute = {v: sum(((v >> j) & 1) << perm[j] for j in range(p)) for v in set(cols)}
                best = min(best, tuple(sorted(permute[v] for v in cols)))
            seen.add(best)
            return
        types = [(v, len(list(chunk))) for v, chunk in itertools.groupby(cols)]
        top = min(cap, p - 1 - r)

        def add(j, fresh, used):
            if j == len(types):
                for extra in range(top - used + 1):
                    new = tuple(sorted(fresh + [1 << r] * extra))
                    extend(new, r + 1, used + extra)
                return
            v, qty = types[j]
            for h in range(min(qty, top - used) + 1):
                add(j + 1, fresh + [v] * (qty - h) + [v | (1 << r)] * h, used + h)

        add(0, [], 0)

    extend((), 0, p - 1)
    return seen


def stable_counts():
    totals = []
    checked = 0
    for p in range(1, 6):
        found = defect_patterns(p)
        totals.append(len(found))
        k = p + 1
        for cols in found:
            padded = cols + (0,) * (k + p - len(cols))
            g = graph(k + 2 * p, ((h, p + c) for h in range(p) for c, col in enumerate(padded)
                                  if not col & (1 << h)))
            check(good_graph(g) and extreme_shape(g, k, p + 1), "canonical extremal")
            check(oracle(g, k, k + p + 1) is None, "stable extremal exact")
            checked += 1
    check(totals == [1, 2, 7, 46, 723], "extremal counts")
    print("Stable extremal counts for i=2..6:", totals, "exact boundary decisions:", checked)


def mutations():
    # Each pair specifies an operation-site change; the source itself is not edited.
    return [
        ('return bin(x).count("1")', 'return bin(x).count("0")'),
        ('yield one.bit_length() - 1', 'yield one.bit_length()'),
        ('return sum(1 << v for v in vertices)', 'return sum(2 << v for v in vertices)'),
        ('return k + 2 * i - 1', 'return k + 2 * i'),
        ('return k + i', 'return k + i - 1'),
        ('g[v] |= 1 << u', 'g[v] |= 1 << v'),
        ('if row & ~full or row & (1 << u):', 'if row & ~full or not row & (1 << u):'),
        ('if not g[v] & (1 << u):', 'if not row & (1 << v):'),
        ('if g[v] & row:', 'if False and g[v] & row:'),
        ('return all(pop(g[u] & s) <= k for u in bits(s))', 'return all(pop(g[u] & s) < k for u in bits(s))'),
        ('left = list(bits(g[u]))[:k]', 'left = list(bits(g[u]))[:k - 1]'),
        ('right = list(bits(g[v]))[:i]', 'right = list(bits(g[u]))[:i]'),
        ('if len(heavy) < i:', 'if len(heavy) <= i:'),
        ('return mask(light[:j]), "light"', 'return mask(light[:k]), "light"'),
        ('seed = heavy[:i]', 'seed = heavy[:i - 1]'),
        ('return mask(seed + add[:k]), "independent"', 'return mask(seed + add[:i - 1]), "independent"'),
        ('if suffix[t] < need:', 'if suffix[t] <= need:'),
        ('most = min(need, len(cl))', 'most = min(need, len(cl) - 1)'),
        ('if not sparse(g, new, k):', 'if not sparse(g, s, k):'),
        ('for take in range(most, least - 1, -1):', 'for take in range(most, least, -1):'),
        ('n // q + (c < n % q)', 'n // q + (c <= n % q)'),
        ('(x, (x + 1) % n)', '(x, (x + 2) % n)'),
        ('m = 3 * r - 1', 'm = 3 * r + 1'),
        ('(1, 2, 4, 8, 15)', '(1, 2, 4, 8, 7)'),
        ('(10, 5 + v)', '(10, v)'),
        ('in (1, 5))', 'in (1, 1))'),
        ('(5 * k) // 2', '(5 * k + 1) // 2'),
        ('a + 2 * min(a, k)', 'a + min(a, k)'),
        ('2 * a, a + 2', 'a, a + 2'),
        ('top = min(cap, p - 1 - r)', 'top = min(cap, p - r)'),
        ('used + extra)', 'used)'),
        ('l not in (2 * h, 2 * h + 1)', 'l not in (2 * h, 2 * h + 2)'),
    ]


def mutate():
    with open(__file__, encoding="ascii") as f:
        src = f.read()
    body, notes = src.split("\ndef mutations():", 1)
    flags = []
    if sys.dont_write_bytecode:
        flags += ["-B"]
    if sys.flags.no_site:
        flags += ["-S"]
    flags += ["-O"] * sys.flags.optimize
    with tempfile.TemporaryDirectory(prefix="triangle-sparse-") as tmp:
        path = os.path.join(tmp, "mutant.py")
        for idx, (old, new) in enumerate(mutations(), 1):
            lines = body.splitlines(True)
            loc = [j for j, line in enumerate(lines) if old in line]
            check(bool(loc), "mutation site " + str(idx))
            j = loc[0]
            lines[j] = lines[j].replace(old, new, 1)
            trial = "".join(lines) + "\ndef mutations():" + notes
            check(sum(x != y for x, y in zip(src.splitlines(), trial.splitlines())) == 1, "one line")
            with open(path, "wb") as f:
                f.write(trial.encode("ascii"))
            expected = [int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize]
            cmd = [sys.executable] + flags + [path, "--probe-flags"] + list(map(str, expected))
            p = subprocess.run(cmd, capture_output=True)
            check(p.stdout == b"flags matched\n", "child interpreter mode")
            if p.returncode == 0 or b"check failed:" not in p.stderr:
                raise ValueError("mutant not killed by a check: %d: %r" % (idx, p.stderr[-180:]))
    print("Physical one-line mathematical mutants killed:", len(mutations()))


if __name__ == "__main__":
    if sys.argv[1:2] == ["--probe-flags"]:
        actual = [int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize]
        check(list(map(int, sys.argv[2:])) == actual, "child flags")
        print("flags matched", flush=True)
        probes()
    elif sys.argv[1:] == ["--probe"]:
        probes()
    elif sys.argv[1:] == ["--mutate"]:
        probes()
        mutate()
    elif sys.argv[1:] == ["--all-pentagons"]:
        all_pentagons()
    elif not sys.argv[1:]:
        probes()
        small()
        stable_counts()
        pentagons()
        all_pentagons()
        sweep()
    else:
        raise SystemExit("usage: python verify_tfree_sparse_ramsey.py [--mutate | --all-pentagons]")
