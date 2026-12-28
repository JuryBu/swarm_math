"""Independent finite witnesses; rightmost-first tuple functions, zero-based."""
import ast
import collections
import hashlib
import itertools
import math
import os
import subprocess
import sys
import tempfile


class Fault(Exception):
    pass


def need(value, tag):
    if not value:
        raise Fault(tag)


def one(k):
    return tuple(range(k))


def mul(p, q):
    return tuple(p[j] for j in q)


def inv(p):
    return tuple(p.index(j) for j in range(len(p)))


def length(p):
    return sum(x > y for i, x in enumerate(p) for y in p[i + 1:])


def cyc(p):
    todo = set(range(len(p)))
    count = 0
    while todo:
        j = min(todo)
        count += 1
        while j in todo:
            todo.remove(j)
            j = p[j]
    return count


def swap(k, i):
    p = list(range(k))
    p[i], p[i + 1] = p[i + 1], p[i]
    return tuple(p)


def from_word(k, inds):
    p = one(k)
    for i in inds:
        p = mul(p, swap(k, i))
    return p


def brick(k):
    return from_word(k, range(k - 2, -1, -2))


def ak():
    # Explicit enumeration: one DFS branch per ordered list of successive quotients.
    # Independent finite structural check at seven, DP over distinct penultimate states.
    cycles = {}
    info = {}
    for k in range(2, 8):
        ps = list(itertools.permutations(range(k)))
        cycles[k] = [p for p in ps if cyc(p) == 1]
        info[k] = {p: length(p) for p in ps}
        need(len(cycles[k]) == math.factorial(k - 1), 'A cycle count')
    paths = collections.Counter()
    low = {}
    winners = {}
    additive = collections.Counter()
    states = {}

    def visit(chain, score, qscore):
        k = len(chain)
        p = chain[-1]
        if k > 1:
            paths[k] += 1
            if k not in low or score < low[k]:
                low[k], winners[k] = score, [chain]
            elif score == low[k]:
                winners[k].append(chain)
            if qscore == info[k][p]:
                additive[k] += 1
                need(all(x == tuple(reversed(one(j))) for j, x in enumerate(chain, 1)), 'additive reversal')
        if k == 6:
            if p not in states:
                states[p] = [0, score, 0]
            row = states[p]
            row[0] += 1
            if score < row[1]:
                row[1], row[2] = score, 0
            if score == row[1]:
                row[2] += 1
            return
        embed = p + (k,)
        for u in cycles[k + 1]:
            end = mul(embed, u)
            visit(chain + (end,), score + info[k + 1][end], qscore + info[k + 1][u])

    visit(((0,),), 0, 0)
    for k in range(2, 7):
        need(paths[k] == math.prod(math.factorial(j) for j in range(1, k)), 'A all branches')
        need(low[k] == k * k // 4, 'A minimum')
        need(winners[k] == [tuple(brick(j) for j in range(1, k + 1))], 'A unique entire path')
        need(additive[k] == 1, 'A additive unique count')
    bs = [brick(k) for k in range(1, 8)]
    need(sum(length(v) for v in bs) == 12, 'A seven witness cost')
    for k in range(1, 7):
        need(cyc(mul(inv(bs[k - 1] + (k,)), bs[k])) == 1, 'A seven witness quotients')
    # Each state stores all prefix multiplicity and the best cost/multiplicity.
    best, cnt, total, last = 100, 0, 0, set()
    for p, (ways, val, opt) in states.items():
        for u in cycles[7]:
            v = mul(p + (6,), u)
            total += ways
            z = val + info[7][v]
            if z < best:
                best, cnt, last = z, 0, set()
            if z == best:
                cnt += opt
                last.add(v)
    need((total, best, cnt, last) == (24883200, 12, 1, {brick(7)}), 'A seven DP')
    print('A explicit totals', [paths[k] for k in range(2, 7)], 'minimum', [low[k] for k in range(2, 7)])
    print('A additive unique each; DP7 prefix states,paths,best,winners', len(states), total, best, cnt)


def avoids(p):
    n = len(p)
    for i, j, k in itertools.combinations(range(n), 3):
        if p[i] > p[j] > p[k]:
            return False
    for i, j, k, m in itertools.combinations(range(n), 4):
        if p[k] < p[m] < p[i] < p[j]:
            return False
    return True


def support(p):
    return frozenset(i for i in range(len(p) - 1) if max(p[:i + 1]) > i)


def boolean():
    rows = []
    for k in range(1, 8):
        allp = list(itertools.permutations(range(k)))
        target = {p for p in allp if length(p) == k - cyc(p)}
        patterns = {p for p in allp if avoids(p)}
        words = set()
        for d in range(k):
            for edges in itertools.permutations(range(k - 1), d):
                v = from_word(k, edges)
                need(support(v) == frozenset(edges), 'support recovered by cuts')
                words.add(v)
        need(target == words == patterns, 'Boolean exact sets')
        need(len(target) == (1, 2, 5, 13, 34, 89, 233)[k - 1], 'Boolean known counts')
        match = [p for p in words if all(abs(j - x) <= 1 for j, x in enumerate(p))]
        tests, full = 0, 0
        for p in target:
            j = support(p)
            for h in match:
                m = support(h)
                kcycles = cyc(mul(h, p))
                need(kcycles == cyc(p) + len(m & j) - len(m - j), 'split merge identity')
                need((kcycles == 1) == (m.isdisjoint(j) and len(m | j) == k - 1), 'complement iff')
                tests += 1
                full += (kcycles == 1)
        rows.append((len(words), tests, full))
    print('Boolean (distinct,times matching,full products)', rows)


def sgens(k):
    base = [swap(2 * k, k - 1)]
    for i in range(1, k):
        base.append(mul(swap(2 * k, k - 1 - i), swap(2 * k, k - 1 + i)))
    return base


def signed():
    # Cayley BFS, not the type-B length formula. Enumerate towers by endpoint tests.
    frontier = [((), 0, ())]
    expected = []
    for k in range(1, 5):
        e, gs = one(2 * k), sgens(k)
        d = {e: 0}
        queue = collections.deque([e])
        while queue:
            u = queue.popleft()
            for g in gs:
                v = mul(u, g)
                if v not in d:
                    d[v] = d[u] + 1
                    queue.append(v)
        need(len(d) == (2 ** k) * math.factorial(k), 'B BFS order')
        mx = max(d.values())
        neg = tuple(reversed(e))
        need([u for u in d if d[u] == mx] == [neg] and mx == k * k, 'B longest')
        prev = (0,) + tuple(range(2 * k - 2, 0, -1)) + (2 * k - 1,)
        need((cyc(mul(inv(prev), neg)) == 1) == (k == 1), 'B longest failure')
        br = e
        for j in range(k - 1, -1, -2):
            br = mul(br, gs[j])
        expected.append(br)
        new = []
        for v, cost, chain in frontier:
            prior = (0,) + tuple(i + 1 for i in v) + (2 * k - 1,)
            left = inv(prior)
            children = 0
            for w, depth in d.items():
                if cyc(mul(left, w)) == 1:
                    new.append((w, cost + depth, chain + (w,)))
                    children += 1
            need(children == 2 ** (k - 1) * math.factorial(k - 1), 'B branching')
        frontier = new
        mn = min(c for _, c, _ in new)
        wins = [p for _, c, p in new if c == mn]
        need(mn == (k + 1) ** 2 // 4 and wins == [tuple(expected)], 'B minimum and uniqueness')
        print('B level,towers,cost,multiplicity,longest-is-tower-step', k, len(new), mn, len(wins), k == 1)


class Group:
    def __init__(self, table):
        self.t = table
        self.n = len(table)
        self.iv = [r.index(0) for r in table]
        need(all(table[0][i] == table[i][0] == i for i in range(self.n)), 'table identity')

    @classmethod
    def symmetric(cls, n):
        perm = list(itertools.permutations(range(n)))
        ids = {p: i for i, p in enumerate(perm)}
        return cls([[ids[mul(p, q)] for q in perm] for p in perm])

    @classmethod
    def product(cls, m, idx):
        # D(2m) x C_idx: (r,f,z)(s,h,w)=(r+(-1)^f s,f+h,z+w).
        tup = list(itertools.product(range(m), range(2), range(idx)))
        ids = {v: j for j, v in enumerate(tup)}
        def pair(x, y):
            r, f, z = x
            s, h, w = y
            return ((r + (-1) ** f * s) % m, f ^ h, (z + w) % idx)
        return cls([[ids[pair(x, y)] for y in tup] for x in tup])

    def sub(self, a, b):
        seen, stack = {0}, [0]
        while stack:
            v = stack.pop()
            for s in (a, b):
                x = self.t[v][s]
                if x not in seen:
                    seen.add(x)
                    stack.append(x)
        return frozenset(seen)

    def edge_set(self, order):
        return {edge(x, order[(i + 1) % len(order)]) for i, x in enumerate(order)}

    def stabilizer(self, edges):
        return {z for z, row in enumerate(self.t) if all(edge(row[x], row[y]) in edges for x, y in edges)}

    def genpairs(self):
        invol = [x for x in range(1, self.n) if self.iv[x] == x]
        hs = collections.defaultdict(list)
        for a, b in itertools.permutations(invol, 2):
            hs[self.sub(a, b)].append((a, b))
        return hs

    def glue(self, hset, path, a, b):
        joins = set()
        for h in hset:
            block = [self.t[h][x] for x in path]
            for x, y in zip(block, block[1:]):
                joins.add(edge(x, y))
            joins.add(edge(block[0], self.t[self.t[h][a]][path[0]]))
            joins.add(edge(block[-1], self.t[self.t[h][b]][path[-1]]))
        return joins

    def make(self, hset, pairs, deg=False, cert=False):
        t = self.t
        a = pairs[0][0]
        parts = sorted({tuple(sorted(t[h][x] for h in hset)) for x in range(self.n)})
        need(parts[0][0] == 0, 'identity transversal')
        if deg:
            j = next(i for i, part in enumerate(parts) if t[a][part[0]] != t[part[0]][a])
            parts.append(parts.pop(j))
        path = [0]
        for part in parts[1:]:
            path.append(next(v for v in part if v != t[path[-1]][a]))
        x = path[-1]
        b = next(c for z, c in pairs if z == a and t[self.iv[x]][t[c][x]] != a)
        es = self.glue(hset, path, a, b)
        adj = [set() for _ in t]
        gens, marks = set(), set()
        for v, w in es:
            lab = t[self.iv[v]][w]
            gens.update((lab, self.iv[lab]))
            if lab == a:
                marks.update((v, w))
            adj[v].add(w)
            adj[w].add(v)
        need(all(len(nb) == 2 for nb in adj) and len(es) == self.n, 'simple spanning 2-factor')
        walk, old, cur = [], -1, 0
        while cur not in walk:
            walk.append(cur)
            old, cur = cur, min(adj[cur] - {old})
        need(len(walk) == self.n and cur == 0, 'one cycle')
        need(0 not in gens and all(self.iv[g] in gens for g in gens), 'simple inverse closed Cayley labels')
        graph = {edge(v, t[v][g]) for v in range(self.n) for g in gens}
        need(len(graph) * 2 == self.n * len(gens) and es <= graph, 'actual Cayley graph and containment')
        need(self.stabilizer(es) == hset and marks == hset, 'full regular stabilizer and markers')
        if cert:
            print('certificate (lex IDs): a,b,path,labels,stabilizer', a, b, path, sorted(gens), sorted(hset))
        return len(gens), len(es), len(graph)


def edge(a, b):
    return (min(a, b), max(a, b))


def possible(n):
    # Formula oracle via integer factorization. No generation by pairs of reflections.
    out = {4} if n >= 4 else set()
    for m in range(3, math.factorial(n) + 1):
        rem, cost = m, 0
        for p in range(2, m + 1):
            if p > rem:
                break
            power = 1
            while rem % p == 0:
                rem //= p
                power *= p
            if power > 1:
                cost += power
        if cost <= n:
            out.add(2 * m)
    return out


def cayley():
    for n in range(3, 6):
        g = Group.symmetric(n)
        hs = g.genpairs()
        stat = collections.Counter()
        graphs = []
        for h, pairs in hs.items():
            graphs.append(g.make(h, pairs))
            stat[len(h)] += 1
        need(set(stat) == possible(n), 'S_n exact order spectrum')
        perm = list(itertools.permutations(range(n)))
        if n == 4:
            ex = next(h for h in hs if len(h) == 6 and all(perm[i][-1] == 3 for i in h))
            g.make(ex, hs[ex], cert=True)
        if n == 5:
            ex = next(h for h in hs if len(h) == 12)
            g.make(ex, hs[ex], cert=True)
        small = [a for a in range(1, g.n) if g.iv[a] == a]
        for a in small:
            g.make(frozenset((0, a)), [(a, a)], True)
        print('S', n, 'all embedded (order,count)', sorted(stat.items()), 'reflection-only groups', len(small))
        print('S', n, 'first Cayley (degree,cycle edges,graph edges)', graphs[0])
    count = 0
    for m in (2, 3, 4, 5, 6):
        for idx in (1, 2, 3):
            g = Group.product(m, idx)
            h = frozenset(range(0, g.n, idx))
            pairs = g.genpairs()[h]
            g.make(h, pairs)
            count += 1
    print('D_(2m) x C_q m=2..6 q=1..3 exact marker constructions', count)


def converse():
    # Exhaust all unlabeled-start/orientation-normalized polygons on a labeled regular D8.
    # Compare containment with every transversal/gluing choice on a fixed index-2 Klein four.
    g = Group.product(4, 1)
    h, pairs = next((h, p) for h, p in g.genpairs().items() if len(h) == 4)
    paths = set()
    for x, y in itertools.permutations(range(8), 2):
        if y in {g.t[v][x] for v in h}:
            continue
        for a, b in pairs:
            paths.add(frozenset(g.glue(h, (x, y), a, b)))
    actual, count = set(), 0
    for seq in itertools.permutations(range(1, 8)):
        if seq[0] > seq[-1]:
            continue
        count += 1
        es = frozenset(g.edge_set((0,) + seq))
        if h <= g.stabilizer(es):
            actual.add(es)
    need(paths == actual and len(actual) > 0 and count == 2520, 'transversal converse all polygons')
    print('D8 vs fixed V4: all cyclic orders,carrying V4', count, len(actual))


def primitive():
    p, q = (1, 0, 2), (0, 2, 1)
    need(mul(p, q) == (1, 2, 0), 'rightmost first')
    need(inv((1, 2, 0)) == (2, 0, 1), 'inverse')
    need(length((3, 2, 1, 0)) == 6 and length((0, 1)) == 0, 'length boundary')
    need(cyc((2, 1, 0, 3)) == 3, 'singleton cycles included')
    need(brick(5) == (0, 2, 1, 4, 3) and brick(4) == (1, 0, 3, 2), 'brick colors')
    need(not avoids((2, 3, 0, 1)) and not avoids((2, 1, 0)) and avoids((2, 0, 1)), 'forbidden patterns')
    need(support((1, 2, 0, 3)) == {0, 1}, 'proper cuts')
    need(sgens(2) == [(0, 2, 1, 3), (1, 0, 3, 2)], 'signed generators')
    need(edge(4, 1) == edge(1, 4) == (1, 4), 'undirected edges')
    need(possible(3) == {6} and possible(5) == {4, 6, 8, 10, 12}, 'prime-power order test')
    g = Group.symmetric(3)
    es = g.edge_set((0, 1, 2, 3, 4, 5))
    need(len(es) == 6 and (0, 5) in es, 'cyclic closure')
    need(len(g.stabilizer(es)) == 2, 'direct symmetry probe')
    need(g.sub(1, 2) == set(range(6)), 'generated subgroup')
    print('primitives independent golden vectors OK')


RUN = {'P': primitive, 'A': ak, 'L': boolean, 'B': signed, 'D': cayley, 'T': converse}


# Physical mutations (replace algorithmic source, never expected result/test code).
MUT = [
    ('P', 'tuple(p[j] for j in q)', 'tuple(q[j] for j in p)'),
    ('P', 'tuple(p.index(j) for j in range(len(p)))', 'tuple(p)'),
    ('P', 'sum(x > y for', 'sum(x < y for'),
    ('P', 'count += 1\n        while j', 'count += 2\n        while j'),
    ('P', 'range(k - 2, -1, -2)', 'range(k - 3, -1, -2)'),
    ('P', 'p[i] > p[j] > p[k]', 'p[i] < p[j] < p[k]'),
    ('P', 'p[k] < p[m] < p[i] < p[j]', 'p[k] < p[m] < p[j] < p[i]'),
    ('P', 'max(p[:i + 1]) > i', 'max(p[:i + 1]) >= i'),
    ('P', 'base = [swap(2 * k, k - 1)]', 'base = [swap(2 * k, 0)]'),
    ('P', 'min(a, b), max(a, b)', 'a, b'),
    ('P', 'out = {4} if n >= 4', 'out = {4} if n >= 3'),
    ('P', 'if cost <= n:', 'if cost < n:'),
    ('P', 'cost += power', 'cost += 1'),
    ('P', 'order[(i + 1) % len(order)]', 'order[(i + 2) % len(order)]'),
    ('P', 'in edges for x, y in edges)', 'in edges for x, y in list(edges)[:0])'),
    ('P', 'for s in (a, b):', 'for s in (a, a):'),
    ('A', 'paths[k] += 1', 'paths[k] += 2'),
    ('A', 'score + info[k + 1][end]', 'score + info[k + 1][u]'),
    ('A', 'if qscore == info[k][p]:', 'if qscore < info[k][p]:'),
    ('A', 'row[2] += 1', 'row[2] += 2'),
    ('A', 'total += ways', 'total += 1'),
    ('A', 'z = val + info[7][v]', 'z = val + info[7][u]'),
    ('L', 'if length(p) == k - cyc(p)', 'if length(p) < k - cyc(p)'),
    ('L', 'for d in range(k):', 'for d in range(max(0, k - 1)):'),
    ('L', 'if all(abs(j - x) <= 1', 'if all(abs(j - x) <= 2'),
    ('B', 'd[v] = d[u] + 1', 'd[v] = d[u] + 2'),
    ('B', 'range(k - 1, -1, -2)', 'range(k - 2, -1, -2)'),
    ('B', 'if cyc(mul(left, w)) == 1:', 'if cyc(mul(left, w)) == 2:'),
    ('B', 'new.append((w, cost + depth,', 'new.append((w, cost + 1,'),
    ('D', 'marks.update((v, w))', 'marks.add(v)'),
    ('D', 'for v in range(self.n) for g in gens', 'for v in range(1) for g in gens'),
    ('D', 'joins.add(edge(block[-1], self.t[self.t[h][b]][path[-1]]))',
     'joins.add(edge(block[-1], self.t[self.t[h][a]][path[-1]]))'),
    ('T', 'if h <= g.stabilizer(es):', 'if h == g.stabilizer(es):'),
    ('T', 'if seq[0] > seq[-1]:', 'if seq[0] == seq[-1]:'),
]


def raw(path):
    with open(path, 'rb') as stream:
        return stream.read()


def audit(data):
    need(data.isascii() and b'\r' not in data and data.endswith(b'\n'), 'ASCII LF')
    need(not data.startswith(b'#!') and max(map(len, data.splitlines())) <= 115, 'source shape')
    tree = ast.parse(data, feature_version=(3, 9))
    for node in ast.walk(tree):
        need(not isinstance(node, (ast.Assert, ast.Div)), 'forbidden operations')
        need(not isinstance(node, ast.Constant) or not isinstance(node.value, float), 'no float literals')


def mutations():
    base = raw(__file__)
    audit(base)
    front, tail = base.split(b'# Physical mutations', 1)
    rec = hashlib.sha256()
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, 'changed.py')
        for i, (test, before, after) in enumerate(MUT, 1):
            old, new = before.encode('ascii'), after.encode('ascii')
            need(front.count(old) == 1, 'unique target ' + str(i))
            change = front.replace(old, new, 1) + b'# Physical mutations' + tail
            need(change != base, 'actual source change')
            with open(path, 'wb') as f:
                f.write(change)
            results = []
            for flag in ([], ['-O']):
                cmd = [sys.executable, '-B', '-S'] + flag + [path, '--section', test]
                cp = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=120)
                need(cp.returncode == 7 and cp.stderr == b'' and b'REFUTED ' in cp.stdout, 'mutant ' + str(i))
                results.append(cp.stdout)
            need(results[0] == results[1], 'dual child output')
            rec.update(hashlib.sha256(change).digest())
            rec.update(hashlib.sha256(results[0]).digest())
    print('physical mutations killed in both child modes:', len(MUT), 'child stderr: 0 B')
    print('ordered source/rejection receipt', rec.hexdigest())


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    if len(sys.argv) == 3 and sys.argv[1] == '--section':
        RUN[sys.argv[2]]()
    elif sys.argv[1:] in ([], ['--mutations']):
        audit(raw(__file__))
        for fun in RUN.values():
            fun()
        if sys.argv[1:]:
            mutations()
    else:
        raise Fault('unknown arguments')


if __name__ == '__main__':
    try:
        main()
    except Fault as err:
        print('REFUTED', str(err))
        sys.exit(7)
