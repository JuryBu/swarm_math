import ast
import itertools as it
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


def need(b, label):
    if not b:
        raise ValueError(label)


def subsets(n, k):
    return it.combinations(range(n), k)


def pop(x):
    return bin(x).count("1")


def canon(rows):
    n = len(rows)
    rr = range(n)
    blocks = defaultdict(list)
    for i in rr:
        blocks[pop(rows[i]), sum((r >> i) & 1 for r in rows)].append(i)
    bags = [list(it.permutations(blocks[k])) for k in sorted(blocks)]
    best = None
    for perm in it.product(*bags):
        p = sum(perm, ())
        seq = tuple(sum(1 << j for j in rr if rows[v] & (1 << p[j])) for v in p)
        if best is None or seq < best:
            best = seq
    return best


def grow(old, n):
    ans = set()
    for r in old:
        for v in range(1 << n):
            if any(not ((v >> i) & 1) and (r[i] & v) for i in range(n)):
                continue
            a = tuple(x | (((v >> i) & 1) << n) for i, x in enumerate(r)) + (0,)
            ans.add(canon(a))
    return sorted(ans)


def close(n, edges):
    rows = [0] * n
    for i, j in edges:
        rows[i] |= 1 << j
    for k in range(n):
        for i in range(n):
            if (rows[i] >> k) & 1:
                rows[i] |= rows[k]
    need(all(not (rows[i] >> i) & 1 for i in range(n)), "cycle")
    return tuple(rows)


class Sets:
    def __init__(self, n):
        self.p = list(range(n))

    def root(self, i):
        p = self.p
        while p[i] != i:
            p[i] = p[p[i]]
            i = p[i]
        return i

    def join(self, i, j):
        if i != j:
            self.p[self.root(i)] = self.root(j)


def structure(r):
    n = len(r)
    full = range(1 << n)
    cs = [s for s in full if all(((r[i] >> j) | (r[j] >> i)) & 1
          for i, j in subsets(n, 2) if (s >> i) & (s >> j) & 1)]
    facets = [s for s in cs if all((s | (1 << i)) not in cs for i in range(n) if not (s >> i) & 1)]
    a, b = Sets(len(facets)), Sets(len(facets))
    for i, j in subsets(len(facets), 2):
        t = pop(facets[i] & facets[j])
        if t >= 2:
            a.join(i, j)
        if t >= 3:
            b.join(i, j)
    cols = {}
    for i, s in enumerate(facets):
        if pop(s) >= 4:
            cols[b.root(i)] = a.root(i)
    triple = {}
    for i, s in enumerate(facets):
        for t in it.combinations([j for j in range(n) if s & (1 << j)], 3):
            triple[frozenset(t)] = b.root(i)
    return cols, triple


def algebra(r):
    n = len(r)
    v = [(i, j) for i in range(n) for j in range(n) if (r[i] >> j) & 1]
    ix = dict((q, i) for i, q in enumerate(v))
    m = [[ix[x, t] if y == u else -1 for u, t in v] for x, y in v]
    return v, m


def raw(r):
    v, m = algebra(r)
    d = len(v)
    rr = range(d)
    z = d ** 3
    cz = d ** 2
    u, h = Sets(z + 1), Sets(cz + 1)
    sq = {q for row in m for q in row if q != -1}
    ann = {i for i in rr if all(k == -1 for k in m[i]) and all(row[i] == -1 for row in m)}
    right = [[-1] * d for i in rr]
    left = [[-1] * d for i in rr]
    for i in rr:
        for j in rr:
            k = m[i][j]
            if k != -1:
                right[j][k] = i
                left[i][k] = j
    for i in rr:
        for j in rr:
            ij = m[i][j]
            for t in rr:
                a = right[j][t]
                b = left[i][t]
                h.join(i * d + a if a >= 0 else cz, ij * d + t if ij >= 0 else cz)
                h.join(j * d + b if b >= 0 else cz, ij * d + t if ij >= 0 else cz)
            for k in rr:
                jk = m[j][k]
                for t in rr:
                    a = right[k][t]
                    b = left[i][t]
                    x = (i * d + j) * d + a if a >= 0 else z
                    y = (ij * d + k) * d + t if ij >= 0 else z
                    w = (i * d + jk) * d + t if jk >= 0 else z
                    s = (j * d + k) * d + b if b >= 0 else z
                    if x != y:
                        u.join(x, y)
                    if w != y:
                        u.join(w, y)
                    if s != y:
                        u.join(s, y)
    tdim, pdim = set(), set()
    for i, j, t in it.product(rr, repeat=3):
        if i not in sq and j not in sq and t in ann:
            continue
        tdim.add(u.root((i * d + j) * d + t))
        ij = m[i][j]
        if ij >= 0:
            pdim.add(h.root(ij * d + t))
    return len(tdim - {u.root(z)}), len(pdim - {h.root(cz)})


def eval_classes(r, cols, triple, p, pick=None):
    v, m = algebra(r)
    d = len(v)
    rr = range(d)
    wt = []
    for i in rr:
        row = []
        for j in rr:
            t = m[i][j]
            if t == -1:
                row.append(0)
            else:
                c = triple[frozenset(v[i] + v[j])]
                w = c + 1 if pick is None else int(c == pick)
                row.append(w % p if p else w)
        wt.append(row)
    def red(a):
        return a % p if p else a
    for i, j, k in it.product(rr, repeat=3):
        a, b = m[i][j], m[j][k]
        lt = m[a][k] if a >= 0 else -1
        rt = m[i][b] if b >= 0 else -1
        need(lt == rt, "dot associative")
        if lt < 0:
            continue
        w, x, y, z = wt[i][j], wt[a][k], wt[j][k], wt[i][b]
        need(w == x == y == z, "mixed equations")
        need(red(w * x) == red(y * z), "quadratic equations")


def fence(k):
    signs = [1, 1] + [(-1 if i % 2 == 0 else 1) for i in range(k)] + [(-1) ** (k + 1)] * 2
    n = len(signs) + 2
    edges = [(0, i) for i in range(1, n)]
    edges += [(i + 1, i + 2) if s == 1 else (i + 2, i + 1) for i, s in enumerate(signs)]
    return close(n, edges)


def induced(r, s):
    v = [i for i in range(len(r)) if (s >> i) & 1]
    return tuple(sum(1 << j for j, t in enumerate(v) if (r[x] >> t) & 1) for x in v)


def gain(r):
    c, _ = structure(r)
    return len(c) - len(set(c.values()))


def smoke():
    y = close(6, [(0, 1), (1, 2), (1, 3), (2, 4), (3, 5)])
    y5 = induced(y, 31)
    need(raw(y) == (2, 1), "Y6 raw gap")
    need(raw(y5) == (1, 1), "Y5 raw gap")
    need(len(structure(y)[1]) == 8, "Y6 transitive triples")
    need(len(structure(y5)[1]) == 5, "Y5 transitive triples")
    need(gain(y) == 1 and gain(y5) == 0, "Y examples")
    cone = close(7, [(i, j) for i in range(6) for j in range(6) if (y[i] >> j) & 1] +
                 [(i, 6) for i in range(6)])
    need(gain(cone) == 0 and raw(cone) == (1, 1), "nonheredity")
    for arm in (3, 4):
        n = 2 + 2 * arm
        edges = [(0, 1)]
        for start in (2, 2 + arm):
            edges.append((1, start))
            edges.extend((i, i + 1) for i in range(start, start + arm - 1))
        tall = close(n, edges)
        need(gain(tall) == 1 and raw(tall) == (2, 1), "tall branch")
    for k in range(4):
        a = fence(k)
        need(gain(a) == 1, "fence gap")
        need(raw(a) == (2, 1), "fence raw")
        need(all(gain(induced(a, s)) == 0 for s in range((1 << len(a)) - 1)), "fence minimality")
    for r in (y, y5, cone, fence(1)):
        cols, triples = structure(r)
        for p in (0, 2, 3):
            eval_classes(r, cols, triples, p)
    need(len(grow(grow([()], 0), 1)) == 2, "growth")
    # A two-dimensional zero dot algebra; e1*e1=e2 and e2*e1=e2 only.
    star = [[1, -1], [1, -1]]
    need(star[star[0][0]][0] != star[0][star[0][0]], "nonassociative annihilator product")


def minimal_masks(masks):
    acc = []
    for s in sorted(set(masks), key=lambda t: (pop(t), t)):
        if not any(v & s == v for v in acc):
            acc.append(s)
    return set(acc)


def support_catalog(r):
    n = len(r)
    chains = []
    for k in (3, 4):
        for vs in subsets(n, k):
            if all(((r[i] >> j) | (r[j] >> i)) & 1 for i, j in it.combinations(vs, 2)):
                chains.append(sum(1 << v for v in vs))
    tetra = [i for i, t in enumerate(chains) if pop(t) == 4]
    if len(tetra) < 2:
        return set()
    def network(threshold):
        adj = [[] for t in chains]
        for i, j in subsets(len(chains), 2):
            if pop(chains[i] & chains[j]) >= threshold:
                adj[i].append(j)
                adj[j].append(i)
        return adj
    def paths(adj, start):
        labels = [set() for t in chains]
        labels[start].add(chains[start])
        todo = [(start, chains[start])]
        while todo:
            t, s = todo.pop()
            if s not in labels[t]:
                continue
            for j in adj[t]:
                q = s | chains[j]
                if any(v & q == v for v in labels[j]):
                    continue
                labels[j] = {v for v in labels[j] if v & q != q}
                labels[j].add(q)
                todo.append((j, q))
        return labels
    g2, g3 = network(2), network(3)
    vals = set()
    for ix, i in enumerate(tetra[:-1]):
        weak = paths(g2, i)
        strong = paths(g3, i)
        for j in tetra[ix + 1:]:
            vals.update(s for s in weak[j] if not any(t & s == t for t in strong[j]))
    return minimal_masks(vals)



def census():
    old = [()]
    for n, expect in enumerate((1, 1, 2, 5, 16, 63, 318, 2045)):
        if n:
            old = grow(old, n - 1)
        need(len(old) == expect, "unlabeled count")
        hist = Counter()
        minimal = 0
        for r in old:
            cols, triples = structure(r)
            a, b = len(cols), len(set(cols.values()))
            need(raw(r) == (a, b), "independent raw quotient")
            for p in (0, 2, 3):
                eval_classes(r, cols, triples, p)
                if a > b:
                    for c in cols:
                        eval_classes(r, cols, triples, p, c)
            hist[a - b] += 1
            if a > b and all(gain(induced(r, s)) == 0 for s in range((1 << n) - 1)):
                minimal += 1
            badsubs = set()
            for size in range(6, n + 1):
                for vs in subsets(n, size):
                    mask = sum(1 << j for j in vs)
                    if gain(induced(r, mask)):
                        badsubs.add(mask)
            need(support_catalog(r) == minimal_masks(badsubs), "minimal ribbon footprints")
        print("n=%d histogram=%s induced_minimal=%d" % (n, sorted(hist.items()), minimal), flush=True)


def mutation():
    src = Path(__file__).read_bytes().decode("ascii")
    targets = [
        ("if t >= 2:", "if t >= 1:"),
        ("if t >= 2:", "if t >= 3:"),
        ("if t >= 3:", "if t >= 2:"),
        ("if t >= 3:", "if t >= 4:"),
        ("if pop(s) >= 4:", "if pop(s) >= 3:"),
        ("if pop(s) >= 4:", "if pop(s) >= 5:"),
        ("cols[b.root(i)] = a.root(i)", "cols[a.root(i)] = b.root(i)"),
        ("cols[b.root(i)] = a.root(i)", "cols[b.root(i)] = i"),
        ("if y == u else -1", "if y == u and x == t else -1"),
        ("right[j][k] = i", "right[j][k] = j"),
        ("left[i][k] = j", "left[i][k] = i"),
        ("if k != -1:", "if k == -1:"),
        ("ij = m[i][j]", "ij = m[j][i]"),
        ("jk = m[j][k]", "jk = m[k][j]"),
        ("a = right[k][t]", "a = left[k][t]"),
        ("b = left[i][t]", "b = right[i][t]"),
        ("u.join(w, y)", "u.join(w, z)"),
        ("u.join(x, y)", "u.join(x, z)"),
        ("u.join(s, y)", "u.join(s, z)"),
        ("if i not in sq and j not in sq and t in ann:", "if False:"),
        ("pdim.add(h.root(ij * d + t))", "pdim.add(h.root(t * d + ij))"),
        ("rows[i] |= rows[k]", "rows[i] &= rows[k]"),
        ("s & (1 << j)], 3)", "s & (1 << j)], 2)"),
        ("if b >= 0 else -1", "if b < 0 else -1"),
        ("w, x, y, z = wt[i][j], wt[a][k], wt[j][k], wt[i][b]",
         "w, x, y, z = wt[j][i], wt[a][k], wt[j][k], wt[i][b]"),
    ]
    cut = src.index("def mutation():")
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory, "changed.py")
        for no, (needle, replacement) in enumerate(targets):
            need(needle in src[:cut], "mutation site")
            edited = src[:cut].replace(needle, replacement, 1) + src[cut:]
            need(sum(a != b for a, b in zip(src.splitlines(), edited.splitlines())) == 1, "physical edit")
            path.write_bytes(edited.encode("ascii"))
            res = subprocess.run([sys.executable, "-B", "-S", str(path), "--smoke"], capture_output=True)
            need(res.returncode == 1 and b"ValueError: " in res.stderr, "surviving mutation %d" % no)
            need(b"ValueError: format" not in res.stderr, "nonmathematical kill")
    print("killed %d/%d physical mutations" % (len(targets), len(targets)))


if __name__ == "__main__":
    code = Path(__file__).read_bytes()
    need(b"\r" not in code and max(map(len, code.splitlines())) <= 115, "format")
    need(not any(isinstance(k, (ast.Div, ast.Assert)) for k in ast.walk(ast.parse(code))), "syntax")
    if sys.argv[1:] == ["--mutate"]:
        mutation()
    else:
        smoke()
        if sys.argv[1:] != ["--smoke"]:
            census()
