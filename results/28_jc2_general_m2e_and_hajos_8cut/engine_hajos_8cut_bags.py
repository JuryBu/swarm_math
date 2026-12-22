"""Hajos stage: exact certificates, streaming sparse GF(2), no external compiler."""
import itertools
import sys


def pairmap(n, pairs):
    a = [-1] * n
    for i, j in pairs:
        if not (0 <= i < n and 0 <= j < n and i != j and a[i] < 0 and a[j] < 0):
            raise ValueError("nonmatching")
        a[i], a[j] = j, i
    return a


def forced(phys):
    by = {}
    for i, v in enumerate(phys):
        by.setdefault(v, []).append(i)
    if any(len(g) > 2 for g in by.values()):
        raise ValueError("branch")
    return pairmap(len(phys), (g for g in by.values() if len(g) == 2))


def contract(fix, move):
    out = {}
    for x, z in enumerate(fix):
        if z != -1:
            continue
        y = move[x]
        while y != -1 and fix[y] != -1:
            y = move[fix[y]]
        out[x] = y
    return out


def closed(p, q):
    unseen = set(range(len(p)))
    count = 0
    while unseen:
        stack = [unseen.pop()]
        full = True
        while stack:
            v = stack.pop()
            for u in (p[v], q[v]):
                if u < 0:
                    full = False
                elif u in unseen:
                    unseen.remove(u)
                    stack.append(u)
        count += int(full)
    return count


def common(m, t):
    # Two dictionaries on the same set, first perfect, second partial.
    m, t = dict(m), dict(t)
    holes = sorted(i for i in t if t[i] < 0)
    for x, y in zip(holes[::2], holes[1::2]):
        t[x], t[y] = y, x
    out = []
    while m:
        x = min(m)
        if len(m) == 2:
            out.append((x, m[x]))
            break
        y = min(i for i in m if i != x and i != m[x] and i != t[x])
        out.append((x, y))
        for d in (m, t):
            u, v = d.pop(x), d.pop(y)
            d[u], d[v] = v, u
    return out


def optimum(fl, fr):
    z = closed(fl, fr)
    mixed = any(v == -1 for v in contract(fr, fl).values())
    return z + (1 if mixed else 2)


def extend(fix, base, other):
    r = list(fix)
    for x, y in common(contract(fix, base), contract(fix, other)):
        r[x], r[y] = y, x
    return r


def partners(left, right, f):
    n = len(f)
    inv = [0] * n
    for i, j in enumerate(f):
        inv[j] = i
    fl = forced(left)
    right_on_left = [right[j] for j in f]
    fr = forced(right_on_left)
    mr = [inv[j ^ 1] for j in f]
    s = extend(fr, mr, fl)
    r = extend(fl, [i ^ 1 for i in range(n)], s)
    return r, [f[s[inv[j]]] for j in range(n)], optimum(fl, fr)


def walecki(n):
    m = (n - 1) // 2
    if n < 3 or n != 2 * m + 1:
        raise ValueError("odd order required")
    for i in range(m):
        c = [2 * m, i]
        for d in range(1, m):
            c.extend(((i - d) % (2 * m), (i + d) % (2 * m)))
        c.append((i - m) % (2 * m))
        yield c


def cycle_edges(c):
    return [tuple(sorted((v, c[(j + 1) % len(c)]))) for j, v in enumerate(c)]


def ordered(n, phys, r):
    extra = sorted(set(range(n)) - set(phys))
    start = 0
    seq = []
    for _ in range(len(r) // 2):
        j = start ^ 1
        nxt = r[j]
        seq.append(phys[start])
        if phys[j] != phys[nxt]:
            seq.append(phys[j])
            seq.extend(extra)
            extra = []
        start = nxt
    if start != 0 or sorted(seq) != list(range(n)):
        raise ValueError("not Hamilton")
    return dict(zip(next(walecki(n)), seq))


def split_shore(n, phys, perm):
    cut = {}
    for i in range(0, len(phys), 2):
        a, b = phys[i:i + 2]
        cut[a, b], cut[b, a] = (i, i + 1), (i + 1, i)
    pure, route = [], {}
    for base in walecki(n):
        c = [perm.get(x, x) for x in base]
        hits = []
        for i, v in enumerate(c):
            key = (v, c[(i + 1) % n])
            if key in cut:
                hits.append((i, cut[key]))
        if not hits:
            pure.append(c)
            continue
        for k, (i, (_, a)) in enumerate(hits):
            j, (b, _) = hits[(k + 1) % len(hits)]
            length = (j - i - 1) % n + 1
            path = [c[(i + 1 + d) % n] for d in range(length)]
            route[a], route[b] = (b, path), (a, path[::-1])
    return pure, route


def assemble(n, l, rr, f):
    lc, lp = l
    rc, rp = rr
    inv = {v: i for i, v in enumerate(f)}
    ans = lc + [[n + v for v in c] for c in rc]
    unseen = set(range(len(f)))
    while unseen:
        a = min(unseen)
        walk = []
        while a in unseen:
            b, path = lp[a]
            unseen.remove(a)
            unseen.remove(b)
            walk.extend(path)
            v, path = rp[f[b]]
            walk.extend(n + t for t in path)
            a = inv[v]
        ans.append(walk)
    return ans


def physical(paths, n):
    used, out = set(), []
    for path in paths:
        if len(path) < 2 or len(set(path)) != len(path) or used.intersection(path):
            raise ValueError("paths not disjoint")
        if min(path) < 0 or max(path) >= n:
            raise ValueError("bad vertex")
        used.update(path)
        for a, b in zip(path, path[1:]):
            out.extend((a, b))
    if not out:
        raise ValueError("no cuts")
    return out


def signature(coords):
    # Signed distances give the circular Walecki order after infinity.
    colors = {}
    for i, (a, b) in enumerate(zip(coords, coords[1:])):
        c = (a + b + 1) // 2
        def pos(v):
            d = v - c
            return 2 * d if d >= 0 else -2 * d - 1
        u, v = pos(a), pos(b)
        edge = (u, 2 * i, 2 * i + 1) if u < v else (v, 2 * i + 1, 2 * i)
        colors.setdefault(c, []).append(edge)
    pairs = []
    for hits in colors.values():
        hits.sort()
        for j, (_, _, a) in enumerate(hits):
            pairs.append((a, hits[(j + 1) % len(hits)][1]))
    return tuple(pairmap(2 * (len(coords) - 1), pairs)), len(colors)


def templates(width=7):
    d = {}
    for coords in itertools.permutations(range(width), 5):
        p, a = signature(coords)
        d.setdefault(p, (a, coords))
    return d


def patch(f, d):
    best = None
    score = 3
    for p, (a, lc) in d.items():
        q = [0] * len(f)
        for i, j in enumerate(f):
            q[j] = f[p[i]]
        hit = d.get(tuple(q))
        if hit is not None and a + hit[0] > score:
            score = a + hit[0]
            best = lc, hit[1]
    return best


def complete_perm(n, coords, real):
    mapping = dict(zip(coords, real))
    for a, b in zip(sorted(set(range(n)) - set(coords)), sorted(set(range(n)) - set(real))):
        mapping[a] = b
    return mapping


def target(n, m, l, r, f):
    ext = {(l[i], n + r[j]) for i, j in enumerate(f)}
    g = set(itertools.combinations(range(n), 2)) - {tuple(sorted((u, v))) for u, v in zip(l[::2], l[1::2])}
    h = set(itertools.combinations(range(m), 2)) - {tuple(sorted((u, v))) for u, v in zip(r[::2], r[1::2])}
    return g | {(n + u, n + v) for u, v in h} | ext


def cover(g, cycles):
    seen = set()
    for c in cycles:
        if len(c) < 3 or len(set(c)) != len(c):
            return False
        for e in cycle_edges(c):
            if e in seen:
                return False
            seen.add(e)
    return seen == g


def forest(n, m, left, right, f):
    l, r = physical(left, n), physical(right, m)
    if len(l) != len(r) or sorted(f) != list(range(len(l))) or len({(l[i], r[j]) for i, j in enumerate(f)}) != len(f):
        raise ValueError("invalid cross")
    p, q, k = partners(l, r, f)
    a, b = ordered(n, l, p), ordered(m, r, q)
    method = "single"
    if k > 2 and len(f) == 8 and len(left) == len(right) == 1 and min(n, m) >= 15:
        s = patch(f, templates())
        if s is not None:
            a, b = complete_perm(n, s[0], left[0]), complete_perm(m, s[1], right[0])
            method = "recolored"
    cy = assemble(n, split_shore(n, l, a), split_shore(m, r, b), f)
    if not cover(target(n, m, l, r, f), cy):
        raise RuntimeError("invalid witness")
    return dict(method=method, k_single=k, cycles=cy, bound_met=len(cy) <= (n + m - 1) // 2)


def route_tree(sizes, bridges, ports, pairs):
    h = len(ports) // 2
    if len(ports) != 2 * h or not sizes or min(sizes) < 2 * h:
        raise ValueError("outside bag size theorem")
    if sorted(x for i, j, _ in pairs for x in (i, j)) != list(range(2 * h)):
        raise ValueError("port coverage")
    adj = [[] for _ in sizes]
    def vertex(u):
        a, x = u
        if not 0 <= a < len(sizes) or not 0 <= x < sizes[a]:
            raise ValueError("invalid endpoint")
        return (a, x)
    for i, (p, q) in enumerate(bridges):
        a, x = vertex(p)
        b, y = vertex(q)
        adj[a].append((b, x, y, i))
        adj[b].append((a, y, x, i))
    if len(bridges) != len(sizes) - 1:
        raise ValueError("not tree")
    todo, connected = [0], {0}
    while todo:
        b = todo.pop()
        for a, _, _, _ in adj[b]:
            if a not in connected:
                connected.add(a)
                todo.append(a)
    if len(connected) != len(sizes):
        raise ValueError("not connected")
    ports = [vertex(p) for p in ports]
    seg = [[] for _ in sizes]
    occupied = set()
    itineraries = [[] for _ in pairs]
    for index, (i, j, col) in enumerate(pairs):
        (a, x), (b, y) = ports[i], ports[j]
        todo, prev = [a], {a: None}
        while todo and b not in prev:
            u = todo.pop()
            for v, l, r, k in adj[u]:
                if v not in prev:
                    prev[v] = u, l, r, k
                    todo.append(v)
        chain = []
        dest = b
        while dest != a:
            u, l, r, k = prev[dest]
            if k in occupied:
                return None
            occupied.add(k)
            chain.append((u, l, dest, r))
            dest = u
        for u, l, v, r in reversed(chain):
            seg[u].append((index, x, l, col))
            itineraries[index].append(u)
            x = r
        seg[b].append((index, x, y, col))
        itineraries[index].append(b)
    pieces = {}
    for b, entries in enumerate(seg):
        seen, endpoints, held = set(), set(), set()
        for idx, u, v, col in entries:
            touched = {(col, u), (col, v)}
            if seen.intersection(touched):
                return None
            seen.update(touched)
            endpoints.update((u, v))
        spare = (v for v in range(sizes[b]) if v not in endpoints)
        for idx, u, v, col in entries:
            key = (min(u, v), max(u, v))
            path = [u]
            if u != v:
                if key in held:
                    path.append(next(spare))
                held.add(key)
                path.append(v)
            pieces[idx, b] = [(b, w) for w in path]
    return [[w for b in visits for w in pieces[i, b]] for i, visits in enumerate(itineraries)]


def span64(cols, target_mask):
    basis = [0] * 64
    for w in cols:
        while w:
            j = w.bit_length() - 1
            if not basis[j]:
                basis[j] = w
                break
            w ^= basis[j]
    while target_mask:
        j = target_mask.bit_length() - 1
        if not basis[j]:
            return False
        target_mask ^= basis[j]
    return True


def port_matchings(adj, use_rank=True):
    # adj is a symmetric list of allowed label masks; no independent shore renaming.
    def gen(mask, prefix):
        if not mask:
            yield tuple(prefix)
            return
        if use_rank and not span64(((1 << i) | (1 << j) for i in bits(mask) for j in bits(adj[i] & mask) if j > i), mask):
            return
        i = (mask & -mask).bit_length() - 1
        for j in bits(adj[i] & mask):
            prefix.append((i, j))
            yield from gen(mask ^ (1 << i) ^ (1 << j), prefix)
            prefix.pop()
    yield from gen((1 << len(adj)) - 1, [])


def bits(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length() - 1
        mask -= b


def bag_find(sizes, bridges, ports, colors, allowed):
    n = len(ports)
    if n > 64 or len(colors) != n:
        raise ValueError("up to 64 labelled ports")
    adj = [0] * n
    for i, j in allowed:
        if not 0 <= i < j < n:
            raise ValueError("bad allowed pair")
        if colors[i] == colors[j]:
            adj[i] |= 1 << j
            adj[j] |= 1 << i
    for p in port_matchings(adj):
        pairs = [(i, j, colors[i]) for i, j in p]
        paths = route_tree(sizes, bridges, ports, pairs)
        if paths is not None:
            return dict(pairs=pairs, paths=paths)
    return None


def cap_cost(a, b, h, da, db, k):
    # Distinct terminals and two apex-capped covers; caller establishes simplicity.
    return da + db - 2 * h + k, (a + b - 1) // 2


def star_case(h):
    # All cut endpoints distinct on each side; unique outside matching.
    if h < 2:
        raise ValueError("need four ports")
    size = 2 * h
    center = size - 1
    p = [(i, i + 1) for i in range(0, size, 2)]
    q = [(0, 2), (1, 3)] + p[2:]
    def path(i, j):
        return [i, j] if center in (i, j) else [i, center, j]
    edge_set = {(i, center) for i in range(center)}
    edge_set |= {(i, size + i) for i in range(size)}
    edge_set |= {(size + i, size + j) for i, j in q}
    fixed = [path(i, j) for i, j in p]
    cy = [path(i, j) + [size + j, size + i] for i, j in q]
    return edge_set, fixed, q, cy


def graph_rows(n, edges):
    if not 1 <= n <= 64:
        raise ValueError("need 1..64 vertices")
    adj = [0] * n
    for u, v in edges:
        if not (0 <= u < n and 0 <= v < n and u != v) or (adj[u] >> v) & 1:
            raise ValueError("not simple")
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    if any(bin(w).count("1") % 2 for w in adj):
        raise ValueError("graph not even")
    return adj


def exact_graph(n, edges, budget, limit):
    # limit charges path prefixes as well as outer nodes. Only exhausted full tree says NO.
    adj = graph_rows(n, edges)
    sol = []
    left = [limit]
    class Cutoff(RuntimeError):
        pass
    def charge():
        if left[0] <= 0:
            raise Cutoff
        left[0] -= 1
    def search(room):
        charge()
        deg = [bin(s).count("1") for s in adj]
        if not max(deg):
            return True
        if max(deg) > 2 * room or sum(deg) > 2 * room * sum(v > 0 for v in deg):
            return False
        u = min(i for i, s in enumerate(adj) if s)
        v = (adj[u] & -adj[u]).bit_length() - 1
        path = [u, v]
        def grow(cur, used):
            charge()
            if len(path) >= 3 and (adj[cur] >> u) & 1:
                ee = cycle_edges(path)
                for a, b in ee:
                    adj[a] ^= 1 << b
                    adj[b] ^= 1 << a
                sol.append(path[:])
                if search(room - 1):
                    return True
                sol.pop()
                for a, b in ee:
                    adj[a] |= 1 << b
                    adj[b] |= 1 << a
            for w in bits(adj[cur] & ~used):
                path.append(w)
                if grow(w, used | (1 << w)):
                    return True
                path.pop()
            return False
        return grow(v, (1 << u) | (1 << v))
    try:
        ok = search(budget)
    except Cutoff:
        return dict(status="UNKNOWN", nodes=limit)
    except RecursionError:
        return dict(status="UNKNOWN", nodes=limit - left[0], reason="stack limit")
    return dict(status="YES" if ok else "NO", nodes=limit - left[0], cycles=sol)


def pool_data(n, edges, pool):
    graph_rows(n, edges)
    if len(pool) > 63:
        raise ValueError("max 63 candidate cycles")
    g = sorted(tuple(sorted(e)) for e in edges)
    where = {e: k for k, e in enumerate(g)}
    rows = [0] * len(g)
    cols = []
    for i, c in enumerate(pool):
        es = cycle_edges(c)
        if len(c) < 3 or len(set(c)) != len(c) or any(e not in where for e in es):
            raise ValueError("bad candidate")
        col = 0
        for e in es:
            k = where[e]
            rows[k] |= 1 << i
            col |= 1 << k
        cols.append(col)
    return g, rows, cols


def affine64(rows, pending, available):
    basis = [0] * 63
    rhs = 1 << 63
    for k in bits(pending):
        w = (rows[k] & available) | rhs
        while w & (rhs - 1):
            j = ((w & (rhs - 1)) & -w).bit_length() - 1
            if not basis[j]:
                basis[j] = w
                break
            w ^= basis[j]
        if w == rhs:
            return False
    return True


def pool_search(rows, cols, bound, limit=100000):
    clash = [0] * len(cols)
    for i, c in enumerate(cols):
        for e in bits(c):
            clash[i] |= rows[e]
    left = [limit]
    def visit(g, ok, b):
        if not g:
            return []
        if b <= 0 or left[0] <= 0:
            return None
        left[0] -= 1
        choices = min((rows[e] & ok for e in bits(g)), key=lambda w: bin(w).count("1"))
        if not choices or not affine64(rows, g, ok):
            return None
        for i in bits(choices):
            tail = visit(g ^ cols[i], ok & ~clash[i], b - 1)
            if tail is not None:
                return [i] + tail
        return None
    return visit((1 << len(rows)) - 1, (1 << len(cols)) - 1, bound)


def cadical_pool(n, edges, budget, pool, use_sat=True):
    g, rows, cols = pool_data(n, edges, pool)
    have_sat = False
    if use_sat:
        try:
            from pysat.solvers import Cadical195
            from pysat.card import CardEnc, EncType
            have_sat = True
        except ImportError:
            pass
    if not have_sat or not pool:
        idx = pool_search(rows, cols, budget)
        if idx is None:
            return dict(status="UNKNOWN", scope="candidate pool", backend="stdlib")
        cy = [pool[i] for i in idx]
        if len(cy) > budget or not cover(set(g), cy):
            raise RuntimeError("invalid pool cover")
        return dict(status="YES", cycles=cy, backend="stdlib")
    clause = []
    for mask in rows:
        rr = [i + 1 for i in bits(mask)]
        clause.append(rr)
        clause.extend([-i, -j] for i, j in itertools.combinations(rr, 2))
    if 0 <= budget < len(pool):
        clause.extend(CardEnc.atmost(lits=list(range(1, len(pool) + 1)), bound=budget, encoding=EncType.seqcounter).clauses)
    with Cadical195(bootstrap_with=clause) as s:
        if not s.solve():
            return dict(status="UNKNOWN", scope="candidate pool")
        chosen = set(s.get_model())
    cy = [c for i, c in enumerate(pool, 1) if i in chosen]
    if len(cy) > budget or not cover(set(g), cy):
        raise RuntimeError("invalid SAT cover")
    return dict(status="YES", cycles=cy, backend="Cadical195")


def make_kernel(uint64, njit, prange):
    @njit(parallel=True, nogil=True)
    def kernel(ps, qs, out, partial):
        for row in prange(ps.shape[0]):
            seen = uint64(0)
            count = 0
            mixed = False
            if partial:
                for i in range(ps.shape[1]):
                    bit = uint64(1) << uint64(i)
                    if (seen & bit) or (ps[row, i] != 255 and qs[row, i] != 255):
                        continue
                    start = 0 if ps[row, i] == 255 else 1
                    side = 1 - start
                    j = i
                    while True:
                        seen |= uint64(1) << uint64(j)
                        v = qs[row, j] if side else ps[row, j]
                        if v == 255:
                            mixed = mixed or (side != start)
                            break
                        j = int(v)
                        side = 1 - side
                count = 1 if mixed else 2
            for i in range(ps.shape[1]):
                bit = uint64(1) << uint64(i)
                if seen & bit:
                    continue
                count += 1
                j = i
                while not (seen & (uint64(1) << uint64(j))):
                    v = ps[row, j]
                    seen |= (uint64(1) << uint64(j)) | (uint64(1) << uint64(v))
                    j = qs[row, v]
            out[row] = count
    return kernel


_KERNEL = None


def numba_batch(samples, partial=False):
    global _KERNEL
    import numpy as np
    if _KERNEL is None:
        from numba import njit, prange
        _KERNEL = make_kernel(np.uint64, njit, prange)
    ps = np.array([p for p, _ in samples], dtype=np.int16).astype(np.uint8)
    qs = np.array([q for _, q in samples], dtype=np.int16).astype(np.uint8)
    out = np.zeros(len(samples), dtype=np.uint8)
    _KERNEL(ps, qs, out, partial)
    return [int(x) for x in out]


def solve(obj, cadical=False, use_numba=False):
    mode = obj["mode"]
    if mode == "forest":
        return forest(*obj["orders"], obj["left"], obj["right"], obj["cross"])
    if mode in ("components", "single_k"):
        partial = mode == "single_k"
        arr = obj["samples"]
        if len(arr) > 8192 or not arr:
            raise ValueError("batch 1..8192")
        width = len(arr[0][0])
        for p, q in arr:
            for w in (p, q):
                if len(w) != width or not 2 <= width <= 64 or any(not 0 <= v < width or w[v] != i or v == i for i, v in enumerate(w) if not (partial and v == -1)):
                    raise ValueError("bad perfect matching batch")
                if partial and (-1 not in w or width % 2):
                    raise ValueError("need at least two free ports per side")
        if use_numba:
            try:
                return numba_batch(arr, partial=partial)
            except ImportError:
                pass
        return [optimum(p, q) if partial else closed(p, q) for p, q in arr]
    if mode == "bag":
        return route_tree(obj["sizes"], obj["bridges"], obj["ports"], obj["pairs"])
    if mode == "bag_find":
        return bag_find(obj["sizes"], obj["bridges"], obj["ports"], obj["colors"], obj["allowed"])
    if mode != "graph":
        raise ValueError("unknown mode")
    n, e = obj["n"], obj["edges"]
    bound = obj.get("budget", (n - 1) // 2)
    if bound < 0:
        raise ValueError("negative budget")
    if cadical or "pool" in obj:
        return cadical_pool(n, e, bound, obj["pool"], use_sat=cadical)
    ans = exact_graph(n, e, bound, obj.get("limit", 100000))
    if ans["status"] == "YES" and not cover({tuple(sorted(x)) for x in e}, ans["cycles"]):
        raise RuntimeError("invalid graph cover")
    return ans


def smoke():
    f = [6, 7, 0, 4, 2, 3, 1, 5]
    a = forest(21, 23, [[0, 1, 2, 3, 4]], [[0, 1, 2, 3, 4]], f)
    ports = [(0, i) for i in range(10)]
    rr = route_tree([10], [], ports, [(i, i + 1, 0) for i in range(0, 10, 2)])
    e, _, _, _ = star_case(4)
    s = exact_graph(16, e, 4, 10000)
    if not a["bound_met"] or len(rr) != 5 or s["status"] != "YES" or not cover(e, s["cycles"]):
        raise RuntimeError("smoke mismatch")
    print("PASS smoke K21/K23 recolored; 10-port routing; 8-cut exact cover")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    argv = sys.argv[1:]
    if "--help" in argv or not argv:
        print("--smoke | --jsonl UTF8_FILE [--numba] [--cadical]; see companion report")
        return
    if "--smoke" in argv:
        smoke()
    if "--jsonl" in argv:
        import json
        filename = argv[argv.index("--jsonl") + 1]
        with open(filename, encoding="utf-8", errors="replace") as f:
            for line in f:
                if line.strip():
                    ans = solve(json.loads(line), "--cadical" in argv, "--numba" in argv)
                    print(json.dumps(ans, separators=(",", ":")))



if __name__ == "__main__":
    main()
