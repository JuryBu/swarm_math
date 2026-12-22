"""Hajos five-deletion interfaces. No optional import on the standard-library route."""
import argparse
import itertools
import json
import math
import sys

PARTS = ((5,), (4, 1), (3, 2), (3, 1, 1), (2, 2, 1), (2, 1, 1, 1), (1, 1, 1, 1, 1))
N = 10


def forest(shape):
    twins, ports, start = [], [], 0
    for length in shape:
        for j in range(length):
            ports.extend((start + j, start + j + 1))
            if j:
                twins.append((len(ports) - 3, len(ports) - 2))
        start += length + 1
    return tuple(twins), tuple(ports)


def partial(n, q):
    if not q:
        yield ()
        return
    if n > 2 * q:
        yield from partial(n - 1, q)
    for u in range(n - 1):
        for sub in partial(n - 2, q - 1):
            yield tuple((a + (a >= u), b + (b >= u)) for a, b in sub) + ((u, n - 1),)


def signature_kind(F, G):
    # Result 0 means duplicate physical cross edge. Endpoints ascending in each pair.
    if set(F) & set(G):
        return 0
    uf = list(range(N))

    def root(j):
        while uf[j] != j:
            j = uf[j]
        return j

    for x, y in F + G:
        uf[root(x)] = root(y)
    free = set(range(N))
    A = {root(i) for i in free.difference(*F)}
    B = {root(i) for i in free.difference(*G)}
    z = len({root(i) for i in free} - A - B)
    return z + (1 if A & B else 2)


def class_row(p, q):
    F = tuple((2 * i, 2 * i + 1) for i in range(p))
    w = (1 << q) * math.factorial(q) * math.factorial(N - 2 * q)
    row = [0] * 4
    for G in partial(N, q):
        k = signature_kind(F, G)
        if k in range(4):
            row[k] += w
    return tuple(row)


def walecki(m):
    n = 2 * m
    return [(n,) + tuple((c + (i // 2 if i % 2 == 0 else -(i + 1) // 2)) % n for i in range(n)) for c in range(m)]


def dirtable(m):
    D = {}
    for c, row in enumerate(walecki(m)):
        for j, v in enumerate(row):
            u = row[j - 1]
            D[u, v] = (c, j, 0)
            D[v, u] = (c, j, 1)
    return D


def port_signature(ports, emb, D):
    by = {}
    for i in range(0, N, 2):
        u, v = emb[ports[i]], emb[ports[i + 1]]
        if D is not None:
            c, pos, rev = D[u, v]
        else:
            c = (u + v + 1) // 2
            a = 2 * (u - c) if u >= c else 2 * (c - u) - 1
            b = 2 * (v - c) if v >= c else 2 * (c - v) - 1
            pos, rev = min(a, b), int(a > b)
        by.setdefault(c, []).append((pos, i + rev, i + 1 - rev))
    pairs = []
    for cuts in by.values():
        cuts.sort()
        for j, (_, start, _) in enumerate(cuts):
            pairs.append(tuple(sorted((cuts[j - 1][2], start))))
    return tuple(sorted(pairs)), len(by)


def move(pairs, f):
    return tuple(sorted(tuple(sorted((f[a], f[b]))) for a, b in pairs))


def flips(twins):
    for mask in range(1 << len(twins)):
        f = list(range(N))
        for i, (a, b) in enumerate(twins):
            if mask & (1 << i):
                f[a], f[b] = b, a
        yield tuple(f)


def library(shape, m):
    F, E = forest(shape)
    D = None if m >= 7 else dirtable(m)
    raw, lib = {}, {}
    for emb in itertools.permutations(range(7), max(E) + 1):
        P, a = port_signature(E, emb, D)
        raw.setdefault(P, (a, emb))
    for P, (a, emb) in raw.items():
        for u in flips(F):
            Q = move(P, u)
            if Q not in lib or a > lib[Q][0]:
                lib[Q] = (a, emb, u)
    return lib


def common(libs, floor):
    return set.intersection(*[{P for P, w in L.items() if w[0] >= floor} for L in libs])


def maps(G, R):
    free = sorted(set(range(N)).difference(*G))
    end = sorted(set(range(N)).difference(*R))
    for order in itertools.permutations(R):
        for mask in range(1 << len(G)):
            f = [0] * N
            for j, (x, y) in enumerate(G):
                a, b = order[j]
                if mask & (1 << j):
                    a, b = b, a
                f[x], f[y] = a, b
            for perm in itertools.permutations(end):
                for x, y in zip(free, perm):
                    f[x] = y
                yield tuple(f)


def representatives(lp, rp):
    F, E = forest(lp)
    R, V = forest(rp)
    seen = {}
    for G in partial(N, len(R)):
        if signature_kind(F, G) < 3:
            continue
        for f in maps(G, R):
            key = tuple(sorted((a, V[b]) for a, b in zip(E, f)))
            seen.setdefault(key, f)
    return seen


def physical_paths(m, E, witness):
    _, emb, swap = witness
    cuts = {}
    for i in range(0, N, 2):
        u, v = emb[E[i]], emb[E[i + 1]]
        cuts[u, v] = (swap[i], swap[i + 1])
        cuts[v, u] = (swap[i + 1], swap[i])
    paths, intact = {}, []
    for row in walecki(m):
        length = len(row)
        tags = []
        for j, v in enumerate(row):
            edge = row[j - 1], v
            if edge in cuts:
                tags.append((j, cuts[edge]))
        if not tags:
            intact.append(row)
            continue
        for j, (t, (_, a)) in enumerate(tags):
            stop, (b, _) = tags[(j + 1) % len(tags)]
            steps = (stop - t - 1) % length
            seq = tuple(row[(t + i) % length] for i in range(steps + 1))
            paths[a, b] = seq
            paths[b, a] = seq[::-1]
    return paths, intact


def rebuild(lp, rp, f, l, r, P, wl, wr):
    _, E = forest(lp)
    _, V = forest(rp)
    A, left = physical_paths(l, E, wl)
    B, right = physical_paths(r, V, wr)
    off = 2 * l + 1
    result = list(left) + [tuple(x + off for x in row) for row in right]
    for a, b in P:
        edge = (f[b], f[a])
        if (a, b) not in A or edge not in B:
            return ()
        result.append(A[a, b] + tuple(x + off for x in B[edge]))
    return tuple(result)


def factors(s, missing):
    # Missing is any perfect matching on a 2s-clique; labels may be arbitrary.
    n = 2 * s - 1
    label = [None] * (n + 1)
    label[n], label[0] = missing[0]
    for i, (a, b) in enumerate(missing[1:], 1):
        label[i], label[n - i] = a, b
    out = []
    for c in range(1, n, 2):
        path = [n]
        x = n
        for j in range(n):
            t = c + j % 2
            x = t if x == n else (n if x == t else (2 * t - x) % n)
            path.append(x)
        out.append(tuple(label[i] for i in path))
    return tuple(out)


def bouquet(sizes, skeleton):
    # Valid connected loopless Eulerian multigraph on >=2 bags; port slots in incident-edge order.
    k = len(sizes)
    rows = [[] for _ in sizes]
    order = [2 * s for s in sizes]
    base = list(itertools.accumulate([0] + order))
    ends = []
    for eid, (a, b) in enumerate(skeleton):
        if a == b or min(a, b) < 0 or max(a, b) >= k:
            raise ValueError("invalid external edge")
        u, v = base[a] + len(rows[a]), base[b] + len(rows[b])
        rows[a].append((eid, b, u, v))
        rows[b].append((eid, a, v, u))
        ends.append((a, b))
    if k < 2 or any(not row or len(row) % 2 or len(row) > order[j] for j, row in enumerate(rows)):
        raise ValueError("disconnected, odd or over capacity")
    used, reverse, stack = set(), [], [(0, None)]
    cursor = [0] * k
    while stack:
        v, item = stack[-1]
        while cursor[v] < len(rows[v]) and rows[v][cursor[v]][0] in used:
            cursor[v] += 1
        if cursor[v] == len(rows[v]):
            stack.pop()
            if item is not None:
                reverse.append(item)
        else:
            eid, w, x, y = rows[v][cursor[v]]
            used.add(eid)
            stack.append((w, (v, w, x, y)))
    if len(used) != len(ends):
        raise ValueError("disconnected quotient")
    tour = reverse[::-1]
    outer = tuple(z for _, _, x, y in tour for z in (x, y))
    missing = [[] for _ in sizes]
    for j, (v, _, x, _) in enumerate(tour):
        missing[v].append((tour[j - 1][3], x))
    cycles = [outer]
    for j, s in enumerate(sizes):
        leftovers = list(range(base[j] + len(rows[j]), base[j + 1]))
        missing[j].extend(zip(leftovers[::2], leftovers[1::2]))
        cycles.extend(factors(s, missing[j]))
    return cycles


def hub_budget(a, b, residual_edges, girth):
    if girth < 3 or min(a, b) < 1 or residual_edges < 0:
        raise ValueError("invalid counts")
    return b // 2 + residual_edges // girth <= (a + b - 1) // 2


def partner(P):
    t = [0] * N
    for a, b in P:
        t[a], t[b] = b, a
    return tuple(t)


def inverse(f):
    inv = [0] * N
    for j, x in enumerate(f):
        inv[x] = j
    return tuple(inv)


def transport_rank(f, inv, adj, pop, low, coeff):
    mask, val = 1023, 0
    for step in range(5):
        x = int(low[mask])
        y = int(f[int(adj[int(inv[x])])])
        rest = mask ^ (1 << x)
        val += int(pop[rest & ((1 << y) - 1)]) * int(coeff[step])
        mask = rest ^ (1 << y)
    return val


def tables():
    return [bin(i).count("1") for i in range(1024)], [(i & -i).bit_length() - 1 for i in range(1024)], [105, 15, 3, 1, 1]


def bits(indices):
    out = [0] * 32
    for v in indices:
        out[v // 30] |= 1 << (v % 30)
    return out


NATIVE = {}


def count_stream(perms, left, right, backend):
    pop, low, coeff = tables()
    left = [partner(P) for P in left]
    if backend == "numba":
        import numpy as np
        from numba import njit, prange
        if "kernel" not in NATIVE:
            rank = njit(inline="always")(transport_rank)

            @njit(nogil=True, parallel=True)
            def kernel(fs, iv, pool, pp, ll, cc, words, dest):
                for i in prange(fs.shape[0]):
                    hits = 0
                    for j in range(pool.shape[0]):
                        k = rank(fs[i], iv[i], pool[j], pp, ll, cc)
                        hits += (words[k // 30] >> (k % 30)) & 1
                    dest[i] = hits
            NATIVE["kernel"] = kernel
        kernel = NATIVE["kernel"]

        fixed = (np.array(left, dtype=np.uint8), np.array(pop, dtype=np.uint8), np.array(low, dtype=np.int16),
                 np.array(coeff, dtype=np.int16), np.array(right, dtype=np.int32))
        for block in blocks(perms, 1024):
            fs = np.asarray(block, dtype=np.uint8)
            iv = np.asarray([inverse(f) for f in block], dtype=np.uint8)
            dest = np.empty(len(block), dtype=np.uint16)
            kernel(fs, iv, *fixed, dest)
            yield from map(int, dest)
    else:
        for f in perms:
            iv = inverse(f)
            ids = (transport_rank(f, iv, p, pop, low, coeff) for p in left)
            yield sum((right[k // 30] >> (k % 30)) & 1 for k in ids)


def blocks(it, size):
    it = iter(it)
    while True:
        blk = list(itertools.islice(it, size))
        if not blk:
            return
        yield blk


def sat_choice(row, right):
    # SAT only chooses one finite library witness; not a general graph decision procedure.
    from pysat.solvers import Cadical195
    with Cadical195() as solver:
        solver.add_clause(list(range(1, len(row) + 1)))
        for i, j in enumerate(row, 1):
            if not ((right[j // 30] >> (j % 30)) & 1):
                solver.add_clause([-i])
        if not solver.solve():
            return None
        return next(x - 1 for x in solver.get_model() if x > 0)


def census(backend, cadical):
    identity = tuple(range(N))
    config = tables()
    ids = {tuple(sorted(p)): transport_rank(identity, identity, partner(p), *config) for p in partial(N, 5)}
    libs = [[library(p, m) for m in range(3, 8)] for p in PARTS[:3]]
    left = sorted(common(libs[0], 3))
    for p, group in zip(PARTS[:3], libs):
        fset = representatives(PARTS[0], p)
        right = bits(ids[q] for q in common(group, 3))
        vals = list(count_stream(fset.values(), left, right, backend))
        ans = {"right": p, "physical_bad": len(vals), "minimum": min(vals), "maximum": max(vals)}
        if cadical:
            f = next(iter(fset.values()))
            sample = [ids[move(P, f)] for P in left]
            ans["sat_first_sample_witness_index"] = sat_choice(sample, right)
        print(json.dumps(ans, sort_keys=True))


def hard_patch(shape, l, r, f):
    if shape not in PARTS[:3] or min(l, r) < 3 or sorted(f) != list(range(N)):
        raise ValueError("expected P6 on left, one of three bad forest types on right, valid m,r>=3 and permutation")
    F, E = forest((5,))
    R, V = forest(shape)
    if len({(E[i], V[f[i]]) for i in range(N)}) < N:
        raise ValueError("parallel cross edges are not simple")
    if signature_kind(F, move(R, inverse(f))) < 3:
        raise ValueError("instance is not a single-Hamilton obstruction; use baseline theorem")
    L, T = library((5,), min(l, 7)), library(shape, min(r, 7))
    for P, w in L.items():
        Q = move(P, f)
        if w[0] >= 3 and Q in T and T[Q][0] >= 3:
            v = T[Q]
            return {"cycles": rebuild((5,), shape, f, l, r, P, w, v), "left_embedding": w[1], "right_embedding": v[1],
                    "left_twins": w[2], "right_twins": v[2], "cut_colors": [w[0], v[0]], "matching": P}
    raise RuntimeError("catalogue invariant failed")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--smoke", action="store_true")
    cli.add_argument("--numba", action="store_true", help="requires NumPy + Numba")
    cli.add_argument("--cadical", action="store_true", help="requires python-sat with Cadical195")
    cli.add_argument("--patch", metavar="JSON", help="hard instance [right edge lengths, left m, right r, cross permutation]; left is P6")
    cli.add_argument("--bags", metavar="JSON", help="Eulerian blow-up [list of half-orders, list of external bag-index pairs]")
    args = cli.parse_args()
    if args.patch:
        shape, l, r, f = json.loads(args.patch)
        print(json.dumps(hard_patch(tuple(shape), l, r, tuple(f)), sort_keys=True))
    elif args.bags:
        sizes, edges = json.loads(args.bags)
        print(json.dumps({"cycles": bouquet(sizes, edges)}))
    elif args.smoke:
        ident = tuple(range(N))
        pool = [tuple(sorted(p)) for p in partial(N, 5)]
        result = list(count_stream([ident, ident[::-1]], pool, bits([63, 944]), "numba" if args.numba else "stdlib"))
        if result != [2, 2] or (args.cadical and sat_choice([0, 63, 64, 944], bits([63, 944])) not in (1, 3)):
            raise RuntimeError("smoke mismatch")
        print("smoke OK: packed matching IDs 0..944, cross-word audit")
    else:
        census("numba" if args.numba else "stdlib", args.cadical)


if __name__ == "__main__":
    main()
