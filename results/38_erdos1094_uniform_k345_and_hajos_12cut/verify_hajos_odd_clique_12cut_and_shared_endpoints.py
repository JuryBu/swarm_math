"""Hajos twelve-port certificates. Standalone standard library, CPython 3.9."""
import ast
import hashlib
import itertools as it
import math
from pathlib import Path
import sys

U = tuple(range(12))
PARTS = ((6,), (5, 1), (4, 2), (3, 3), (4, 1, 1), (3, 2, 1), (2, 2, 2))
SIXES = ((0, 1, 2, 5, 7, 8), (0, 1, 5, 6, 7, 11))
prange = range


class CheckError(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise CheckError(msg)


# All mathematical production functions are named core_*.
def core_pm(v):
    if not v:
        yield ()
    else:
        for k in range(1, len(v)):
            for tail in core_pm(v[1:k] + v[k+1:]):
                yield ((v[0], v[k]),) + tail


def core_pack(pairs):
    code = 0
    for a, b in pairs:
        code |= (a << (4 * b)) | (b << (4 * a))
    return code


def core_ports(part):
    ports, twins = [], []
    start = 0
    for length in part:
        for j in range(length):
            if j:
                twins.append((len(ports)-1, len(ports)))
            ports.extend((start+j, start+j+1))
        start += length + 1
    return ports, twins


def core_dirs(m):
    n, result = 2*m, {}
    for c in range(m):
        walk = [n, c]
        for j in range(1, m):
            walk.extend(((c-j) % n, (c+j) % n))
        walk.append((c-m) % n)
        for j, b in enumerate(walk):
            a = walk[j-1]
            result[a, b] = c, j, 0
            result[b, a] = c, j, 1
    return result


def core_signature(ports, emb, dirs):
    groups = {}
    for j in range(0, len(ports), 2):
        c, pos, flip = dirs[emb[ports[j]], emb[ports[j+1]]]
        groups.setdefault(c, []).append((pos, j+flip, j+1-flip))
    pairs = []
    for cuts in groups.values():
        cuts.sort()
        for j, (_, a, _) in enumerate(cuts):
            pairs.append((cuts[j-1][2], a))
    return core_pack(pairs), len(groups)


def core_orbits(universe, index, twins):
    reps = list(range(len(universe)))
    for i, pairs in enumerate(universe):
        if reps[i] != i:
            continue
        ids = {i}
        for a, b in twins:
            flip = list(range(2*len(pairs)))
            flip[a], flip[b] = b, a
            ids.update(index[core_pack((flip[x], flip[y]) for x, y in universe[k])] for k in tuple(ids))
        for k in ids:
            reps[k] = i
    return reps


def core_embeddings(v, limit):
    total = math.factorial(v)
    if limit >= total:
        yield from it.permutations(range(v))
    else:
        for i in range(limit):
            rank = (3803*i) % total
            pool, perm = list(range(v)), []
            for left in range(v-1, -1, -1):
                j, rank = divmod(rank, math.factorial(left))
                perm.append(pool.pop(j))
            yield tuple(perm)


def core_common(part, universe, index, limit):
    ports, twins = core_ports(part)
    v = max(ports)+1
    reps = core_orbits(universe, index, twins)
    embeddings = list(core_embeddings(v, limit))
    cert = [len(part)+sum(part)] * len(universe)
    for m in range(v//2, v+1):
        dirs = core_dirs(m)
        best = [0] * len(universe)
        for emb in embeddings:
            code, n = core_signature(ports, emb, dirs)
            i = reps[index[code]]
            if best[i] < n:
                best[i] = n
        cert = [min(x, best[k]) for x, k in zip(cert, reps)]
    return cert


def core_k7(universe, index):
    edges = list(it.combinations(range(7), 2))
    cycles = {}
    for p in it.permutations(range(1, 7)):
        if p[0] > p[-1]:
            continue
        walk = (0,) + p
        mask = sum(1 << edges.index(tuple(sorted((u, walk[k-1])))) for k, u in enumerate(walk))
        cycles[mask] = walk
    ports, twins = core_ports((6,))
    reps = core_orbits(universe, index, twins)
    lib, hist = [0]*len(universe), [0]*4
    full = (1 << len(edges))-1
    for x in cycles:
        for y in cycles:
            if x >= y or x & y:
                continue
            z = full ^ x ^ y
            if z <= y or z not in cycles:
                continue
            dirs = {}
            for c, mask in enumerate((x, y, z)):
                walk = cycles[mask]
                for j, b in enumerate(walk):
                    a = walk[j-1]
                    dirs[a, b], dirs[b, a] = (c, j, 0), (c, j, 1)
            code, n = core_signature(ports, tuple(range(7)), dirs)
            i = reps[index[code]]
            lib[i] = max(n, lib[i])
            hist[n] += 1
    return len(cycles), hist, tuple(sum(lib[r] >= a for r in reps) for a in (1, 2, 3))


def core_blocks(universe, index, t):
    a, b = tuple(t), tuple(x for x in U if x not in t)
    left = [core_pack(p) for p in core_pm(a)]
    right = [core_pack(p) for p in core_pm(b)]
    return [[index[x | y] for y in right] for x in left]


def core_rows(blocks, libs, out):
    # Eight fixed and four remaining labels: each 8-label row has 3 completions.
    # This kernel also runs as njit(parallel=True), with prange injected by the trainer.
    for pos in prange(len(blocks)):
        for h in range(len(libs)):
            for k in range(3):
                out[pos][h][k] = 0
            for row in blocks[pos]:
                c = 0
                for j in row:
                    if libs[h][j] >= 3:
                        c += 1
                for k in range(c):
                    out[pos][h][k] += 1


def core_margin(a, b, size):
    # Columns are counts of rows with >=1, >=2 and all 3 possible completions.
    best = -size
    for i in range(3):
        x = sorted(row[i] for row in a)
        y = sorted((row[2-i] for row in b), reverse=True)
        best = max(best, max(u+v-size for u, v in zip(x, y)))
    return best


def core_actions():
    small = list(core_pm(tuple(range(6))))
    rank = {core_pack(p): i for i, p in enumerate(small)}
    return [[rank[core_pack((pi[x], pi[y]) for x, y in p)] for p in small] for pi in it.permutations(range(6))]


def core_cover(a, tables, actions):
    # A matrix of 15 row bit masks; a suffix permutation is a bit among 720.
    full = (1 << len(actions))-1
    pre = []
    for bits in a:
        gates = [0]*15
        for k, pi in enumerate(actions):
            for i, j in enumerate(pi):
                if bits & (1 << i):
                    gates[j] |= 1 << k
        pre.append(gates)
    scores = []
    for b in tables:
        C = []
        for gates in pre:
            row = []
            for bits in b:
                val = 0
                for j in range(15):
                    if bits & (1 << j):
                        val |= gates[j]
                row.append(val)
            C.append(row)
        missing = 0
        for pi in actions:
            seen = 0
            for i, j in enumerate(pi):
                seen |= C[i][j]
                if seen == full:
                    break
            missing += bin(full ^ seen).count("1")
        scores.append(missing)
    return scores


def core_bitrows(block, lib):
    return [sum(1 << j for j, k in enumerate(row) if lib[k] >= 3) for row in block]


def core_patch(sets, bad_a, bad_b, s, t):
    overlap = len(set(s) & set(t))
    return not any(len(set(sets[i]) & set(sets[j])) == overlap for i in bad_a for j in bad_b)


def core_census(p, q):
    fixed = {(2*i, 2*i+1) for i in range(p)}
    weighted = [0]*5
    w = (1 << q)*math.factorial(q)*math.factorial(12-2*q)
    for active in it.combinations(U, 2*q):
        for right in core_pm(active):
            if fixed.intersection(right):
                weighted[0] += w
                continue
            adj = [set() for _ in U]
            for edges in (fixed, right):
                for a, b in edges:
                    adj[a].add(b)
                    adj[b].add(a)
            rem, z, mixed = set(U), 0, False
            while rem:
                vertices = [rem.pop()]
                for a in vertices:
                    for b in adj[a]:
                        if b in rem:
                            rem.remove(b)
                            vertices.append(b)
                miss_l = sum(v >= 2*p for v in vertices)
                miss_r = sum(v not in active for v in vertices)
                z += int(miss_l + miss_r == 0)
                mixed |= miss_l == miss_r == 1
            weighted[z + (1 if mixed else 2)] += w
    return weighted


def test_walk():
    simple = lambda a, b: tuple(sorted((a, b)))
    fixtures = [
        (3, 3, ((0, 1, 2, 3, 5, 6, 4), 17), ((0, 1, 4, 2, 3, 6, 5), 0), 6),
        (7, 11, ((0, 1, 2, 3, 4, 5, 6), 6), ((0, 1, 4, 3, 2, 5, 6), 19), 14),
    ]
    f = tuple((5*i+1) % 12 for i in U)
    ports, twins = core_ports((6,))
    for m, r, wa, wb, count in fixtures:
        maps, all_cycles, endpoint, original = [], [], [], set()
        for n, (emb, swap), off in ((m, wa, 0), (r, wb, 2*m+1)):
            V = range(off, off+2*n+1)
            original.update(it.combinations(V, 2))
            ep = [off+emb[i] for i in ports]
            endpoint.append(ep)
            g = list(U)
            for j, (a, b) in enumerate(twins):
                if swap & (1 << j):
                    g[a], g[b] = g[b], g[a]
            knives = {}
            for k in range(0, 12, 2):
                a, b = ep[k:k+2]
                knives[a, b], knives[b, a] = (g[k], g[k+1]), (g[k+1], g[k])
                original.remove(simple(a, b))
            seg = {}
            dirs = core_dirs(n)
            for c in range(n):
                arcs = sorted((pos, a+off, b+off) for (a, b), (color, pos, rev) in dirs.items() if c == color and rev == 0)
                cuts = [i for i, (_, a, b) in enumerate(arcs) if (a, b) in knives]
                if not cuts:
                    all_cycles.append([a for _, a, _ in arcs])
                for j, i in enumerate(cuts):
                    e = arcs[i][1:]
                    h = cuts[(j+1) % len(cuts)]
                    pth = [e[1]]
                    k = (i+1) % len(arcs)
                    while k != h:
                        pth.append(arcs[k][2])
                        k = (k+1) % len(arcs)
                    pair = (knives[e][1], knives[arcs[h][1:]][0])
                    seg[pair] = pth
                    seg[pair[::-1]] = pth[::-1]
            maps.append(seg)
        cross = {(endpoint[0][i], endpoint[1][f[i]]) for i in U}
        ck(len(cross) == 12, "fixture parallel edges")
        original.update(cross)
        for (a, b), path in maps[0].items():
            if a < b:
                all_cycles.append(path + maps[1][f[b], f[a]])
        got = []
        for C in all_cycles:
            ck(len(C) >= 3 and len(set(C)) == len(C), "fixture non-simple")
            got.extend(simple(C[j-1], x) for j, x in enumerate(C))
        ck(len(all_cycles) == count and set(got) == original and len(got) == len(original), "fixture coverage")


def test_all():
    M = list(core_pm(U))
    I = {core_pack(p): j for j, p in enumerate(M)}
    ck(len(I) == len(M) == 10395, "perfect matching universe")
    libs = [core_common(part, M, I, 40320 if len(part) < 3 else 30240) for part in PARTS]
    expected = [(4558, 4116, 0), (8217, 7240, 2420), (8011, 6954, 2460), (7369, 6176, 2236),
                (6817, 5881, 1580), (6491, 5581, 1580), (6177, 5303, 1622)]
    ck([tuple(sum(x >= k for x in row) for k in (2, 3, 4)) for row in libs] == expected, "all-order windows")
    ck(core_k7(M, I) == (360, [0, 8, 248, 704], (6045, 6044, 5084)), "K7 all Hamilton decompositions")
    blocks = [core_blocks(M, I, t) for t in it.combinations(U, 8)]
    out = [[[0]*3 for _ in libs] for _ in blocks]
    core_rows(blocks, libs, out)
    margins = [core_margin([r[j] for r in out], [r[0] for r in out], 105) for j in range(1, 7)]
    ck(margins == [27, 23, 10, 5, 7, 5], "8+4 gate")
    ck(min(x[1] for x in expected[1:4])*2 > 10395, "4/4 density")
    sets = list(it.combinations(U, 6))
    mats = [core_bitrows(core_blocks(M, I, s), libs[0]) for s in sets]
    acts = core_actions()
    bad = []
    targets = {(0,1,2,3,4,5), (0,1,2,3,4,6), (5,7,8,9,10,11), (6,7,8,9,10,11)}
    for S, count in zip(SIXES, (160, 153)):
        row = mats[sets.index(S)]
        ck(sum(bin(v).count("1") for v in row) == count, "left 6-split")
        miss = core_cover(row, mats, acts)
        bad.append([i for i, v in enumerate(miss) if v != 0])
        ck(all(v in (0, 518400) for v in miss) and {sets[i] for i in bad[-1]} == targets, "all 6-splits")
    ck(core_patch(sets, bad[0], bad[1], *SIXES), "two-patch incompatibility")
    checked = [[99532800,331776000,47001600,691200,0], [105053184,336199680,37306368,442368,0],
               [127134720,265420800,81838080,4608000,0], [152417280,176947200,128286720,20889600,460800]]
    ck([core_census(*x) for x in ((3,5),(4,4),(4,5),(5,5))] == checked, "weighted single-Hamilton census")
    test_walk()


def core_comps(edges):
    groups = []
    for x, y in sorted(edges):
        bag = {x, y}
        rest = []
        for g in groups:
            if bag.intersection(g):
                bag |= g
            else:
                rest.append(g)
        groups = rest + [bag]
    return {frozenset(g) for g in groups}


def core_switch(ext, local):
    sets = [set(s) for s in local]
    count = 0
    while True:
        parts = core_comps(ext.union(*sets))
        changed = False
        for k, pairs in enumerate(sets):
            for (a, b), (c, d) in it.combinations(sorted(pairs), 2):
                if any(a in comp and c in comp for comp in parts):
                    continue
                sets[k] = (pairs-{(a, b), (c, d)}) | {tuple(sorted((a, c))), tuple(sorted((b, d)))}
                count += 1
                changed = True
                break
            if changed:
                break
        if not changed:
            return sets, count


def core_minimum(ext, bags):
    where = {v: j for j, bag in enumerate(bags) for v in bag}
    frozen, links = 0, set()
    degs = {v: 0 for v in where}
    for a, b in ext:
        degs[a] += 1
        degs[b] += 1
    for j, C in enumerate(core_comps(ext)):
        odds = [v for v in C if degs[v] % 2]
        if not odds:
            frozen += 1
        links.update((-j-1, where[v]) for v in odds)
    return frozen + len(core_comps(links))


BAGS = ((0,1,2,3),(4,5,6,7),(8,9,10,11),(12,13,14))
EXT = {(0,12),(4,12),(1,5),(2,8),(3,9)}
LOCAL = [{(0,1),(2,3)}, {(4,5)}, {(8,9)}, set()]


def test_bags():
    result, cnt = core_switch(EXT, LOCAL)
    F = EXT.union(*result)
    ck(cnt == 1 and len(core_comps(F)) == core_minimum(EXT, BAGS) == 1, "shared endpoint joining")
    fixed = ((0,2,8,9,3,1,5,4,12),(0,1,2,3),(4,6,5,7),(8,10,9,11),(14,12,13))
    target = EXT.union(*(it.combinations(bag, 2) for bag in BAGS)) - {(6,7),(10,11)}
    parts = [[tuple(sorted((p, cy[j-1]))) for j, p in enumerate(cy)] for cy in fixed]
    ck(all(len(set(c)) == len(c) >= 3 for c in fixed) and set(parts[0]) == F, "physical switch fixture")
    flat = sum(parts, [])
    ck(len(flat) == len(target) and set(flat) == target, "exact physical edges")


MUT = {
    "pm": [("range(1, len(v))","range(2, len(v))"),("yield ((v[0], v[k]),) + tail","yield tail")],
    "pack": [("4 * b","3 * b"),("code |=","code =")],
    "ports": [("start += length + 1","start += length"),("len(ports)-1","len(ports)-2")],
    "dirs": [("c, j, 0","c, j//2, 0"),("c, j, 1","c, j, 0")],
    "signature": [("cuts[j-1][2]","cuts[j][2]"),("cuts.sort()","cuts.sort(reverse=True)")],
    "orbits": [("flip[a], flip[b] = b, a","flip[a], flip[b] = a, b"),("reps[k] = i","reps[k] = min(i+1, k)")],
    "embeddings": [("yield from it.permutations(range(v))","yield from it.islice(it.permutations(range(v)), 1, None)"),("3803*i","3805*i")],
    "common": [("if best[i] < n:","if best[i] > n:"),("min(x, best[k])","max(x, best[k])")],
    "k7": [("z <= y or z not in cycles","z < 0 or z not in cycles"),("x >= y or x & y","x <= y or x & y")],
    "blocks": [("for x in left]","for x in left[1:]]"),("for y in right]","for y in right[1:]]")],
    "rows": [("libs[h][j] >= 3","libs[h][j] >= 4"),("for k in range(c):","for k in range(max(0, c-1)):")],
    "margin": [("reverse=True","reverse=False"),("max(u+v-size","min(u+v-size")],
    "actions": [("for p in small]","for p in reversed(small)]"),("for pi in it.permutations(range(6))]","for pi in it.islice(it.permutations(range(6)), 1, None)]")],
    "cover": [("gates[j] |= 1 << k","gates[j] = 1 << k"),("seen |= C[i][j]","seen |= C[0][j]")],
    "bitrows": [("lib[k] >= 3","lib[k] > 3"),("1 << j","1 << (j+1)")],
    "patch": [("== overlap","< overlap"),("set(s) & set(t)","set(s) & set(s)")],
    "census": [("weighted[0] += w","weighted[0] += 1"),("math.factorial(12-2*q)","math.factorial(11-2*q)")],
    "comps": [("bag |= g","bag |= set()"),("rest + [bag]","rest + [set([x])]")],
    "switch": [("count += 1","count += 2"),("if any(a in comp and c in comp for comp in parts):","if True:")],
    "minimum": [("frozen += 1","frozen += 2"),("return frozen + len(core_comps(links))","return frozen")],
}


def test_probe(n, op):
    V = tuple(range(6))
    small = list(core_pm(V))
    index = {core_pack(p): i for i, p in enumerate(small)}
    if n == "pm":
        ck(list(op(V)) == small, "partner census")
    elif n == "pack":
        ck(op(((0,1),(2,3))) == 8961, "packed partners")
    elif n == "ports":
        ck(op((2,1)) == ([0,1,1,2,3,4], [(1,2)]), "forest fixture")
    elif n == "dirs":
        d = op(3)
        ordered = (6,0,5,1,4,2,3)
        for j, b in enumerate(ordered):
            a = ordered[j-1]
            ck(d.get((a,b)) == (0,j,0) and d.get((b,a)) == (0,j,1), "orientation fixture")
    elif n == "signature":
        d = core_dirs(3)
        ports = [6,0,5,1,4,2]
        z, a = op(ports, tuple(range(7)), d)
        ck(a == 1 and z == core_pack(((1,2),(3,4),(5,0))), "three cuts on one cycle")
    elif n == "orbits":
        t = [(0,1),(2,3)]
        ans = op(small, index, t)
        for i, P in enumerate(small):
            codes = []
            for f in ((0,1,2,3,4,5),(1,0,2,3,4,5),(0,1,3,2,4,5),(1,0,3,2,4,5)):
                codes.append(index[core_pack((f[x],f[y]) for x,y in P)])
            ck(ans[i] == min(codes), "orbit closure")
    elif n == "embeddings":
        ck(len(list(op(4,24))) == 24 and list(op(4,2))[1] == (1,3,2,0), "lexicographic rank sample")
    elif n == "common":
        actual = op((2,1), small, index, 120)
        ck(actual == core_common((2,1), small, index, 120), "tiny common library")
    elif n == "k7":
        large = list(core_pm(U))
        ans = op(large, {core_pack(p): i for i, p in enumerate(large)})
        ck(ans == (360,[0,8,248,704],(6045,6044,5084)), "exact K7 handoff")
    elif n == "blocks":
        large = list(core_pm(U))
        ranks = {core_pack(p): i for i, p in enumerate(large)}
        rows = op(large, ranks, (0,1,2,3))
        ck(len(rows) == 3 and all(len(r) == 105 for r in rows) and len(set(sum(rows, []))) == 315, "4/8 block sizes")
    elif n == "rows":
        out = [[[7,7,7]]]
        op([[[0,1,2],[1,2,3]]], [[2,3,4,3]], out)
        ck(out == [[[2,2,1]]], "fiber counts incl. initial reset")
    elif n == "margin":
        a = [(5,4,2),(4,4,0),(2,1,0)]
        b = [(5,5,3),(8,7,3),(5,1,0)]
        ck(op(a,b,9) == 0, "bottleneck ordering")
    elif n == "actions":
        A = op()
        ck(len(A) == 720 and A[0] == list(range(15)) and len({tuple(v) for v in A}) == 720, "S6 action")
    elif n == "cover":
        A = core_actions()[:7]
        left = [0,1,2,4,8]+[0]*10
        right = [0,0,2,8,4]+[0]*10
        ct = sum(not any(left[i] & (1<<k) and right[p[i]] & (1<<s[k])
                         for i in range(15) for k in range(15)) for p in A for s in A)
        ck(op(left,[right],A) == [ct], "explicit suffix witnesses")
    elif n == "bitrows":
        ck(op([[0,1,2],[2,3,1]], [2,3,4,0]) == [6,5], "row incidence")
    elif n == "patch":
        sets = [(0,1,2),(3,4,5)]
        ck(not op(sets,[0],[1],sets[0],sets[1]) and op(sets,[0],[0],sets[0],sets[1]), "atom sizes")
    elif n == "census":
        ck(op(1,1) == [7257600,471744000,0,0,0], "single-pair fiber")
    elif n == "comps":
        ck(op({(0,1),(2,3),(1,4),(3,4),(6,7)}) == {frozenset((0,1,2,3,4)),frozenset((6,7))}, "component unions")
    elif n == "switch":
        J, count = op(EXT, LOCAL)
        ck(count == 1 and len(core_comps(EXT.union(*J))) == 1, "dynamic physical join")
    elif n == "minimum":
        ck(op(EXT,BAGS) == 1 and op({(0,4),(4,8),(0,8)},BAGS) == 1, "odd incidence and frozen cycle")
    else:
        raise CheckError("missing semantic probe")


def test_mutations():
    raw = Path(__file__).read_bytes()
    ck(not raw.startswith(b"\xef\xbb\xbf") and b"\r" not in raw and max(map(len,raw.splitlines())) <= 240, "source hygiene")
    src = raw.decode("utf-8", errors="strict")
    tree = ast.parse(src)
    nodes = list(ast.walk(tree))
    ck(not any(isinstance(t, ast.Assert) or (isinstance(t, ast.Constant) and isinstance(t.value, float)) for t in nodes), "exact integers")
    ck(not any(type(t).__name__ == "Match" or isinstance(t, ast.Attribute) and t.attr == "bit_count" for t in nodes), "portable syntax")
    ck(not any(isinstance(t, ast.BinOp) and isinstance(t.op, ast.Pow) and isinstance(t.right, ast.UnaryOp) for t in nodes), "negative powers")
    uses = {t.id for t in nodes if isinstance(t, ast.Name) and isinstance(t.ctx, ast.Load)}
    allfun = {t.name for t in tree.body if isinstance(t, ast.FunctionDef)}
    ck(all(n.startswith(("core_", "test_")) or n in ("main","ck") for n in allfun), "unclassified functions")
    prod = {t.name[5:]: ast.get_source_segment(src,t) for t in tree.body if isinstance(t,ast.FunctionDef) and t.name.startswith("core_")}
    ck(set(prod) == set(MUT) and all("core_"+n in uses for n in prod), "AST production coverage")
    count = 0
    for n, body in prod.items():
        test_probe(n, globals()["core_"+n])
        ck(len(set(a for a,b in MUT[n])) >= 2, "distinct real source anchors")
        for old, new in MUT[n]:
            ck(body.count(old) == 1 and old != new, n+" unique source anchor")
            env = dict(globals())
            env["CheckError"] = CheckError
            exec(compile(body.replace(old,new), str(Path(__file__)), "exec"),env)
            try:
                test_probe(n, env["core_"+n])
            except CheckError:
                count += 1
            else:
                raise CheckError("surviving mutant: "+n+" "+old)
    return count


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    test_all()
    test_bags()
    n = test_mutations()
    print("Hajos twelve-port PASS; 10395 matchings; seven all-order libraries; two 6|6 covers, six 8|4 margins")
    print("K7 all-factor ceiling 5084; physical edge fixtures PASS; shared-port switch PASS; semantic disk mutations:", n)


if __name__ == "__main__":
    main()
