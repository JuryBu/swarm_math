"""Rebuild three balanced triangulations and audit their residues; no network or inputs."""
import itertools
import math
import sys
from collections import Counter, defaultdict


def need(ok, label):
    if not ok:
        raise ValueError(label)


def subs(f):
    for size in range(1, len(f) + 1):
        yield from itertools.combinations(f, size)


def closure(facets):
    return {face for f in facets for face in subs(f)}


def combinations_by_color(sides):
    return set(itertools.product(*sides))


def build(n, mode):
    # Vertex = 4 * color + letter: x=0, y=1, z=2, u=3.
    x, y, z, u = [tuple(4 * i + j for i in range(n)) for j in range(4)]
    h = x[:-1] + (u[-1],) if mode == "Xprime" else x
    if mode == "B":
        first = combinations_by_color(zip(x, y))
    else:
        loop = (u[-2], u[-1], x[-2], x[-1], y[-2], y[-1])
        edges = [tuple(sorted((p, loop[(i + 1) % 6]))) for i, p in enumerate(loop)]
        first = {f + edge for f in itertools.product(*zip(x[:-2], y[:-2])) for edge in edges}
    blocks = (first, combinations_by_color(zip(y, z)), combinations_by_color(zip(z, h)))
    seams = (y, z, h)
    parts = []
    for i, block in enumerate(blocks):
        cuts = (seams[i - 1], seams[i])
        need(all(f in block for f in cuts), "seam is not a facet")
        need(not set(cuts[0]).intersection(cuts[1]), "seams meet")
        parts.append(block.difference(cuts))
    cls = [closure(part) for part in parts]
    for i, seam in enumerate(seams):
        expected = set(subs(seam)) - {seam}
        need(cls[i].intersection(cls[(i + 1) % 3]) == expected, "bad face collision at seam")
    allfacets = sorted(set.union(*parts))
    need(len(allfacets) == sum(map(len, parts)), "duplicate top simplex")
    # Each full block is a join of zero-spheres (or a polygon and zero-spheres).
    # For every vertex certify its link is a source PL sphere or a sum of two such spheres.
    for v in {v for f in allfacets for v in f}:
        raw = [{tuple(w for w in f if w != v) for f in b if v in f} for b in blocks]
        cut = [tuple(w for w in f if w != v) for f in seams if v in f]
        active = [r for r in raw if r]
        need(len(active) == len(cut) + 1 and len(cut) <= 1, "vertex link blocks")
        actual = {tuple(w for w in f if w != v) for f in allfacets if v in f}
        if cut:
            need(all(cut[0] in r for r in active), "link seam")
            pieces = [r - set(cut) for r in active]
            need(closure(pieces[0]) & closure(pieces[1]) == set(subs(cut[0])) - set(cut), "link overlap")
        need(actual == set.union(*active) - set(cut), "wrong vertex star")
    if mode == "B":
        words = {tuple(v % 4 for v in f) for f in allfacets}
        need(words == {w for w in itertools.product(range(3), repeat=n) if len(set(w)) == 2}, "word model")
    return allfacets


def read_dual(n, fs):
    ridges = defaultdict(list)
    containing = defaultdict(list)
    for k, f in enumerate(fs):
        need(tuple(v >> 2 for v in f) == tuple(range(n)), "unbalanced or degenerate simplex")
        for i in range(n):
            ridges[f[:i] + f[i + 1:]].append((k, i))
        for face in subs(f):
            containing[face].append(k)
    nb = [[None] * n for _ in fs]
    for ridge, entries in ridges.items():
        need(len(entries) == 2, "ridge incidence")
        (k, i), (l, j) = entries
        need(i == j and k != l, "ridge fold")
        nb[k][i], nb[l][i] = l, k
    need(all(len(set(row)) == n and None not in row for row in nb), "multiple dual edges")
    for i in range(n):
        need(all(nb[nb[k][i]][i] == k and nb[k][i] != k for k in range(len(fs))), "not a matching")
    return nb, containing


def component(start, nb, colors):
    todo, seen = [start], {start}
    while todo:
        q = todo.pop()
        for i in colors:
            other = nb[q][i]
            if other not in seen:
                todo.append(other)
                seen.add(other)
    return seen


def topology(n, fs, nb, containing):
    need(len(component(0, nb, range(n))) == len(fs), "disconnected manifold")
    for face, owners in containing.items():
        if len(face) >= n - 1:
            continue
        missing = set(range(n)) - {v >> 2 for v in face}
        comp = component(owners[0], nb, missing)
        need(comp == set(owners), "link not strongly connected")
    # Sorted colors give the oriented facet bases. At color i the two incidence
    # coefficients are both (-1)^i, hence coherent signs must be opposite.
    signs, todo, orient = {0: 1}, [0], True
    while todo:
        q = todo.pop()
        for other in nb[q]:
            if other not in signs:
                signs[other] = -signs[q]
                todo.append(other)
            elif signs[q] == signs[other]:
                orient = False
    return orient


def residues(n, fs, nb, faces):
    result = {}
    for i, j in itertools.combinations(range(n), 2):
        common = {face for face in faces if len(face) == n - 2 and all(v >> 2 not in (i, j) for v in face)}
        unseen, labels = set(range(len(fs))), set()
        while unseen:
            start = next(iter(unseen))
            cycle = component(start, nb, (i, j))
            need(len(cycle) >= 4 and len(cycle) % 2 == 0 and cycle <= unseen, "bad ring")
            label = tuple(v for v in fs[start] if v >> 2 not in (i, j))
            need(all(tuple(v for v in fs[k] if v >> 2 not in (i, j)) == label for k in cycle), "residue")
            need(label not in labels, "split link")
            labels.add(label)
            unseen -= cycle
        need(labels == common, "face vs dual residue")
        result[i, j] = len(labels)
    return result

def audit(n, mode):
    fs = build(n, mode)
    nb, faces = read_dual(n, fs)
    orient = topology(n, fs, nb, faces)
    r = residues(n, fs, nb, faces)
    v, e, p = sum(len(f) == 1 for f in faces), sum(len(f) == 2 for f in faces), len(fs)
    mod = int(mode != "B")
    exp_orient = (n % 2 == 1) != (mode == "Xprime")
    need(orient == exp_orient and p % 2 == 0, "orientation or facet parity")
    need(v == 3 * n + 2 * mod, "vertex count")
    need(e == 9 * math.comb(n, 2) + mod * (4 * (n - 2) + 2), "edge count")
    need(p == 3 * ((1 << n) - 2) + mod * (1 << (n - 1)), "facet count")
    a, b = n - 2, n - 1
    R = 3 * ((1 << (n - 2)) - 1)
    for pair, value in r.items():
        need(value == R + mod * int(pair != (a, b)) * (1 << (n - 3)), "residue count")
        need(4 * value <= p, "ring bound")
    need(n * p >= ((1 << n) - 2) * v, "eq2")
    T = 4 + 3 * (n - 4) * (1 << (n - 3))
    levels = Counter()
    for tail in itertools.permutations(range(1, n)):
        if tail[0] > tail[-1]:
            continue
        order = (0,) + tail
        pairs = [tuple(sorted((order[k - 1], order[k]))) for k in range(n)]
        zfaces = sum(r[t] for t in pairs)
        # Euler from the cell counts vs the mathematical formula for 4*rho.
        chi = p - n * p // 2 + zfaces
        g4 = 4 - 2 * chi
        need(g4 == 4 + (n - 2) * p - 2 * zfaces and 2 * g4 >= 8 + (n - 4) * p, "eq1")
        expected = T + mod * (n - 4 + int((a, b) in pairs)) * (1 << (n - 4))
        need(g4 == 4 * expected, "eq4")
        levels[g4 // 4] += 1
    need(sum(levels.values()) == math.factorial(n - 1) // 2, "orders")
    if n >= 6:
        need(8 * n + (n - 4) * ((1 << n) - 2) * (3 * n + 2) > 8 * n * T, "eq3")
    if n == 6 and mod:
        need(v == 20 and p == 218 and min(levels) == 60, "five-manifold witness")
        need(6 * 206 < 62 * 20 <= 6 * 208 and 8 + (n - 4) * 208 == 8 * 53, "lower endpoint")
    rr = ",".join("%s:%s" % kv for kv in sorted(Counter(r.values()).items()))
    gg = ",".join("%s:%s" % kv for kv in sorted(levels.items()))
    print("%d %-6s %d %d %d %s %s %s" % (n, mode, v, e, p, "O" if orient else "N", rr, gg))


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    print("n model v e p orient residues(value:pairs) rho(value:dihedral_orders)")
    for n in range(4, 9):
        for mode in ("B", "X", "Xprime"):
            audit(n, mode)
    print("PASS 15 triangulations")


if __name__ == "__main__":
    main()
