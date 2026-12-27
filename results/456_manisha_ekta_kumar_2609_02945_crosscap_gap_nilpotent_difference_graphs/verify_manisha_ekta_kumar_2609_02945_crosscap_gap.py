"""Integer certificates and independent Cayley-table tests. Use --mutations for destructive-copy tests."""
import ast
import os
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))


def require(ok, info):
    if not ok:
        raise ValueError(info)


import itertools
from collections import Counter
from itertools import combinations, product


def table(elements, mul):
    index = {a: i for i, a in enumerate(elements)}
    return [[index[mul(a, b)] for b in elements] for a in elements]


def cyclic(n):
    return [[(a + b) % n for b in range(n)] for a in range(n)]


def direct(*tabs):
    elements = list(product(*(range(len(t)) for t in tabs)))
    return table(elements, lambda a, b: tuple(t[x][y] for t, x, y in zip(tabs, a, b)))


def ab(*orders):
    return direct(*(cyclic(n) for n in orders))


def extension(n, m, act, carry):
    def mul(x, y):
        a, b = x
        c, d = y
        return (a + pow(act, b, n) * c + carry * ((b + d) // m)) % n, (b + d) % m
    return table(list(product(range(n), range(m))), mul)


def heisenberg():
    def mul(x, y):
        a, b, c = x
        d, e, f = y
        return (a + d) % 3, (b + e) % 3, (c + f + a * e) % 3
    return table(list(product(range(3), repeat=3)), mul)


def diagram(t):
    n = len(t)
    H = []
    for x in range(n):
        z = 0
        h = {0}
        for _ in range(n):
            z = t[z][x]
            if z == 0:
                break
            require(z not in h, "bad power cycle")
            h.add(z)
        else:
            raise ValueError("power cycle not closed")
        H.append(h)
    adj = {v: set() for v in range(n)}
    for a, b in combinations(range(n), 2):
        if len(H[a] & H[b]) > 1 and a not in H[b] and b not in H[a]:
            adj[a].add(b)
            adj[b].add(a)
    return {i: row for i, row in adj.items() if row}, H


def models():
    return {
        "C2xC3xC3": ab(2, 3, 3), "C2xC2xC3": ab(2, 2, 3), "C4xC3": ab(4, 3),
        "D8xC3": direct(extension(4, 2, 3, 0), cyclic(3)),
        "Q8xC3": direct(extension(4, 2, 3, 2), cyclic(3)),
        "C8xC3": ab(8, 3), "C4xC2xC3": ab(4, 2, 3), "C2^3xC3": ab(2, 2, 2, 3),
        "C2xC9": ab(2, 9), "C3^3": ab(3, 3, 3), "C3xC9": ab(3, 9),
        "M27": extension(9, 3, 4, 0), "Heis3": heisenberg(), "C2xC5": ab(2, 5),
        "C4xC5": ab(4, 5), "C2^2xC5": ab(2, 2, 5), "C3xC5": ab(3, 5),
        "C2xC3xC5": ab(2, 3, 5), "C4xC9": ab(4, 9), "C2^2xC3^2": ab(2, 2, 3, 3),
        "C2xC27": ab(2, 27), "C2xC25": ab(2, 25), "C9xC5": ab(9, 5),
    }


# Model: reduced vertex count, edge count, named multipartite graph or a certified biclique.
FIX = {
    "C2xC3xC3": (8, 24, (2, 2, 2, 2)), "C2xC2xC3": (6, 12, (2, 2, 2)),
    "C4xC3": (4, 4, (2, 2)), "D8xC3": (16, 76, "4:8"),
    "Q8xC3": (20, 120, "6:12"), "C8xC3": (12, 28, "4:6"),
    "C4xC2xC3": (18, 88, "4:6"), "C2^3xC3": (14, 84, (2,) * 7),
    "C2xC9": (8, 12, (2, 6)), "C3^3": (0, 0, ()), "C3xC9": (18, 108, (6, 6, 6)),
    "M27": (18, 108, (6, 6, 6)), "Heis3": (0, 0, ()), "C2xC5": (0, 0, ()),
    "C4xC5": (6, 8, (2, 4)), "C2^2xC5": (12, 48, (4, 4, 4)), "C3xC5": (0, 0, ()),
    "C2xC3xC5": (14, 56, (2, 4, 8)), "C4xC9": (20, 76, "4:6"),
    "C2^2xC3^2": (24, 120, "4:4"), "C2xC27": (32, 156, "6:18"),
    "C2xC25": (24, 80, (4, 20)), "C9xC5": (14, 48, (6, 8)),
}


def biclique(a, m, n):
    for left in combinations(a, m):
        common = set.intersection(*(a[x] for x in left))
        if len(common) >= n:
            right = sorted(common)[:n]
            require(set(left).isdisjoint(right), "overlap")
            require(all(v in a[u] for u in left for v in right), "false biclique")
            return True
    return False


def check_models():
    tabs = models()
    require(tabs.keys() == FIX.keys(), "missing model")
    nonabelian = {"M27", "Heis3", "Q8xC3", "D8xC3"}
    for name, t in tabs.items():
        n = len(t)
        expected_v, expected_e, fixture = FIX[name]
        members = set(range(n))
        require(t[0] == list(range(n)) and all(t[v][0] == v for v in members), "identity")
        require(all(set(row) == members for row in t), "Latin multiplication")
        require(all(t[t[i][j]][k] == t[i][t[j][k]] for i, j, k in product(range(n), repeat=3)), "associative")
        comm = all(t[i][j] == t[j][i] for i, j in combinations(range(n), 2))
        require(comm == (name not in nonabelian), "commutativity")
        a, h = diagram(t)
        for i, j in combinations(range(n), 2):
            actual = j in a.get(i, ())
            other = bool((h[i] & h[j]) - {0}) and not (h[i] <= h[j] or h[j] <= h[i])
            require(actual == other, "power-set comparison")
        require(len(a) == expected_v and sum(map(len, a.values())) == 2 * expected_e, name)
        require(0 not in a and all(a.values()), "non-reduction")
        if isinstance(fixture, tuple):
            parts = {}
            for x, adj in a.items():
                parts.setdefault(frozenset(adj), set()).add(x)
            require(sorted(map(len, parts.values())) == list(fixture), "wrong parts")
            require(all(adj == set(a) - part for adj, part in parts.items()), "wrong multipartite edge")
        else:
            m, k = map(int, fixture.split(":"))
            require(biclique(a, m, k), "missing obstruction: " + name)
        if name == "C2xC3xC3":
            ordered = [10, 11, 12, 15, 13, 17, 14, 16]
            require(set(ordered) == set(a), "group labels")
            for i, j in combinations(range(8), 2):
                require((ordered[j] in a[ordered[i]]) == (i // 2 != j // 2), "cross-polytope graph")
        if name == "C2^2xC3^2":
            require(all(len(z) == 10 for z in a.values()) and expected_e > 3 * expected_v, "density")


R = [tuple(map(int, s)) for s in ("256437", "263475", "074615", "041657",
                                   "062713", "021736", "053124", "035142")]
POS = "025 027 034 037 046 056 125 126 134 136 147 157 246 247 356 357".split()
NEG = "025027 034 037 046 056 125 126 134 136 147 157 246 247 356 357".split()


def edge(a, b):
    return tuple(sorted((a, b)))


def canonical(w):
    return min(t[k:] + t[:k] for t in (w, w[::-1]) for k in range(len(w)))


def certify(negative, facewords, chi, orientable):
    edges = {e for e in combinations(range(8), 2) if e[0] // 2 != e[1] // 2}
    signs = {e: (-1 if e in negative else 1) for e in edges}
    require(len(edges) == 24 and negative <= edges, "signed domain")
    for a, row in enumerate(R):
        require(len(row) == len(set(row)) == 6, "rotation repeats")
        require(set(row) == {b for b in range(8) if edge(a, b) in edges}, "rotation neighborhood")
    col = {0: 1}
    todo = [0]
    consistent = True
    while todo:
        a = todo.pop()
        for b in R[a]:
            val = col[a] * signs[edge(a, b)]
            if b not in col:
                col[b] = val
                todo.append(b)
            elif col[b] != val:
                consistent = False
    require(len(col) == 8 and consistent == orientable, "orientability")
    flags = {(a, b, d) for a in range(8) for b in R[a] for d in (1, -1)}
    found = []
    uses = Counter()
    while flags:
        start = min(flags)
        flag = start
        orbit = []
        while flag in flags:
            flags.remove(flag)
            orbit.append(flag)
            a, b, d = flag
            nd = d * signs[edge(a, b)]
            c = R[b][(R[b].index(a) + nd) % len(R[b])]
            flag = (b, c, nd)
        require(flag == start, "noncyclic flag orbit")
        opposite = {(b, a, -d * signs[edge(a, b)]) for a, b, d in orbit}
        require(len(opposite) == len(orbit) and opposite <= flags, "reverse boundary collision")
        flags -= opposite
        uses.update(edge(a, b) for a, b, _ in orbit)
        found.append(canonical("".join(str(a) for a, _, _ in orbit)))
    require(sorted(found) == sorted(facewords), "face words")
    require(uses == Counter({e: 2 for e in edges}), "edge sides")
    require(8 - len(edges) + len(found) == chi, "Euler characteristic")


def connected_link(tri, v):
    pairs = [set(t) - {v} for t in tri if v in t]
    if len(pairs) != 6:
        return False
    seen = {min(pairs[0])}
    for _ in range(6):
        for pair in pairs:
            if seen & pair:
                seen |= pair
    return len(seen) == 6 and all(sum(x in p for p in pairs) == 2 for x in seen)


def face_orientable(tri):
    incidences = {}
    for j, (a, b, c) in enumerate(tri):
        for u, v in ((a, b), (b, c), (c, a)):
            incidences.setdefault(edge(u, v), []).append((j, 1 if u < v else -1))
    dual = {j: [] for j in range(len(tri))}
    for pair in incidences.values():
        require(len(pair) == 2, "wrong face degree")
        (j, d), (k, e) = pair
        dual[j].append((k, -d * e))
        dual[k].append((j, -d * e))
    sign = {0: 1}
    todo = [0]
    while todo:
        j = todo.pop()
        for k, s in dual[j]:
            val = s * sign[j]
            if k not in sign:
                sign[k] = val
                todo.append(k)
            elif sign[k] != val:
                return False
    require(len(sign) == 16, "dual disconnected")
    return True


def cycle_edges(h):
    return tuple(edge(a, b) for a, b in zip(h, h[1:] + h[:1]))


def exhaust():
    vs = tuple(range(2, 8))
    es = {e for e in combinations(vs, 2) if e[0] // 2 != e[1] // 2}
    triples = list(product((2, 3), (4, 5), (6, 7)))
    balanced = [ts for ts in combinations(triples, 4) if all(sum(v in t for t in ts) == 2 for v in vs)]
    cycles = [(2,) + p for p in itertools.permutations(vs[1:]) if p[0] < p[-1]]
    cycles = {h: cycle_edges(h) for h in cycles if set(cycle_edges(h)) <= es}
    require(len(balanced) == 8 and len(cycles) == 16, "search space")
    count = Counter()
    for ts in balanced:
        used = Counter(e for t in ts for e in combinations(t, 2))
        for he in cycles.values():
            for je in cycles.values():
                hits = used + Counter(he) + Counter(je)
                if hits != Counter({e: 2 for e in es}):
                    continue
                count["edge"] += 1
                tri = list(ts) + [(0,) + e for e in he] + [(1,) + e for e in je]
                if all(connected_link(tri, v) for v in range(8)):
                    count["surface"] += 1
                    count["orientable"] += int(face_orientable(tri))
    require(count == {"edge": 48, "surface": 12, "orientable": 12}, "all labelled surfaces")


# Auxiliary high-genus embeddings: orbit representatives encode polygonal faces.
QD = [
    (0, 6, 15), (0, 6, 18), (0, 7, 16), (0, 7, 18), (0, 8, 14), (0, 8, 17),
    (0, 9, 13), (0, 9, 14), (0, 10, 12), (0, 10, 16), (0, 11, 15), (0, 11, 17),
    (0, 12, 19), (0, 13, 19), (2, 6, 14), (2, 6, 15), (2, 7, 13), (2, 7, 17),
    (2, 8, 15), (2, 8, 16), (2, 9, 12), (2, 9, 17), (2, 10, 13), (2, 10, 14),
    (2, 11, 12), (2, 11, 16), (4, 6, 16), (4, 6, 17), (4, 7, 13), (4, 7, 15),
    (4, 8, 12), (4, 8, 14), (4, 9, 12), (4, 9, 16), (4, 10, 15), (4, 10, 17),
    (4, 11, 13), (4, 11, 14), (6, 13, 18), (6, 13, 19),
]
DD = [
    (0, 1, 9), (0, 6, 9), (0, 6, 11), (0, 7, 12), (0, 8, 12), (1, 6, 8),
    (1, 6, 11), (1, 7, 11), (2, 6, 10), (2, 6, 12), (2, 7, 9), (2, 7, 11),
    (2, 8, 13), (3, 6, 8), (3, 6, 13), (3, 7, 8), (3, 7, 9), (4, 6, 9),
    (4, 6, 12), (4, 7, 12), (4, 7, 13), (5, 6, 10), (5, 6, 13), (5, 7, 8),
    (5, 7, 13), (5, 8, 12), (1, 8, 13, 9),
]


def polygonal(a, labels, reps, perm, target):
    edges = {edge(i, j) for i, j in combinations(range(len(labels)), 2) if labels[j] in a[labels[i]]}
    faces = set()
    for face in reps:
        f = canonical(face)
        local = set()
        while f not in local:
            local.add(f)
            f = canonical(tuple(perm(x) for x in f))
        require(local.isdisjoint(faces), "overlapping face orbit")
        faces.update(local)
    dual = {f: [] for f in faces}
    sides = {}
    links = [{} for _ in labels]
    for f in faces:
        require(len(f) == len(set(f)) >= 3, "polygon repeat")
        for i, x in enumerate(f):
            y, w = f[i - 1], f[(i + 1) % len(f)]
            sides.setdefault(edge(x, w), []).append((f, 1 if x < w else -1))
            links[x].setdefault(y, []).append(w)
            links[x].setdefault(w, []).append(y)
    require(set(sides) == edges, "face edges not group edges")
    for uses in sides.values():
        require(len(uses) == 2, "polygon edge multiplicity")
        (f, u), (g, v) = uses
        dual[f].append((g, -u * v))
        dual[g].append((f, -u * v))
    for link in links:
        require(all(len(row) == 2 for row in link.values()), "vertex link degree")
        seen = set()
        todo = [min(link)]
        while todo:
            x = todo.pop()
            if x not in seen:
                seen.add(x)
                todo.extend(link[x])
        require(seen == set(link), "nonmanifold link")
    first = min(faces)
    colors = {first: 1}
    todo = [first]
    orientable = True
    while todo:
        f = todo.pop()
        for g, s in dual[f]:
            c = s * colors[f]
            if g not in colors:
                colors[g] = c
                todo.append(g)
            elif colors[g] != c:
                orientable = False
    require(len(colors) == len(faces) and not orientable, "polygon surface type")
    require(len(labels) - len(edges) + len(faces) == 2 - target, "auxiliary genus")


def aux():
    tabs = models()
    a, _ = diagram(tabs["Q8xC3"])
    labs = [3, 15, 4, 5, 16, 17, 6, 18, 7, 8, 19, 20, 9, 21, 10, 11, 22, 23, 13, 14]
    polygonal(a, labs, QD, lambda x: x ^ 1, 22)
    a, _ = diagram(tabs["D8xC3"])
    for v in [6, 18]:
        require(a[v] == {13, 14}, "degree-two suppression")
        del a[v]
        for adj in a.values():
            adj.discard(v)
    a[13].add(14)
    a[14].add(13)
    labs = [13, 14, 7, 8, 19, 20, 4, 5, 10, 11, 16, 17, 22, 23]
    polygonal(a, labs, DD, lambda x: x if x < 6 else 6 + (x - 2) % 8, 13)
    a, _ = diagram(tabs["C2^3xC3"])
    parts = sorted({tuple(sorted(set(a) - row)) for row in a.values()})
    labs = [p[i] for i in range(2) for p in parts]
    polygonal(a, labs, [(0, 1, 2), (0, 2, 5), (0, 3, 8), (0, 4, 8)], lambda x: (x + 1) % 14, 16)
    a, _ = diagram(tabs["C4xC2xC3"])
    labs = [4, 5, 6, 18, 7, 8, 19, 20, 9, 21, 10, 11, 22, 23, 13, 14, 16, 17]
    reps = [
        (0, 4, 12), (0, 4, 13), (0, 5, 10), (0, 5, 13), (0, 6, 10), (0, 6, 11),
        (0, 7, 12), (0, 7, 17), (0, 14, 16), (0, 15, 16), (0, 15, 17), (2, 8, 14),
        (2, 9, 14), (2, 9, 15), (4, 10, 16), (4, 10, 17), (4, 13, 16), (6, 10, 16),
        (6, 12, 17), (6, 13, 17), (0, 11, 3, 14), (2, 10, 3, 12), (2, 8, 7, 13),
        (2, 11, 16, 12), (4, 8, 5, 9), (4, 8, 6, 11), (4, 9, 14, 17), (6, 8, 7, 9),
    ]
    polygonal(a, labs, reps, lambda x: x ^ 1, 18)
    penalty = 0
    for v in a:
        rest = set(a[v])
        nc = 0
        while rest:
            u = min(rest)
            rest.remove(u)
            todo = [u]
            nc += 1
            while todo:
                fresh = a[todo.pop()] & rest
                rest -= fresh
                todo.extend(fresh)
        if nc >= 2:
            penalty += nc
    require(penalty == 48, "forced nontriangular corners")
    require(4 * (3 * 17 - 40) < penalty, "lower bound for the 18-crosscap example")


def checks():
    check_models()
    certify(set(), POS, 0, True)
    certify({(0, 2)}, NEG, -1, False)
    exhaust()
    aux()


# Mutation catalog. Targets occur once in the prefix; each edit is executed as a real file.
MUT = [
    ("(0, 1, 9), (0, 6, 9)", "(0, 1, 8), (0, 6, 9)", "dihedral face orbit"),
    ("(0, 3, 8), (0, 4, 8)", "(0, 3, 7), (0, 4, 8)", "seven-pair orbit"),
    ("(0, 6, 15), (0, 6, 18)", "(0, 6, 14), (0, 6, 18)", "quaternion face orbit"),
    ("(4, 9, 14, 17)", "(4, 9, 14, 16)", "mixed quadrangle"),
    ("penalty == 48", "penalty == 47", "forced corners"),
    ("(a + b) % n", "(a - b) % n", "cyclic law"),
    ("carry * ((b + d) // m)", "0 * ((b + d) // m)", "quaternion carry"),
    ("pow(act, b, n)", "pow(act, 0, n)", "semidirect action"),
    ("c + f + a * e", "c + f + a * b", "Heisenberg cross term"),
    ("if z == 0:", "if z == x:", "cycle stop"),
    ("h.add(z)", "h.add(x)", "power closure"),
    ("len(H[a] & H[b]) > 1", "len(H[a] & H[b]) > 0", "identity intersection"),
    ("a not in H[b] and b not in H[a]", "a not in H[b] or b not in H[a]", "incomparable"),
    ("adj[b].add(a)", "adj[b].add(b)", "reverse adjacency"),
    ("adj.items() if row", "adj.items() if True", "isolate removal"),
    ("extension(9, 3, 4, 0)", "extension(9, 3, 1, 0)", "modular group"),
    ('"C2xC3xC3": (8, 24', '"C2xC3xC3": (9, 24', "retained order"),
    ('"Q8xC3": (20, 120', '"Q8xC3": (20, 119', "mixed quaternion edges"),
    ('"M27": (18, 108, (6, 6, 6))', '"M27": (18, 108, (5, 6, 7))', "tripartition"),
    ('"C8xC3": (12, 28, "4:6")', '"C8xC3": (12, 28, "4:7")', "cyclic obstruction"),
    ("10, 11, 12, 15", "10, 12, 11, 15", "fiber labels"),
    ('"256437", "263475"', '"256473", "263475"', "rotation transposition"),
    ('"021736", "053124"', '"021733", "053124"', "rotation collision"),
    ("(-1 if e in negative else 1)", "(1 if e in negative else 1)", "twist removal"),
    ("val = col[a] * signs", "val = -col[a] * signs", "orientation transport"),
    ("nd = d * signs", "nd = d + signs", "boundary transport"),
    ("(R[b].index(a) + nd)", "(R[b].index(a) + 1)", "predecessor"),
    ("(b, a, -d * signs", "(b, a, d * signs", "reverse flags"),
    ('"025027 034', '"025072 034', "hexagonal face"),
    ("8 - len(edges) + len(found)", "8 - len(edges) - len(found)", "Euler sign"),
    ("(v in t for t in ts) == 2", "(v in t for t in ts) == 1", "balanced slices"),
    ("if p[0] < p[-1]", "if p[0] > p[-1] and p[0] == 7", "Hamilton cycles"),
    ("Counter(he) + Counter(je)", "Counter(he) + Counter(he)", "forced second link"),
    ("return len(seen) == 6", "return len(seen) == 3", "link connectedness"),
    ("(k, -d * e)", "(k, d * e)", "dual face orientation"),
    ('"surface": 12, "orientable": 12', '"surface": 12, "orientable": 11', "orientation count"),
]


def source_lint(raw):
    require(raw.isascii() and bytes([13]) not in raw and raw.endswith(bytes([10])), "source encoding")
    require(not raw.startswith(b"#!") and max(map(len, raw.splitlines())) <= 115, "source layout")
    for node in ast.walk(ast.parse(raw)):
        require(not isinstance(node, (ast.Assert, ast.Div)), "forbidden syntax")
        require(not isinstance(node, ast.Constant) or not isinstance(node.value, float), "floating literal")


def run_mutations():
    raw = pathlib.Path(__file__).read_bytes()
    source_lint(raw)
    src = raw.decode("ascii")
    pre, mark, tail = src.partition("# Mutation catalog.")
    require(bool(mark), "catalog missing")
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory(prefix="embedding-check-") as td:
        for i, (before, after, name) in enumerate(MUT):
            require(pre.count(before) == 1 and before != after, "ambiguous edit: " + name)
            modified = pre.replace(before, after, 1) + mark + tail
            f = pathlib.Path(os.path.join(td, "variant_%02d.py" % i))
            f.write_bytes(modified.encode("ascii"))
            proc = subprocess.run([sys.executable] + flags + [str(f), "--check"], capture_output=True, timeout=45)
            require(proc.returncode == 2 and proc.stdout.startswith(b"REJECT:"), "survived: " + name)
            require(not proc.stderr, "unexpected error: " + name)
    print("physical mutations rejected:", len(MUT))


def main():
    if sys.argv[1:] not in ([], ["--check"], ["--mutations"]):
        raise ValueError("use --check or --mutations")
    source_lint(pathlib.Path(__file__).read_bytes())
    checks()
    print("23 groups; N3 faces=15; balanced=8 cycles=16 labelled surfaces=12 all orientable")
    if sys.argv[1:] == ["--mutations"]:
        run_mutations()


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, IndexError, StopIteration) as err:
        print("REJECT:", err)
        sys.exit(2)

