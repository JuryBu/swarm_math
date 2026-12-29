"""Exact finite controls for a saturation extension and a square-cover construction."""
import argparse
import ast
import collections
import hashlib
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(flag, reason):
    if not flag:
        raise ValueError("FAIL: " + reason)


def edges(pairs):
    adj = {}
    for u, v in pairs:
        adj.setdefault(u, set()).add(v)
        adj.setdefault(v, set()).add(u)
    return adj


def inv(word):
    return tuple(-a for a in reversed(word))


def free(word):
    stack = []
    for a in word:
        if a and stack and stack[-1] == -a:
            stack.pop()
        elif a:
            stack.append(a)
    return tuple(stack)


def cyclic(word):
    w = free(word)
    while len(w) > 1 and w[0] == -w[-1]:
        w = w[1:-1]
    if not w:
        return ()
    return min(z[i:] + z[:i] for z in (w, inv(w)) for i in range(len(w)))


def presentation(graph):
    # Component of the parity double cover: its loops are the even based walks.
    seed = (min(graph), 0)
    adj = {}
    q = collections.deque([seed])
    seen = {seed}
    tree = set()
    while q:
        u = q.popleft()
        adj[u] = [(v, 1 - u[1]) for v in sorted(graph[u[0]])]
        for v in adj[u]:
            if v not in seen:
                seen.add(v)
                q.append(v)
                tree.add(tuple(sorted((u, v))))
    chords = sorted((u, v) for u in adj for v in adj[u] if u < v and (u, v) not in tree)
    sign = {}
    for i, (u, v) in enumerate(chords, 1):
        sign[u, v] = i
        sign[v, u] = -i
    need(all(sign[v, u] == -a for (u, v), a in sign.items()), "oppositely oriented chords")
    rels = set()
    faces = set()
    for a in adj:
        for b in adj[a]:
            for c in adj[b]:
                if c == a:
                    continue
                for d in adj[c]:
                    if d != b and a in adj[d]:
                        cycle = (a, b, c, d)
                        faces.add(min(z[i:] + z[:i] for z in (cycle, cycle[::-1]) for i in range(4)))
                        walk = cycle + (a,)
                        rels.add(cyclic(sign.get((u, v), 0) for u, v in zip(walk, walk[1:])))
    return len(seen), len(faces), set(range(1, len(chords) + 1)), rels - {()}


def eliminate(gens, relations):
    gens, rels = set(gens), set(relations)
    while True:
        hit = None
        for w in sorted(rels, key=lambda t: (len(t), t)):
            for j, a in enumerate(w):
                if sum(abs(b) == abs(a) for b in w) == 1:
                    tail = w[j + 1:] + w[:j]
                    hit = (w, abs(a), inv(tail) if a > 0 else tail)
                    break
            if hit is not None:
                break
        if hit is None:
            break
        w, a, repl = hit
        gens.remove(a)
        rels.remove(w)
        out = set()
        for r in rels:
            word = []
            for t in r:
                word.extend(repl if t == a else inv(repl) if t == -a else (t,))
            reduced = cyclic(word)
            if reduced:
                out.add(reduced)
        rels = out
    return sorted(gens), sorted(rels)


def ken():
    pairs = []
    for i in range(6):
        pairs.append(("o", "m" + str(i + 1)))
    collar = [
        ("d1", 1, 2), ("g1", 2, 3), ("d2", 3, 4),
        ("g2", 4, 5), ("d3", 5, 6), ("g3", 6, 1)
    ]
    for a, b, c in collar:
        pairs.extend([(a, "m" + str(b)), (a, "m" + str(c))])
    for i in range(1, 4):
        for v in ("d" + str(i), "g" + str(i), "g" + str((i + 1) % 3 + 1)):
            pairs.append(("e" + str(i), v))
    return edges(pairs)


def checks_groups():
    tri = edges([(0, 1), (1, 2), (2, 0)])
    hard = edges([(0, 0), (0, 1)])
    kk = ken()
    ring = ("e1", "g1", "e2", "g2", "e3", "g3")
    for i in range(6):
        n = kk[ring[i - 1]] & kk[ring[(i + 1) % 6]]
        need(n == {ring[i]}, "outer forced midpoint")
    need(len(kk) == 16 and sum(map(len, kk.values())) == 54, "flower figure")
    tor = edges([((x, y), ((x + 1) % 6, y)) for x in range(6) for y in range(6)]
                + [((x, y), (x, (y + 1) % 6)) for x in range(6) for y in range(6)])
    def orb(x):
        return min(x, x ^ 63)
    proj = edges([(orb(v), orb(v ^ (1 << j))) for v in range(64) for j in range(6)])
    cases = [("triangle", tri), ("safe", hard), ("flower", kk), ("torus", tor), ("projective", proj)]
    receipt = []
    for name, g in cases:
        size, faces, gens, rels = presentation(g)
        left, last = eliminate(gens, rels)
        if name == "triangle":
            need((size, faces, len(left), last) == (6, 0, 1, []), "triangle infinite cyclic")
        elif name == "safe":
            need((size, faces, left, last) == (4, 0, [], []), "safe model trivial")
        elif name == "flower":
            need(size == 16 and not left and not last, "flower group trivial")
        elif name == "torus":
            need(size == 36 and faces == 36 and len(left) == 2 and len(last) == 1, "torus rank")
            a, b = left
            need(last[0] in {cyclic((a, u, -a, -u)) for u in (b, -b)}, "torus commutator")
        else:
            need(size == 32 and faces == 120 and len(left) == 1, "cube quotient cells")
            need(last == [(-left[0], -left[0])], "exact order two")
        receipt.append((name, size, faces, len(gens), len(left), len(last)))
    for r in range(1, 12):
        n = r + 1
        up = tuple(i % 3 for i in range(n + 1))
        down = tuple((-i) % 3 for i in range(n + 1))
        def height(w):
            return sum(1 if (b - a) % 3 == 1 else -1 for a, b in zip(w, w[1:]))
        need(height(up) - height(down) > 2 * r, "opposite slopes")
    for p in itertools.product(range(2), repeat=4):
        for q in itertools.product(range(2), repeat=4):
            z = p + (0,) + q
            if all(b in hard[a] for w in (p, q) for a, b in zip(w, w[1:])):
                need(all(b in hard[a] for a, b in zip(z, z[1:])), "safe separator")
    return receipt


def l1(x, y):
    return sum(abs(a - b) for a, b in zip(x, y))


def linf(x, y):
    return max(abs(a - b) for a, b in zip(x, y))


def minus(x):
    return tuple(-v for v in x)


def rep(x):
    return min(x, minus(x))


def lift(a, orbit):
    candidates = [v for v in (orbit, minus(orbit)) if linf(a, v) <= 1]
    need(len(candidates) == 1, "sheet uniqueness")
    return candidates[0]


def checks_sheet():
    # Exhaust every closed 4-walk in a smaller coordinate slice, not the whole large shell.
    verts = [p for p in itertools.product(range(-3, 4), repeat=2) if max(map(abs, p)) == 3]
    base = sorted(set(map(rep, verts)))
    adj = {a: [b for b in base if min(linf(a, b), linf(a, minus(b))) <= 1] for a in base}
    for a in base:
        need(lift(a, a) == a and linf(a, minus(a)) == 6, "fixed orbit loop")
    count = 0
    for a in base:
        for b in adj[a]:
            for c in adj[b]:
                for d in adj[c]:
                    if a not in adj[d]:
                        continue
                    x = a
                    for z in (b, c, d, a):
                        x = lift(x, z)
                    need(x == a, "closed square")
                    count += 1
    p = [(3, j) for j in range(4)]
    p += [(j, 3) for j in range(2, -4, -1)]
    p += [(-3, j) for j in range(2, -1, -1)]
    x = p[0]
    flips = []
    for a, b in zip(p, p[1:]):
        x = lift(x, rep(b))
        flips.append(int(lift(rep(a), rep(b)) != rep(b)))
        need(x == b, "path readback")
    need((len(p), sum(flips) % 2, x) == (13, 1, minus(p[0])), "even anti-period")
    need(rep(p[0]) == rep(x) and all(linf(a, b) == 1 for a, b in zip(p, p[1:])), "projected closure")
    return len(base), count, len(flips)


def dims():
    # Closed l1 ball by support size and sign choices.
    from math import comb
    for d in (1, 2, 3, 4):
        n = sum((2 ** j) * comb(d, j) * comb(5, j) for j in range(min(5, d) + 1))
        exact = sum(sum(map(abs, v)) <= 5 for v in itertools.product(range(-5, 6), repeat=d))
        need(n == exact, "lattice ball")
    need(n == 681, "four-dimensional control")
    labels = tuple((i, s) for i in range(31) for s in (-1, 1))
    offsets = [(i, j) for i in range(-5, 6) for j in range(-5, 6) if 0 < abs(i) + abs(j) <= 5]
    need(len(labels) == 62 and len(offsets) == 60, "label slack")
    forbidden = {(i, -s) for i, s in labels[:60]}
    need(set(labels) - forbidden == {(30, 1), (30, -1)}, "one forbidden label per neighbour")
    return labels, offsets


def fill(points, data, fixed_labels, labels, offsets):
    # Keep scalar values only on support, not throughout the collars.
    assigned = dict(fixed_labels)
    for z in points:
        if z not in assigned:
            x, y = z
            prior = [assigned[(x + i, y + j)] for i, j in offsets if (x + i, y + j) in assigned]
            bad = {(c, -s) for c, s in prior}
            assigned[z] = next(lab for lab in labels if lab not in bad)
    result = {}
    for i in range(31):
        vals = {z: row[i] for z, row in data.items()}
        for z, (j, s) in assigned.items():
            if i == j:
                need(z not in vals or vals[z] == 3 * s, "label on support")
                vals[z] = 3 * s
        for z in points:
            v = min([3] + [a + l1(z, w) for w, a in vals.items()])
            result.setdefault(z, []).append(v)
    need(all(tuple(result[z]) == row for z, row in data.items()), "interpolation")
    for (x, y), row in result.items():
        need(max(map(abs, row)) == 3 and len(row) == 31, "surface constraint")
        for v in [(x - 1, y), (x, y + 1)]:
            if v in result:
                need(linf(row, result[v]) <= 1, "edge constraint")
    return result


def sample(z, side):
    x, y = z
    wave = [3 - abs((x + y + i) % 12 - 6) for i in range(31)]
    # Force many different active coordinate labels, though the underlying coordinates are not frozen.
    if side:
        wave = [-v for v in wave[::-1]]
    return tuple(wave)


def saturated(row):
    i = next(i for i, a in enumerate(row) if abs(a) == 3)
    return i, row[i] // 3


def checks_glue():
    labels, offsets = dims()
    points = list(itertools.product(range(-2, 21), range(-3, 4)))
    a = {(0, -2), (0, 0), (0, 2), (1, 0)}
    b = {(17, -1), (17, 0), (19, 2)}
    need(min(l1(v, w) for v in a for w in b) == 16, "gluing distance")
    data = {}
    fixed = {}
    for side, support in enumerate((a, b)):
        data.update({z: sample(z, side) for z in support})
        for z in points:
            if min(l1(z, v) for v in support) <= 5:
                need(z not in fixed, "disjoint collars")
                fixed[z] = saturated(sample(z, side))
    out = fill(points, data, fixed, labels, offsets)
    # Independently verify the small-distance geometry used by the annular criterion.
    for depth in range(11):
        p = (15 - depth, 0)
        need(15 - max(map(abs, p)) == depth, "annulus depth")
    box = list(itertools.product(range(-7, 8), repeat=2))
    boundary = {z for z in box if max(map(abs, z)) == 7}
    shell = {z: sample(z, 0) for z in boundary}
    lab = {z: saturated(sample(z, 0)) for z in box if 7 - max(map(abs, z)) <= 5}
    filled = fill(box, shell, lab, labels, offsets)
    return len(out), len(filled), len(fixed), len(lab)



def cyclic_actions():
    tests = 0
    for n in (1, 2, 4, 8):
        radius = 3 * n
        h = 2 * radius - 1
        sites = 2 * h * (h + 1)
        k = n * (sites // (2 * n) + 1)
        need(2 * k > sites and k % n == 0, "enough rotation blocks")
        for v in itertools.product((-radius, 0, radius), repeat=n):
            if not any(v):
                continue
            orbit = [v]
            for j in range(1, 2 * n + 1):
                a = orbit[-1]
                orbit.append((-a[-1],) + a[:-1])
            need(orbit[n] == minus(v) and orbit[-1] == v, "cyclic order")
            for a in orbit[1:-1]:
                need(linf(v, a) >= 6, "separated group action")
                tests += 1
    return tests

def check():
    need(inv((1, -2, 3)) == (-3, 2, -1), "word inverse")
    need(free((1, 2, -2, -1, 3, 0)) == (3,), "free reduction")
    need(cyclic((3, 1, 2, -3)) == (-2, -1), "cyclic normalization")
    need(l1((-1, 5), (2, -2)) == 10 and linf((-1, 5), (2, -2)) == 7, "metric independence")
    groups = checks_groups()
    sheet = checks_sheet()
    glue = checks_glue()
    print("signed rotation controls", cyclic_actions())
    print("groups", groups)
    print("quotient walk controls", sheet)
    print("support and annulus controls", glue)


# Each pair replaces one entire executable mathematical line, not an expected output or a test.
EDITS = [
    ("orbit.append((-a[-1],) + a[:-1])", "orbit.append((a[-1],) + a[:-1])"),
    ("radius = 3 * n", "radius = n"),
    ("k = n * (sites // (2 * n) + 1)", "k = n * (sites // (2 * n))"),
    ("return tuple(-a for a in reversed(word))", "return tuple(a for a in reversed(word))"),
    ("if a and stack and stack[-1] == -a:", "if a and stack and stack[-1] == a:"),
    ("w = w[1:-1]", "w = w[1:-2]"),
    ("adj[u] = [(v, 1 - u[1]) for v in sorted(graph[u[0]])]",
     "adj[u] = [(v, u[1]) for v in sorted(graph[u[0]])]"),
    ("stack.append(a)", "stack.append(-a)"),
    ("sign[v, u] = -i", "sign[v, u] = i"),
    ("proj = edges([(orb(v), orb(v ^ (1 << j))) for v in range(64) for j in range(6)])",
     "proj = edges([(orb(v), orb(v ^ (1 << j))) for v in range(64) for j in range(5)])"),
    ("pairs.append((\"o\", \"m\" + str(i + 1)))", "pairs.append((\"o\", \"m\" + str(i)))"),
    ("(\"g2\", 4, 5), (\"d3\", 5, 6), (\"g3\", 6, 1)",
     "(\"g2\", 4, 6), (\"d3\", 5, 6), (\"g3\", 6, 1)"),
    ("hard = edges([(0, 0), (0, 1)])", "hard = edges([(0, 1)])"),
    ("tri = edges([(0, 1), (1, 2), (2, 0)])", "tri = edges([(0, 1), (1, 2)])"),
    ("return min(x, x ^ 63)", "return min(x, x ^ 31)"),
    ("n = r + 1", "n = r"),
    ("return tuple(-v for v in x)", "return tuple(v for v in x)"),
    ("return sum(abs(a - b) for a, b in zip(x, y))", "return max(abs(a - b) for a, b in zip(x, y))"),
    ("return max(abs(a - b) for a, b in zip(x, y))", "return sum(abs(a - b) for a, b in zip(x, y))"),
    ("return min(x, minus(x))", "return x"),
    ("candidates = [v for v in (orbit, minus(orbit)) if linf(a, v) <= 1]",
     "candidates = [v for v in (orbit, minus(orbit)) if linf(a, v) < 1]"),
    ("flips.append(int(lift(rep(a), rep(b)) != rep(b)))", "flips.append(0)"),
    ("p = [(3, j) for j in range(4)]", "p = [(3, j) for j in range(3)]"),
    ("p += [(-3, j) for j in range(2, -1, -1)]", "p += [(-3, j) for j in range(2, 0, -1)]"),
    ("exact = sum(sum(map(abs, v)) <= 5 for v in itertools.product(range(-5, 6), repeat=d))",
     "exact = sum(sum(map(abs, v)) < 5 for v in itertools.product(range(-5, 6), repeat=d))"),
    ("labels = tuple((i, s) for i in range(31) for s in (-1, 1))",
     "labels = tuple((i, s) for i in range(30) for s in (-1, 1))"),
    ("offsets = [(i, j) for i in range(-5, 6) for j in range(-5, 6) if 0 < abs(i) + abs(j) <= 5]",
     "offsets = [(i, j) for i in range(-5, 6) for j in range(-5, 6) if 0 < abs(i) + abs(j) < 5]"),
    ("forbidden = {(i, -s) for i, s in labels[:60]}", "forbidden = {(i, -s) for i, s in labels[:59]}"),
    ("return i, row[i] // 3", "return i, -(row[i] // 3)"),
    ("b = {(17, -1), (17, 0), (19, 2)}", "b = {(16, -1), (16, 0), (19, 2)}"),
    ("vals[z] = 3 * s", "vals[z] = 2 * s"),
    ("v = min([3] + [a + l1(z, w) for w, a in vals.items()])",
     "v = min([2] + [a + l1(z, w) for w, a in vals.items()])"),
    ("v = min([3] + [a + l1(z, w) for w, a in vals.items()])",
     "v = min([3] + [a + 2 * l1(z, w) for w, a in vals.items()])"),
]


def mutations():
    original = pathlib.Path(__file__).read_bytes()
    lines = original.decode("ascii").splitlines(True)
    killed = 0
    with tempfile.TemporaryDirectory() as root:
        for num, (old, new) in enumerate(EDITS):
            indexes = [j for j, line in enumerate(lines) if line.strip() == old]
            need(len(indexes) == 1, "mutation site " + str(num))
            j = indexes[0]
            altered = lines[:]
            altered[j] = lines[j].replace(old, new, 1)
            need(sum(a != b for a, b in zip(altered, lines)) == 1, "physical edit")
            blob = "".join(altered).encode("ascii")
            ast.parse(blob)
            dst = pathlib.Path(root, "variant" + str(num) + ".py")
            dst.write_bytes(blob)
            cmd = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                cmd.append("-O")
            r = subprocess.run(cmd + [str(dst)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=60)
            need(r.returncode == 1 and b"ValueError: FAIL:" in r.stderr, "live mutant " + str(num))
            killed += 1
    print("single-line counterfactuals rejected", killed)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    check()
    if args.mutate:
        mutations()


if __name__ == "__main__":
    main()
