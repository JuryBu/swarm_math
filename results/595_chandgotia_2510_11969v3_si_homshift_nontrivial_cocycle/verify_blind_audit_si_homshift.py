"""Finite, reproducible, independent stress tests. See the referee report for the infinite arguments."""
import itertools
import math
from pathlib import Path
import subprocess
import sys
import tempfile


class Bad(Exception):
    pass


def test(ok, name):
    if not ok:
        raise Bad(name)


def dist(a, b):
    return sum(abs(i - j) for i, j in zip(a, b))


def sup(a, b):
    return max(abs(i - j) for i, j in zip(a, b))


def offsets(d, h):
    for p in itertools.product(range(-h, h + 1), repeat=d):
        if 0 < sum(map(abs, p)) <= h:
            yield p


def count(d, h):
    return sum((2 ** j) * math.comb(d, j) * math.comb(h, j) for j in range(1, min(d, h) + 1))


def numerics():
    got = [len(list(offsets(d, 5))) for d in (2, 3, 4)]
    test(got == [60, 230, 680], "point enumeration")
    for d in (2, 3, 4):
        for h in range(1, 6):
            test(count(d, h) == len(list(offsets(d, h))), "cross-polytope coefficient")
    return "D=(60,230,680)"


def plus(p, q):
    return (p[0] + q[0], p[1] + q[1])


def hood(A, r):
    off = [(0, 0)] + list(offsets(2, r))
    return {plus(p, o) for p in A for o in off}


def rect(x0, x1, y0, y1):
    return list(itertools.product(range(x0, x1 + 1), range(y0, y1 + 1)))


def clip(t, m):
    return max(-m, min(m, t))


def witness(p, sign):
    return [3 * sign] + [clip((p[0] if i % 2 else p[1]) + (i % 7) - 3, 3) for i in range(1, 31)]


def ban(z, labels):
    return {-labels[p] for o in offsets(2, 5) for p in [plus(z, o)] if p in labels}


def assign(points, full, fixed):
    labels = dict(fixed)
    attempts = 0
    alphabet = tuple(range(1, 32)) + tuple(range(-31, 0))
    for z in points:
        if z in labels:
            continue
        forbidden = ban(z, labels)
        start = (13 * z[0] + 17 * z[1]) % len(alphabet)
        for value in alphabet[start:] + alphabet[:start]:
            if value not in forbidden:
                labels[z] = value
                break
            attempts += 1
        test(z in labels, "palette exhausted")
    prescriptions = [dict() for _ in range(31)]
    for z, row in full.items():
        for i, v in enumerate(row):
            prescriptions[i][z] = v
    for z, value in labels.items():
        i = abs(value) - 1
        v = 3 if value > 0 else -3
        test(prescriptions[i].get(z, v) == v, "label incompatible with full prescription")
        prescriptions[i][z] = v
    return labels, prescriptions, attempts


def scalar(points, prescribed):
    # Manhattan distance transform on a rectangular grid: paths split into two monotone scans.
    a = {z: min(3, prescribed.get(z, 3)) for z in points}
    for z in points:
        x, y = z
        a[z] = min(a[z], a.get((x - 1, y), 3) + 1, a.get((x, y - 1), 3) + 1)
    for z in reversed(points):
        x, y = z
        a[z] = min(a[z], a.get((x + 1, y), 3) + 1, a.get((x, y + 1), 3) + 1)
    return a


def glue():
    test([clip(v, 3) for v in range(-4, 5)] == [-3, -3, -2, -1, 0, 1, 2, 3, 3], "scalar interval")
    A = {z for z in rect(-2, 2, -2, 2) if max(map(abs, z)) == 2}
    B = {(18, 0), (19, 0), (19, 1), (19, 2), (21, -2)}
    points = rect(-8, 27, -8, 8)
    left, right = hood(A, 5), hood(B, 5)
    test(min(dist(a, b) for a in A for b in B) == 16, "support gap")
    test(min(dist(a, b) for a in left for b in right) == 6, "collar gap")
    full = {z: witness(z, sign) for sl, sign in ((A, 1), (B, -1)) for z in sl}
    fixed = {z: sign for sl, sign in ((left, 1), (right, -1)) for z in sl}
    labels, prescriptions, attempts = assign(points, full, fixed)
    test(attempts > 0 and len(set(labels.values())) > 40, "nonvacuous greedy choices")
    test(ban((0, 0), {(5, 0): 27, (6, 0): -22}) == {-27}, "cutoff and opposite sign")
    a = [scalar(points, p) for p in prescriptions]
    for i, pr in enumerate(prescriptions):
        test(all(a[i][z] == v for z, v in pr.items()), "prescribed values")
        for z in points[::11]:
            val = min([3] + [v + dist(z, w) for w, v in pr.items()])
            test(a[i][z] == val, "McShane formula")
    for z in points:
        row = [v[z] for v in a]
        test(max(map(abs, row)) == 3, "image on shell")
        test(row[abs(labels[z]) - 1] == (3 if labels[z] > 0 else -3), "own boundary label")
        for step in ((0, 1), (1, 0)):
            w = plus(z, step)
            if w in a[0]:
                test(sup(row, [v[w] for v in a]) <= 1, "nearest-neighbour Lipschitz")
    for src in ({}, {(-8, 0): -3}, {(27, 0): -3}, {(0, -8): -3}, {(0, 8): -3}):
        out = scalar(points, src)
        for z in points:
            test(out[z] == min([3] + [v + dist(z, w) for w, v in src.items()]), "ramp")
    return "glue sites=%d, skipped choices=%d" % (len(points), attempts)


def neg(z):
    return tuple(-x for x in z)


def orbit(z):
    return min(z, neg(z))


def adjacent(a, b):
    return sup(a, b) <= 1


def lift(a, v):
    candidates = [b for b in (v, neg(v)) if adjacent(a, b)]
    test(len(candidates) == 1, "unique edge lift")
    return candidates[0]


def volt(a, b):
    return int(lift(a, b) != b)


def period():
    return [(3, y) for y in range(4)] + [(x, 3) for x in range(2, -4, -1)] + [(-3, y) for y in (2, 1, 0)]


def covers():
    shell = [z for z in rect(-3, 3, -3, 3) if max(map(abs, z)) == 3]
    vertices = sorted(set(map(orbit, shell)))
    test(len(shell) == 24 and len(vertices) == 12, "shell and antipodal fibers")
    graph = {v: {orbit(b) for b in shell if adjacent(v, b)} for v in vertices}
    count_edges = 0
    squares = 0
    for a in shell:
        v = orbit(a)
        test(sup(a, neg(a)) == 6 and orbit(neg(a)) == v, "fiber separation")
        test({lift(a, w) for w in graph[v]} == {b for b in shell if sup(a, b) <= 1}, "cover surjection")
        for w in graph[v]:
            count_edges += 1
            test(lift(lift(a, w), v) == a, "backtrack")
            for u in graph[w]:
                for t in graph[u] & graph[v]:
                    squares += 1
                    end = lift(lift(lift(lift(a, w), u), t), v)
                    test(end == a and not (volt(v, w) ^ volt(w, u) ^ volt(u, t) ^ volt(t, v)), "square")
    path = period()
    test(path[-1] == neg(path[0]) and len(path) == 13, "antipodal 12")
    test(all(max(map(abs, v)) == 3 for v in path), "shell along witness")
    test(all(sup(a, b) == 1 for a, b in zip(path, path[1:])), "unit witness")
    obs = list(map(orbit, path[:-1]))

    def accumulated(i, j):
        if j < i:
            return accumulated(j, i)
        return sum(volt(obs[t % 12], obs[(t + 1) % 12]) for t in range(i, j)) % 2

    for i in range(-12, 13):
        for m, n in itertools.product(range(-4, 5), repeat=2):
            test(accumulated(i, i + n + m) == (accumulated(i, i + n) ^ accumulated(i + n, i + n + m)), "sum")
        test(accumulated(i, i + 12) == 1 and accumulated(i, i + 24) == 0, "period voltage")
    test(all(volt(v, v) == 0 for v in vertices), "constant coboundary test")
    # Exhaustive 1D automaton for a saturated coordinate, independent of the number of other coordinates.
    for initial in (-3, 3):
        reachable = {initial}
        for depth in range(1, 5):
            reachable = {v for u in reachable for v in range(-3, 4) if abs(v - u) <= 1}
            test(-initial not in reachable, "all-dimensional sheet separation")
    # Genuine squares of the large shell; both representatives, moving saturation index, and inactive tail.
    large = 0
    for i in range(31):
        for t in range(-3, 3):
            base = [((j + 2 * i) % 7) - 3 for j in range(31)]
            base[i] = 3
            j, k = (i + 1) % 31, (i + 2) % 31
            base[j], base[k] = t, -1
            square = []
            for b, c in ((0, 0), (0, 1), (1, 1), (1, 0), (0, 0)):
                arr = list(base)
                arr[j], arr[k] = t + b, -1 + c
                square.append(tuple(arr))
            for a in [square[0], neg(square[0])]:
                w = a
                for v in square[1:]:
                    w = lift(w, orbit(v))
                test(w == a, "actual 31-coordinate square")
                large += 1
    return "lifted edges=%d, closed four-walks=%d (slice), 31-coordinate square lifts=%d" % (
        count_edges, squares, large)


def proper(p, q):
    return p != q


def coloring():
    points = rect(-4, 4, -4, 4)
    steps = ((0, 1), (0, -1), (1, 0), (-1, 0))
    fields = {v: i for i, v in enumerate(steps)}
    for z in [(0, 0)] + points:
        if z not in fields:
            used = {fields[w] for s in steps for w in [plus(z, s)] if w in fields}
            choices = [v for v in range(5) if v not in used]
            test(bool(choices), "clique completion")
            fields[z] = choices[0]
    test(fields[(0, 0)] == 4, "sharp palette local test")
    for a in points:
        for step in steps:
            b = plus(a, step)
            if b in fields:
                test(proper(fields[a], fields[b]), "proper tested completion")

    def product_adj(p, q):
        return adjacent(p[0], q[0]) and proper(p[1], q[1])

    test(product_adj(((3, 0), 0), ((3, 1), 1)), "categorical edge")
    test(not product_adj(((3, 0), 0), ((3, 0), 0)), "loopless")
    test(not product_adj(((3, 0), 3), ((3, 2), 1)), "both factors required")
    test(all(product_adj(((3, 0), i), ((3, 0), (i + 1) % 3)) for i in range(3)), "odd cycle")
    for z in points:
        for s in steps:
            w = plus(z, s)
            test(sum(z) % 3 != sum(w) % 3 and sum(z) % 2 != sum(w) % 2, "periodic proper colors")
        test((sum(z) + 3) % 3 == sum(z) % 3 and (sum(z) + 12) % 2 == sum(z) % 2, "product periods")
    test([v for v in (0, 1) if 3 * v % 2 == 0] == [0], "homomorphism constraint")
    V = {orbit(z) for z in rect(-3, 3, -3, 3) if max(map(abs, z)) == 3}
    P = {(v, c) for v in V for c in range(5)}

    def downstairs(p, q):
        v, c = p
        w, e = q
        return c != e and (adjacent(v, w) or adjacent(v, neg(w)))

    root = next(iter(P))
    seen, wave = {root}, {root}
    while wave:
        wave = {q for p in wave for q in P - seen if downstairs(p, q)}
        seen.update(wave)
    test(seen == P and all(not downstairs(p, p) for p in P), "connected loopless quotient product")
    obs = list(map(orbit, period()[:-1]))
    for x, y in points:
        a = (obs[x % 12], (x + y) % 2)
        for dx, dy in steps:
            b = (obs[(x + dx) % 12], (x + y + dx + dy) % 2)
            test(downstairs(a, b), "actual checkerboard product edge")
        test(a == (obs[(x + 12) % 12], (x + y + 12) % 2), "actual product period")
    test(sum(volt(v, obs[(i + 1) % 12]) for i, v in enumerate(obs)) % 2 == 1, "pulled-back obstruction")
    return "clique grid=81, four colors forbidden; quotient product connected on 60 vertices"


def clamp(z, L):
    return tuple(max(-L, min(L, i)) for i in z)


def box_check():
    total = 0
    for n in (0, 2, 7):
        L = n + 11
        A = {z for z in rect(-L, L, -L, L) if max(map(abs, z)) == L}
        near = hood(A, 10)
        ann = {z for z in rect(-L, L, -L, L) if n < max(map(abs, z))}
        image = {clamp(z, L) for z in near}
        test(image == ann, "exact annulus including inner shell")
        inner = hood(A, 5)
        steps = list(offsets(2, 5))
        for z in near:
            w = clamp(z, L)
            for e in ((1, 0), (0, 1)):
                test(dist(w, clamp(plus(z, e), L)) <= 1, "clamp nonexpanding")
        for z in inner:
            for d in steps:
                w = plus(z, d)
                if w not in inner:
                    continue
                corners = (min(z[0], w[0]), max(z[0], w[0]), min(z[1], w[1]), max(z[1], w[1]))
                test(all(t in near for t in rect(*corners)), "all shortest paths in local collar")
                total += 1
        if n == 2:
            # Winding local data in the first two target coordinates. The fill may use the other 29.
            def local(z):
                return [clip(t, 3) for t in clamp(z, L)] + [0] * 29

            full = {z: local(z) for z in A}
            fixed = {}
            for z in inner:
                row = local(z)
                i = next(i for i, a in enumerate(row) if abs(a) == 3)
                fixed[z] = (i + 1) * (1 if row[i] == 3 else -1)
            P = rect(-L - 5, L + 5, -L - 5, L + 5)
            labels, pr, _ = assign(P, full, fixed)
            data = [scalar(P, v) for v in pr]
            for z in P:
                row = [v[z] for v in data]
                test(max(map(abs, row)) == 3, "winding boundary stays on full shell")
                for e in ((1, 0), (0, 1)):
                    w = plus(z, e)
                    if w in labels:
                        test(sup(row, [v[w] for v in data]) <= 1, "glued box edges")
                if z in A:
                    test(row == full[z], "exact boundary recovered")
    return "box radii n=0,2,7; ordered short pairs=%d" % total


def apply(z):
    return (-z[-1],) + z[:-1]


def power(z, q):
    for _ in range(q):
        z = apply(z)
    return z


def rotations():
    table = []
    for n in (2, 4, 8):
        L = 3 * n
        symbols = tuple(range(1, n + 1))
        test(power(symbols, n) == neg(symbols), "half order")
        test(power(symbols, 2 * n) == symbols, "order")
        minima = []
        for q in range(1, 2 * n):
            j = n // math.gcd(n, q)
            test(power(symbols, j * q) == neg(symbols), "negative cycle length")
            test(all(power(symbols, i * q) != neg(symbols) for i in range(1, j)), "minimal antipodal index")
            # Independently follow the coordinate of size L around the signed permutation.
            signed = power(symbols, q)
            start = 0
            i, sign = start, 1
            trace = []
            while i not in [u for u, _ in trace]:
                trace.append((i, sign))
                r = signed[i]
                i = abs(r) - 1
                sign *= 1 if r > 0 else -1
            test(i == start and sign == -1 and len(trace) == j, "cycle parity")
            m = (2 * L + j - 1) // j
            witness_row = [0] * n
            for t, (u, sign_u) in enumerate(trace):
                witness_row[u] = sign_u * (L - t * m)
            witness_row = tuple(witness_row)
            test(max(map(abs, witness_row)) == L and sup(witness_row, power(witness_row, q)) == m, "sharpness")
            # Any signed path from L to -L in j scalar steps of size m-1 is impossible.
            heights = {L}
            for _ in range(j):
                heights = {b for a in heights for b in range(max(-L, a - m + 1), min(L, a + m - 1) + 1)}
            test(-L not in heights and m >= 6, "universal threshold")
            minima.append(m)
        test(min(minima) == 6 and len(minima) == 2 * n - 1, "powers covered")
        h = 2 * L - 1
        k = n * (count(2, h) // (2 * n) + 1)
        test(2 * k > 2 * h * (h + 1) and k % n == 0, "block dimension")
        test((3 * h + 1) - 2 * h == 2 * L and h + 1 == 2 * L, "scaled collars")
        table.append(tuple(minima))
    return "rotation minima=%s" % table


CASES = {"counts": numerics, "glue": glue, "cover": covers, "clique": coloring, "box": box_check,
         "rotation": rotations}

# Triples change one actual mathematical source line, not tests or expected results.
EDITS = [
    ("counts", "0 < sum(map(abs, p))", "0 <= sum(map(abs, p))"),
    ("counts", "<= h:", "< h:"),
    ("counts", "(2 ** j)", "(3 ** j)"),
    ("counts", "math.comb(h, j)", "math.comb(h + 1, j)"),
    ("glue", "max(-m, min(m, t))", "max(-m + 1, min(m, t))"),
    ("glue", "return {-labels[p]", "return {labels[p]"),
    ("glue", "in offsets(2, 5) for p", "in offsets(2, 4) for p"),
    ("glue", "in offsets(2, 5) for p", "in offsets(2, 6) for p"),
    ("glue", "if value not in forbidden:", "if value in forbidden:"),
    ("glue", "3 if value > 0 else -3", "3 if value < 0 else -3"),
    ("glue", "prescribed.get(z, 3)", "prescribed.get(z, 2)"),
    ("glue", "a.get((x - 1, y), 3) + 1", "a.get((x - 1, y), 3) + 2"),
    ("glue", "a.get((x, y - 1), 3) + 1", "a.get((x, y - 1), 3) + 2"),
    ("glue", "a.get((x + 1, y), 3) + 1", "a.get((x + 1, y), 3) + 2"),
    ("glue", "a.get((x, y + 1), 3) + 1", "a.get((x, y + 1), 3) + 2"),
    ("cover", "tuple(-x for x in z)", "tuple(x for x in z)"),
    ("cover", "min(z, neg(z))", "z"),
    ("cover", "return sup(a, b) <= 1", "return sup(a, b) < 1"),
    ("cover", "b in (v, neg(v)) if", "b in (v, v) if"),
    ("cover", "int(lift(a, b) != b)", "int(lift(a, b) == b)"),
    ("cover", "x in range(2, -4, -1)", "x in range(2, -3, -1)"),
    ("cover", "(-3, y) for y in (2, 1, 0)", "(-2, y) for y in (2, 1, 0)"),
    ("clique", "return p != q", "return p == q"),
    ("clique", "v in range(5) if", "v in range(4) if"),
    ("clique", "and proper(p[1], q[1])", "or proper(p[1], q[1])"),
    ("box", "max(-L, min(L, i))", "max(-L + 1, min(L, i))"),
    ("box", "max(-L, min(L, i))", "max(-L, min(L - 1, i))"),
    ("box", "L = n + 11", "L = n + 10"),
    ("box", "near = hood(A, 10)", "near = hood(A, 9)"),
    ("rotation", "(-z[-1],) + z[:-1]", "(z[-1],) + z[:-1]"),
    ("rotation", "L = 3 * n", "L = 2 * n"),
    ("rotation", "n // math.gcd(n, q)", "n // math.gcd(n, q) + 1"),
    ("rotation", "m = (2 * L + j - 1) // j", "m = (L + j - 1) // j"),
    ("rotation", "h = 2 * L - 1", "h = 2 * L - 2"),
]


def mutate():
    src = Path(__file__).read_bytes().decode("ascii")
    body, tail = src.split("# Triples change", 1)
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp, "physical.py")
        flags = ["-B", "-S"] + ["-O"] * sys.flags.optimize
        for k, (section, a, b) in enumerate(EDITS):
            test(body.count(a) == 1, "nonunique edit %d" % k)
            alt = body.replace(a, b) + "# Triples change" + tail
            test(sum(x != y for x, y in zip(src.splitlines(), alt.splitlines())) == 1, "one changed line")
            p.write_bytes(alt.encode("ascii"))
            cmd = [sys.executable] + flags + [str(p), "--child", section, str(sys.flags.optimize)]
            res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            killed = res.returncode == 17 and res.stdout.startswith(b"rejected:") and not res.stderr
            test(killed, "survivor %d" % k)
    return "Physical single-line mathematical mutants rejected: %d/%d" % (len(EDITS), len(EDITS))


if __name__ == "__main__":
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:2] == ["--child"]:
        if not sys.flags.no_site or not sys.dont_write_bytecode or sys.flags.optimize != int(sys.argv[3]):
            sys.exit(33)
        try:
            CASES[sys.argv[2]]()
        except Bad as err:
            print("rejected:", err)
            sys.exit(17)
    else:
        if sys.argv[1:] not in ([], ["--mutate"]):
            sys.exit(2)
        for key in CASES:
            print(CASES[key]())
        if sys.argv[1:]:
            print(mutate())
