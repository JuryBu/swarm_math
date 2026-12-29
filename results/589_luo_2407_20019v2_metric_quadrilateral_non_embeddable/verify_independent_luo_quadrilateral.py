"""Independent finite witnesses for four dyadic rails. Run with -B -S [-O] [--mutate]."""
import hashlib
import heapq
from itertools import combinations, permutations, product
import os
from pathlib import Path
import subprocess
import sys
import tempfile


for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def need(value, label):
    if not value:
        raise Mismatch(label)


pairs = tuple(combinations(range(4), 2))


def node(i, t, D):
    if t in (0, D):
        return ("pole", t)
    return ("rail", i, t)


def edge(g, a, b, w):
    need(a != b and w > 0, "positive edge between distinct nodes")
    g.setdefault(a, {})[b] = w
    g.setdefault(b, {})[a] = w


def graph(N, sequence, ambient, enlarged):
    D = 1 << (2 * N + 3)
    jumps = [D >> n for n in range(1, N + 1)]  # M01
    knots = sorted([0, D] + jumps)
    marks = sorted(knots + [(a + b) // 2 for a, b in zip(knots, knots[1:])])
    g, heights, rails = {}, {}, []
    for i in range(4):
        ids = [node(i, t, D) for t in marks]
        rails.append(ids)
        heights.update(zip(ids, marks))
        for j, (a, b) in enumerate(zip(ids, ids[1:])):
            gap = marks[j + 1] - marks[j]  # M02
            edge(g, a, b, gap)
    for j, h in enumerate(jumps):
        i, k = sequence[j % 6]  # M03
        a, b = node(i, h, D), node(k, h, D)
        w = h * h // D  # M04
        if ambient:
            c = ("bridge", j)
            w1 = w // 2
            edge(g, a, c, w1)
            edge(g, c, b, w - w1)  # M05
        else:
            edge(g, a, b, w)
    sides, uses = [], []
    if enlarged:
        for q in range(4):
            t = D if q % 2 else 0  # M06
            sign = 1 if t else -1  # M07
            end = ("q", q)
            heights[end] = t + sign * D
            for arm in range(2):
                mid = ("arm", q, arm)
                heights[mid] = t + sign * (D // 2)  # M08
                edge(g, ("pole", t), mid, D // 2)
                edge(g, mid, end, D // 2)  # M09
        for i in range(4):
            j = (i + 1) % 4  # M10
            r = rails[i][::-1] if i % 2 else rails[i]  # M11
            a, b = ("arm", i, 0), ("arm", j, 1)  # M12
            sides.append([("q", i), a] + r + [b, ("q", j)])
            uses.extend([a, b])
    else:
        sides = [r if not i % 2 else r[::-1] for i, r in enumerate(rails)]
    return D, g, heights, rails, sides, uses


def dijkstra(g, x):
    dist, queue = {x: 0}, [(0, x)]
    while queue:
        val, u = heapq.heappop(queue)
        if dist[u] != val:
            continue
        for v, w in g[u].items():
            proposal = val + w  # M13
            if v not in dist or proposal < dist[v]:
                dist[v] = proposal
                heapq.heappush(queue, (proposal, v))
    return dist


def metric(N, seq):
    D, g, height, rails, sides, _ = graph(N, seq, False, False)
    dist = {x: dijkstra(g, x) for x in g}
    need(len(g) == 4 * (2 * N + 1) + 2, "subdivided rail count")
    for q, r in enumerate(sides):
        need(r[-1] == sides[(q + 1) % 4][0], "cyclic poles")
        for a in r:
            for b in r:
                need(dist[a][b] == abs(height[a] - height[b]), "exact rail")
    for n in range(1, N + 1):
        h = D >> n
        a, b = seq[(n - 1) % 6]
        x, y = node(a, h, D), node(b, h, D)
        need(x in g and y in g, "prescribed dyadic layer")
        need(dist[x][y] * D == h ** 2, "exact rung")
        for k in set(range(4)).difference([a, b]):
            for z in (x, y):
                near = min(dist[z][v] for v in rails[k])
                need(2 * near >= h, "half-height foreign-rail separation")
    restricted = 0
    for ext in (False, True):
        _, direct, lev, _, paths, used = graph(N, seq, False, ext)
        _, divided, _, _, _, _ = graph(N, seq, True, ext)
        if ext:
            need(len(used) == len(set(used)) == 8, "eight separate arms")
            need(len(direct) == len(g) + 12, "four apices and eight midpoints")
        for x in direct:
            row = dijkstra(direct, x) if ext else dist[x]
            expanded = dijkstra(divided, x)
            for y in direct:
                need(row[y] == expanded[y], "restriction of subdivided bridges")
                restricted += 1
                if x in g and y in g:
                    need(row[y] == dist[x][y], "wedging circles changes original metric")
            for i, path in enumerate(paths):
                if x not in path:
                    continue
                need(path[-1] == paths[(i + 1) % 4][0], "cyclic enlarged sides")
                need(abs(lev[path[-1]] - lev[path[0]]) == D * (3 if ext else 1), "side span")
                for a, b in zip(path, path[1:]):
                    step = (lev[b] - lev[a]) * (1 - 2 * (i % 2))
                    need(direct.get(a, {}).get(b) == step and step > 0, "oriented edge")
                for y in path:
                    need(row[y] == abs(lev[y] - lev[x]), "exact enlarged side")
    return restricted


def analytical():
    single, double = 0, 0
    for L, rden in product((1, 2, 3, 5, 10, 19), (1, 3, 37, 1024)):
        # H is 1/h. First strict dyadic admissibility, then five more heights.
        T = max(8 * L * L, rden)  # M14
        H = 1
        while H <= T:
            H *= 2
        need(H > 8 * L ** 2 and H > rden, "strict admissibility")
        need(H // 2 <= max(rden, 8 * L ** 2), "minimal dyadic window")
        ds = [H << j for j in range(6)]  # M15
        for A in ds:
            # L/A^2 < 1/(2LA)
            lhs = 2 * L * L  # M16
            need(lhs < A, "single segment")
            single += 1
        for A, B in combinations(ds, 2):
            need(B >= 2 * A, "adjacent layers distinct")
            # L*(A^-2+B^-2) < (1/A-1/B)/L by clearing denominators.
            lengths = L * L * (A * A + B * B)  # M17
            gap = (B - A) * A * B  # M18
            need(lengths < gap, "disjoint closed segments")
            # Gap between heights is >= h/2, sum of squared heights <= (5/4)h^2.
            need(2 * (B - A) >= B, "half-height")
            need(4 * (A ** 2 + B ** 2) <= 5 * B ** 2, "sum upper bound")
            double += 1
    return single, double


def bond(i, j):
    return tuple(sorted((i, j)))


def minor(branches):
    center = 12  # M19
    es = set()
    contracted = []
    for i, branch in enumerate(branches):
        prev = center
        for j, p in enumerate(branch):
            other = p[1] if p[0] == i else p[0]
            # Distinct nodes are directed incidences, ordered by the OTHER rail.
            idx = 3 * i + other - int(other > i)  # M20
            es.add(bond(prev, idx))  # M21
            if j:
                contracted.append((prev, idx))  # M22
            prev = idx
    ends = []
    for i, k in pairs:
        left = 3 * i + k - 1  # M23
        right = 3 * k + i  # M24
        es.add(bond(left, right))  # M25
        ends.extend((left, right))
    need(sorted(ends) == list(range(12)), "twelve distinct incidence points")
    vertices = set(v for e in es for v in e)
    need(len(vertices) == 13 and len(es) == 18, "uncollapsed graph")
    need(len(contracted) == 8, "eight rail contractions")
    name = {x: x for x in vertices}
    for a, b in contracted:
        keep, drop = name[a], name[b]
        need(keep != drop and bond(keep, drop) in es, "contract actual edge")
        def replace(x):
            return keep if x == drop else x  # M26
        name = {x: replace(y) for x, y in name.items()}
        es = {bond(replace(x), replace(y)) for x, y in es if replace(x) != replace(y)}
    vs = sorted(set(name.values()))
    need(len(vs) == 5 and len(es) == 10, "K5 size")
    need(es == set(combinations(vs, 2)), "all ten pairs")
    euler = 3 * len(vs) - 6  # M27
    need(euler == 9 and len(es) > euler, "Euler bound")


def alltests():
    cases = ((6, pairs), (9, pairs[2:] + pairs[:2]), (12, pairs[::-1]))
    total = sum(metric(n, seq) for n, seq in cases)
    a, b = analytical()
    count = 0
    for ordering in permutations(pairs):
        minor([[p for p in ordering if i in p] for i in range(4)])
        count += 1
    # Trimming need not preserve height order. Independently allow all 3! orders on each rail.
    choices = [list(permutations(p for p in pairs if i in p)) for i in range(4)]
    extra = 0
    for branches in product(*choices):
        minor(branches)
        extra += 1
    need((a, b, count, extra) == (144, 360, 720, 1296), "exhaustive case counts")
    return "truncations=6,9,12 restricted_ordered_pairs=%d singles=%d pairs=%d orders=%d local_orders=%d" % (
        total, a, b, count, extra)


# Source perturbations are made in separate real files, not injected at runtime.
# Each match is required to be unique in the selected line.
changes = [
    ("D >> n", "D >> (n + 1)"),
    ("marks[j + 1] - marks[j]", "2 * (marks[j + 1] - marks[j])"),
    ("j % 6", "(j + 1) % 6"),
    ("h * h // D", "2 * h * h // D"),
    ("w - w1", "w"),
    ("D if q % 2 else 0", "0 if q % 2 else D"),
    ("1 if t else -1", "-1 if t else 1"),
    ("t + sign * (D // 2)", "t + sign * (D // 4)"),
    ("D // 2", "D // 4"),
    ("(i + 1) % 4", "(i + 2) % 4"),
    ("rails[i][::-1] if i % 2 else rails[i]", "rails[i]"),
    ('("arm", j, 1)', '("arm", j, 0)'),
    ("val + w", "val + 2 * w"),
    ("8 * L * L", "4 * L * L"),
    ("H << j", "H << (j // 2)"),
    ("2 * L * L", "32 * L * L"),
    ("L * L * (A * A + B * B)", "16 * L * L * (A * A + B * B)"),
    ("(B - A) * A * B", "(A - B) * A * B"),
    ("center = 12", "center = 11"),
    ("int(other > i)", "int(other < i)"),
    ("bond(prev, idx)", "bond(center, idx)"),
    ("(prev, idx)", "(center, idx)"),
    ("3 * i + k - 1", "3 * i + k"),
    ("3 * k + i", "3 * k"),
    ("bond(left, right)", "bond(left, left)"),
    ("keep if x == drop else x", "drop if x == drop else x"),
    ("3 * len(vs) - 6", "2 * len(vs) - 4"),
]


def flags():
    return "%d:%d:%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)


def mutations():
    base = Path(__file__).read_bytes().decode("ascii").splitlines(True)
    options = []
    if sys.flags.dont_write_bytecode:
        options.append("-B")
    if sys.flags.no_site:
        options.append("-S")
    options += ["-O"] * sys.flags.optimize
    results = []
    with tempfile.TemporaryDirectory() as td:
        for i, (old, new) in enumerate(changes, 1):
            tag = "# M%02d" % i
            body = []
            for line in base:
                if line.rstrip().endswith(tag):
                    need(line.count(old) == 1, "ambiguous mutation")
                    line = line.replace(old, new)
                body.append(line)
            need(sum(x != y for x, y in zip(base, body)) == 1, "not a physical one-line change")
            src = Path(td, "mut_%02d.py" % i)
            src.write_bytes("".join(body).encode("ascii"))
            p = subprocess.run([sys.executable] + options + [str(src), "--child", flags()],
                               capture_output=True, check=False, env=os.environ.copy())
            line = p.stdout.decode("ascii").strip()
            prefix = "DETECTED %s " % flags()
            need(p.returncode == 13 and not p.stderr and line.startswith(prefix) and len(line) > len(prefix),
                 "surviving or invalid physical mutation %s: %s %r %r" % (tag, p.returncode, line, p.stderr))
            results.append("%02d:%s" % (i, line[len(prefix):]))
    print("killed=%d diagnostic_sha256=%s" % (
        len(results), hashlib.sha256("\n".join(results).encode("ascii")).hexdigest()))
    for item in results:
        print(item)


def main():
    child = sys.argv[1:2] == ["--child"]
    if child and (len(sys.argv) != 3 or flags() != sys.argv[2]):
        return 14
    try:
        summary = alltests()
        if child:
            print("SURVIVED")
            return 1
        print(summary)
        if sys.argv[1:] == ["--mutate"]:
            mutations()
        elif sys.argv[1:]:
            return 2
    except Mismatch as e:
        print("DETECTED %s %s" % (flags(), e))
        return 13
    return 0


if __name__ == "__main__":
    sys.exit(main())
