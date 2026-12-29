"""Integer checks on the four-rail obstruction; offline CPython 3.9+, no dependencies."""

import base64
from collections import Counter, defaultdict
from functools import lru_cache
import heapq
import itertools
from pathlib import Path
import os
import subprocess
import sys
import tempfile
import zlib

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

PAIRS = tuple(itertools.combinations(range(4), 2))
CERT = (
    b'c-oDUi*AE33`JX;l&&o_yaItj{{Js$$9WBH(xhYK+&C8p0eS@DHF(-wD8sPQg7nZbWzo4|$eF++Bg>SNoBA+iankb)q73XHS&)9V'
    b'^$nt&j)$4OD0R7%qMW}(rcI<<mk#-wafb4~WplWDG(X)X+$eqjHcy+rb5UbES`K)4#2a=d%<C9Y?i&-P@cPB`T!`c(`(6XI1fp?1'
    b'8e=(vkKdE`#t!j|eR$~|TwQon*e$D1SUopHyTxa9X}ZHFYU2Z}bNo0T_H;jT<TH5JqmPqoatZsz`-6w7`-S_ggNji%v&0&n7HTfA'
    b'?)_TNs&4z)L49C7Io>2jQk&7Z>Pv4Q)W*`Xv$X8ik9zmhvR9A69I$S%?$B7#;Jt&{Vc95?>oB|OrKbaKJv^q6)y!a#NheB$+ETw{'
    b'^joDOr~c|Zk(?8yj&X*P|D2Mymz*a2by_u_3CCwouJKBL9|c^GMAW_kmNPh+'
)


class Failure(Exception):
    pass


def need(condition, name):
    if not condition:
        raise Failure(name)


def point(i, h, scale):
    if h == 0:
        return (-1, 0)
    if h == scale:
        return (-1, scale)
    return (i, h)


def create(N):
    scale = 1 << (2 * N)
    levels = [scale >> n for n in range(1, N + 1)]
    stops = sorted([0, scale] + levels)
    edges = []
    for i in range(4):
        for lo, hi in zip(stops, stops[1:]):
            edges.append((point(i, lo, scale), point(i, hi, scale), hi - lo))
    for n, h in enumerate(levels):
        i, j = PAIRS[n % 6]  # construction
        w = (h * h) // scale
        edges.append(((i, h), (j, h), w))
    return scale, levels, stops, edges


def dijkstra(graph, src):
    best = {src: 0}
    todo = [(0, src)]
    while todo:
        d, u = heapq.heappop(todo)
        if d != best[u]:
            continue
        for v, w in graph[u]:
            nd = d + w
            if v not in best or nd < best[v]:
                best[v] = nd
                heapq.heappush(todo, (nd, v))
    return best


def metric(N):
    scale, levels, stops, edges = create(N)
    need(scale == 4 ** N, "denominator of squared dyadic level")
    need(levels == [2 ** (2 * N - n) for n in range(1, N + 1)], "all heights")
    graph = defaultdict(list)
    for u, v, w in edges:
        need(w > 0, "strictly positive segment costs")
        need(abs(u[1] - v[1]) <= w, "height potential")
        graph[u].append((v, w))
        graph[v].append((u, w))  # reverse
    need(len(graph) == 4 * N + 2, "four rails and two poles")
    need(len(edges) == 5 * N + 4, "vertical edges plus jumps")
    dist = {u: dijkstra(graph, u) for u in graph}
    for u in graph:
        need(len(dist[u]) == len(graph), "all pairs connected")
        need(dist[u][u] == 0, "diagonal")
        for v in graph:
            need(dist[u][v] == dist[v][u], "symmetry")
    checks = 0
    for i in range(4):
        for lo, hi in itertools.combinations(stops, 2):
            actual = dist[point(i, lo, scale)][point(i, hi, scale)]
            need(actual == hi - lo, "each side globally isometric")
            checks += 1
    for n, h in enumerate(levels):
        i, j = PAIRS[n % 6]
        w = dist[(i, h)][(j, h)]
        need(w * scale == h * h, "the actual shortcut metric, not inner distance")
        rest = set(range(4)) - {i, j}
        for k in rest:
            for rail in (i, j):
                clearance = min(dist[(rail, h)][point(k, z, scale)] for z in stops)
                need(2 * clearance >= h, "clearance across both remaining arcs")
        need(2 * h > w, "each witness differs from the length metric")
    return checks, dist


def augmented():
    scale, levels, stops, edges = create(6)
    graph = defaultdict(list)
    for u, v, w in edges:
        graph[u].append((v, w))
        graph[v].append((u, w))
    vertices = [(10 + k, -scale if k % 2 == 0 else 2 * scale) for k in range(4)]
    deg = Counter()
    for i in range(4):
        start, end = vertices[i], vertices[(i + 1) % 4]
        rail = list(stops) if i % 2 == 0 else list(reversed(stops))
        chain = [start] + [point(i, h, scale) for h in rail] + [end]
        for u, v in ((chain[0], chain[1]), (chain[-2], chain[-1])):
            graph[u].append((v, scale))
            graph[v].append((u, scale))
            deg[start if u == start else end] += 1
        signed = [v[1] - u[1] for u, v in zip(chain, chain[1:])]
        need(sum(abs(d) for d in signed) == 3 * scale, "three-unit side length")
        need(abs(sum(signed)) == 3 * scale, "entire side attains height change")
    need(sorted(deg.values()) == [2] * 4, "four distinct degree-two corners")
    for i, src in enumerate(vertices):
        dst = vertices[(i + 1) % 4]
        need(dijkstra(graph, src)[dst] == 3 * scale, "distinct corner distances")


def obstruction():
    count = 0
    for L in (1, 2, 3, 7, 16, 37, 256):
        start = (8 * L * L).bit_length()
        scale = 1 << (2 * (start + 6))
        heights = [scale >> n for n in range(start, start + 6)]
        pairs = [PAIRS[(n - 1) % 6] for n in range(start, start + 6)]
        need(set(pairs) == set(PAIRS), "every cyclic rotation designates six pairs")
        need(len(heights) == 6, "six geometric measurements per block")
        for h in heights:
            need(8 * L * L * h < scale, "short-segment threshold")
            need(2 * L * L * h * h < h * scale, "connector avoids other arms")
        for h, k in itertools.combinations(heights, 2):
            need(h >= 2 * k, "separated levels")
            gap = (h - k) * scale
            budget = L * L * (h * h + k * k)
            need(budget < gap, "disjoint completed segments")
            count += 1
        centers = {i: [] for i in range(4)}
        edges = []
        for z, (i, j) in enumerate(pairs):
            a, b = (i, z), (j, z)
            centers[i].append(a)
            centers[j].append(b)
            edges.append((a, b))
        root = (-1, -1)
        for i, vertices in centers.items():
            need(len(vertices) == 3, "three contacts along each arc")
            edges.extend(zip(vertices, vertices[1:]))
            edges.append((root, vertices[0]))
        # Model the contraction along each rail. The order of its three contacts is immaterial.
        quot = {tuple(sorted((a[0], b[0]))) for a, b in edges if a[0] != b[0]}
        need(quot == set(itertools.combinations(range(-1, 4), 2)), "K5 minor")
        need(len(quot) > 3 * 5 - 6, "Euler bound")
    need(count == 105, "seven complete six-pair gap tables")
    return count


# K3,3 branch-corner exact LP infeasibility check. A row is length(chosen) - length(rival).
BIP = tuple(itertools.product(range(3), range(3, 6)))


def edge(i, j):
    return BIP.index(tuple(sorted((i, j))))


def paths(i, j, p):
    if i == j:
        yield p
        return
    for k in range(6):
        if (i < 3) != (k < 3) and k not in p:
            yield from paths(k, j, p + (k,))


@lru_cache(None)
def info(p):
    ed = tuple(edge(i, j) for i, j in zip(p, p[1:]))
    mask = sum(1 << x for x in ed)
    deps = [(edge(p[i], p[i + 3]), ed[i:i + 3]) for i in range(len(p) - 3)]
    return ed, mask, deps


def dag(pp):
    larger = [set() for _ in BIP]
    for p in pp:
        for dest, others in info(p)[2]:
            larger[dest].update(others)
    for k in range(9):
        for i in range(9):
            if k in larger[i]:
                larger[i].update(larger[k])
    return not any(i in larger[i] for i in range(9))


def branch():
    perms = itertools.permutations
    gs = [g for a in perms(range(3)) for b in perms(range(3, 6)) for g in (a + b, b + a)]
    corners = {p for p in itertools.product(range(6), repeat=4) if all(p[i] != p[i - 1] for i in range(4))}
    reps = []
    while corners:
        p = min(corners)
        reps.append(p)
        for s in (p, p[::-1]):
            for t in range(4):
                for g in gs:
                    corners.discard(tuple(g[v] for v in (s + s)[t:t + 4]))
    need(len(reps) == 8, "corner orbits")
    pl = {(i, j): list(paths(i, j, (i,))) for i in range(6) for j in range(6)}
    cert = iter(zlib.decompress(base64.b85decode(CERT)))
    total = covered = surviving = 0
    for rep in reps:
        matches = tuple(zip(rep, rep[1:] + rep[:1]))
        for pp in itertools.product(*(pl[q] for q in matches)):
            total += 1
            a, b, c, d = (info(p)[1] for p in pp)
            if a | b | c | d != 511:
                continue
            covered += 1
            if not dag(pp):
                continue
            surviving += 1
            rows = set()
            for p in pp:
                for q in pl[(p[0], p[-1])]:
                    row = tuple(int(i in info(p)[0]) - int(i in info(q)[0]) for i in range(9))
                    if any(row):
                        rows.add(row)
            rows = sorted(rows)
            picks = [next(cert) for _ in range(next(cert))]
            need(picks and max(picks) < len(rows), "indices of LP dual certificate")
            witness = [sum(rows[j][i] for j in picks) for i in range(9)]
            need(min(witness) >= 0 and max(witness) > 0, "strict positive-weight contradiction")
    need(next(cert, None) is None, "no unused LP certificates")
    need((total, covered, surviving) == (52488, 10152, 380), "entire branch search")
    return (total, covered, surviving)


def run():
    metrics = [metric(n) for n in (6, 12, 18)]
    need([len(dist) for _, dist in metrics] == [26, 50, 74], "metric samples")
    augmented()
    n = obstruction()
    q = branch()
    print("Four-rail heights: 6,12,18. Same-rail pairs: %d. Connector separations: %d." %
          (sum(c for c, _ in metrics), n))
    print("K3,3 with branch corners: tuples=%d, covers=%d, LP certificates=%d." % q)
    print("Finite checks passed. The infinite obstruction is proved in the manuscript.")


# Each replacement changes one mathematical line in an on-disk child program.
MUTATIONS = [
    ('1 << (2 * N)',
     '1 << N'),
    ('scale >> n for n in range(1, N + 1)',
     'scale >> (n + 1) for n in range(1, N + 1)'),
    ('return (-1, scale)',
     'return (i, scale)'),
    ('return (-1, 0)',
     'return (i, 0)'),
    ('hi - lo))',
     'hi + lo))'),
    ('i, j = PAIRS[n % 6]  # construction',
     'i, j = PAIRS[(n + 1) % 6]  # construction'),
    ('(h * h) // scale',
     'h'),
    ('nd = d + w',
     'nd = max(d, w)'),
    ('if d != best[u]:',
     'if d == best[u]:'),
    ('graph[v].append((u, w))  # reverse',
     'graph[v].append((u, 2 * w))  # reverse'),
    ('rest = set(range(4)) - {i, j}',
     'rest = set(range(4)) - {j}'),
    ('start, end = vertices[i], vertices[(i + 1) % 4]',
     'start, end = vertices[i], vertices[(i + 2) % 4]'),
    ('if i % 2 == 0 else list(reversed(stops))',
     'if i % 2 == 1 else list(reversed(stops))'),
    ('-scale if k % 2 == 0',
     '0 if k % 2 == 0'),
    ('else 2 * scale) for k',
     'else 3 * scale) for k'),
    ('v[1] - u[1] for u, v in zip(chain',
     'v[1] + u[1] for u, v in zip(chain'),
    ('graph[u].append((v, scale))',
     'graph[u].append((v, scale // 2))'),
    ('graph[v].append((u, scale))',
     'graph[v].append((u, scale // 2))'),
    ('(8 * L * L).bit_length()',
     '(L * L).bit_length()'),
    ('heights = [scale >> n for n in range(start, start + 6)]',
     'heights = [scale >> n for n in range(start, start + 5)]'),
    ('PAIRS[(n - 1) % 6]',
     'PAIRS[(2 * n - 1) % 6]'),
    ('gap = (h - k) * scale',
     'gap = (k - h) * scale'),
    ('budget = L * L * (h * h + k * k)',
     'budget = L * L * (h + k) * scale'),
    ('for h, k in itertools.combinations(heights, 2):',
     'for h, k in zip(heights, heights[1:]):'),
    ('centers[j].append(b)',
     'centers[i].append(b)'),
    ('edges.append((a, b))',
     'edges.append((a, a))'),
    ('edges.append((root, vertices[0]))',
     'edges.append((vertices[-1], vertices[0]))'),
    ('if a[0] != b[0]}',
     'if a[0] == b[0]}'),
    ('witness = [sum(rows[j][i]',
     'witness = [-sum(rows[j][i]'),
    ('if a | b | c | d != 511:',
     'if a | b | c | d != 1023:'),
]


def mutate():
    content = Path(__file__).read_bytes().decode("ascii")
    algorithm, suffix = content.split("# Each replacement", 1)
    flags = ["-B", "-S"] + ["-O"] * sys.flags.optimize
    expected = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    need(expected[:2] == (1, 1), "run --mutate with -B -S")
    env = dict(os.environ, FOUR_RAIL_EXPECT=",".join(map(str, expected)))
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(MUTATIONS, 1):
            need(algorithm.count(old) == 1, "unique physical edit %d" % i)
            buf = algorithm.replace(old, new) + "# Each replacement" + suffix
            path = Path(tmp).joinpath("mutant_%02d.py" % i)
            path.write_bytes(buf.encode("ascii"))
            proc = subprocess.run([sys.executable] + flags + [str(path)], env=env, capture_output=True)
            need(proc.returncode == 13, "mutation %d survived or crashed: %s" % (i, proc.stderr[:70]))
            need(not proc.stdout and proc.stderr.startswith(b"math check: "), "controlled death %d" % i)
    print("Physical mathematical mutants killed with exit 13 and diagnostic: %d/%d." %
          (len(MUTATIONS), len(MUTATIONS)))


if __name__ == "__main__":
    try:
        flag_tuple = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if "FOUR_RAIL_EXPECT" in os.environ:
            if os.environ["FOUR_RAIL_EXPECT"] != ",".join(map(str, flag_tuple)):
                sys.exit(17)
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        elif not sys.argv[1:]:
            run()
        else:
            sys.exit(2)
    except Failure as err:
        print("math check: " + str(err), file=sys.stderr)
        sys.exit(13)
