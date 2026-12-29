"""Exact checks for a cyclic framework and the eight-vertex tree obstruction."""
import itertools
import os
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def check(condition, message):
    if not condition:
        raise Failure(message)


A = (6, 2, 1, 8, 4)
B = (6, 1, 6, 0, 1)
MODEL = ((0, 9), (1, 3), (2, 3), (3, 6), (3, 8), (3, 9), (4, 6), (5, 8), (7, 8))
FIG = ("12 23 34 45 62 74 84", "12 23 34 45 62 72 78", "12 23 34 45 63 72 84",
       "12 23 34 45 63 74 84", "12 23 34 45 76 73 78", "12 23 34 45 62 73 83",
       "21 26 27 24 43 45 48", "12 23 34 45 63 73 78")


def edges(es):
    return tuple(sorted(tuple(sorted((a, b))) for a, b in es))


def graph(n, es):
    g = [[] for _ in range(n)]
    for a, b in es:
        g[a].append(b)
        g[b].append(a)
    return g


def bfs(g, root):
    ds = {root: 0}
    q = [root]
    for u in q:
        for v in g[u]:
            if v not in ds:
                ds[v] = ds[u] + 1  # m01
                q.append(v)
    return ds


def diam(g):
    return max(max(bfs(g, r).values()) for r in range(len(g)))  # m02


def rooted(g, u, parent):
    children = sorted(rooted(g, v, u) for v in g[u] if v != parent)
    return "(" + "".join(children) + ")"  # m03


def canon(g):
    return min(rooted(g, u, -1) for u in range(len(g)))


def trees8():
    reps = {"()": ()}
    counts = [1]
    for n in range(1, 8):
        nxt = {}
        for es in reps.values():
            for a in range(n):  # m04
                x = es + ((a, n),)
                nxt[canon(graph(n + 1, x))] = x
        reps = nxt
        counts.append(len(reps))
    check(counts == [1, 1, 1, 2, 3, 6, 11, 23], "unlabeled growth")
    return reps


def lift(v, k, d):
    return (v // d) * d + (v % d + k) % d  # m05


def positions():
    return [tuple(T[(j - c) % 5] for c in range(5)) for T in (A, B) for j in range(5)]  # m06


def colours(P):
    G = [[] for _ in range(5)]
    margins = []
    for u, v in itertools.combinations(range(10), 2):
        gap = [abs(x - y) for x, y in zip(P[u], P[v])]  # m07
        w = max(range(5), key=gap.__getitem__)  # m08
        runner = max(gap[j] for j in range(5) if j != w)  # m09
        margins.append(gap[w] - runner)  # m10
        G[w].append((u, v))
    return tuple(map(edges, G)), margins


def lap(n, es):
    L = [[0] * n for _ in range(n)]
    for u, v in es:
        L[u][u] += 1  # m11
        L[v][v] += 1  # m12
        L[u][v] -= 1  # m13
        L[v][u] -= 1  # m14
    return L


def shifted(L, p, q):
    return [[q * z - p * (i == j) for j, z in enumerate(row)] for i, row in enumerate(L)]  # m15


def det(A):
    n = len(A)
    if n == 0:
        return 1
    a = [r[:] for r in A]
    denom = 1
    sign = 1
    for k in range(n - 1):
        j = next((i for i in range(k, n) if a[i][k]), None)
        if j is None:
            return 0
        if j != k:
            a[k], a[j] = a[j], a[k]
            sign = -sign  # m16
        pivot = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                val = pivot * a[i][j] - a[i][k] * a[k][j]  # m17
                check(denom and val % denom == 0, "fraction-free elimination")
                a[i][j] = val // denom
        denom = pivot
    return sign * a[-1][-1]  # m18


def chain(L, p, q):
    D = shifted(L, p, q)
    return tuple(det([r[:j] for r in D[:j]]) for j in range(len(D) + 1))


def below(seq):
    check(all(seq), "no zero leading minor")
    return sum(a * b < 0 for a, b in zip(seq, seq[1:]))  # m19


def coeff(f, i):
    return f[i] if 0 <= i < len(f) else 0


def mul(f, g):
    h = [0] * (len(f) + len(g) - 1)
    for i, x in enumerate(f):
        for j, y in enumerate(g):
            h[i + j] += x * y  # m20
    return h


def minus(f, g):
    return [coeff(f, i) - coeff(g, i) for i in range(max(len(f), len(g)))]  # m21


def cp(g, u, prev):
    # f=det(xI-L) on the rooted subtree; h deletes its root without changing degrees.
    children = [cp(g, v, u) for v in g[u] if v != prev]
    h = [1]
    for f0, _ in children:
        h = mul(h, f0)
    f = mul([-len(g[u]), 1], h)  # m22
    for i, (_, h0) in enumerate(children):
        term = h0
        for j, (f0, _) in enumerate(children):
            if i != j:
                term = mul(term, f0)
        f = minus(f, term)  # m23
    return f, h


def evaluate(f, x):
    v = 0
    for c in reversed(f):
        v = x * v + c  # m24
    return v


def bistar(d):
    leaves = [(0, j) for j in range(2, d + 1)]
    return [(0, 1)] + leaves + [(1, j) for j in range(d + 1, 2 * d)]  # m25


def bistar_cp(d):
    f = mul([0, 1], mul([-d, 1], [2, -(d + 2), 1]))  # m26
    for _ in range(2 * d - 4):
        f = mul(f, [-1, 1])
    return f


def figure():
    es = [edges((int(s[0]) - 1, int(s[1]) - 1) for s in row.split()) for row in FIG]
    gs = [graph(8, e) for e in es]
    keys = [canon(g) for g in gs]
    check(len(set(keys)) == 8, "figure distinct")
    check([diam(g) for g in gs] == [4, 5, 4, 4, 4, 4, 3, 4], "figure diameters")
    check(keys[6] == canon(graph(8, bistar(4))), "H7 is T4")
    for i, (g, e) in enumerate(zip(gs, es)):
        lo = (237, 253, 267, 288, 306, 318, 354, 381)[i]
        hi = (240, 255, 269, 290, 308, 321, 356, 383)[i]
        L = lap(8, e)
        check(below(chain(L, lo, 1000)) == 1 and below(chain(L, hi, 1000)) >= 2, "figure interval")
    return keys


def check_lower_framework(d):
    # The two points in each antipodal pair have opposite signs.
    axes = [[4 if i == j else (1 if i < j else -1) for j in range(d)] for i in range(d)]
    pts = [tuple(s * x for x in axes[i]) for i in range(d) for s in [1, -1]]
    parts = [[] for _ in range(d)]
    for u, v in itertools.combinations(range(2 * d), 2):
        gaps = [abs(x - y) for x, y in zip(pts[u], pts[v])]
        m = max(gaps)
        check(gaps.count(m) == 1, "strict double star coordinates")
        parts[gaps.index(m)].append((u, v))
    wanted = canon(graph(2 * d, bistar(d)))
    for e in parts:
        g = graph(2 * d, e)
        check(len(e) == 2 * d - 1 and len(bfs(g, 0)) == 2 * d, "double star spanning")
        check(canon(g) == wanted, "realized double star")


def check_four():
    keys = figure()
    reps = trees8()
    candidates = set()
    count = 0
    for k, e in reps.items():
        g = graph(8, e)
        if max(map(len, g)) <= 4:  # m27
            count += 1
            if below(chain(lap(8, e), 1, 3)) == 1:  # m28
                candidates.add(k)
    check(candidates == {keys[6], keys[7]}, "all eight-vertex trees filtered")
    g = graph(8, reps[keys[7]])
    c = next(v for v in range(8) if len(g[v]) == 4)
    leafslots = sum(len(g[v]) == 1 for v in g[c])  # m29
    total = 4 * leafslots
    needed = len(list(itertools.combinations(range(4), 2)))
    check(total == 4 and needed == 6 and total < needed, "center budget")
    return count


def check_five():
    G, margins = colours(positions())
    check(len(margins) == 45 and min(margins) == 1, "strict dominance")
    check(G[0] == MODEL, "base colour")
    for k, e in enumerate(G):
        expect = edges((lift(u, k, 5), lift(v, k, 5)) for u, v in MODEL)
        check(e == expect and len(e) == 9 and len(bfs(graph(10, e), 0)) == 10, "translates and trees")
    check(len(set().union(*G)) == 45, "edge partition")
    L = lap(10, MODEL)
    S = chain(L, 3, 10)
    check(S == (1, 7, 49, 343, 6321, 44247, 309729, -840007, -5880049, -22693223, -11414991), "minors")
    check(below(S) == 1, "Fiedler lower bound")
    f = cp(graph(10, MODEL), 0, -1)[0]
    want = mul([0, 1], mul([1, -2, 1], mul([1, -3, 1], [-10, 57, -95, 56, -13, 1])))
    check(f == want, "factorization")
    for x in range(-2, 11):
        check(evaluate(f, x) == det(shifted(L, x, 1)), "characteristic determinant")
    for d in range(2, 11):
        check_lower_framework(d)
        check(cp(graph(2 * d, bistar(d)), 0, -1)[0] == bistar_cp(d), "double star polynomial")
    q = 10
    p = 3
    quad = p * p - 7 * p * q + 2 * q * q  # m30
    check(quad == -1 and below(chain(lap(10, bistar(5)), 3, 10)) == 2, "T5 upper bound")
    check(det([[0, 2], [3, 0]]) == -6, "pivot sign")
    return min(margins)


# Each replacement changes one executable mathematical line, not an expected answer.
MUT = (
    ("ds[u] + 1", "ds[u] + 2"), ("return max(max", "return min(max"),
    ('"(" + "".join(children) + ")"', 'str(len(children))'), ("range(n):", "range(n - 1):"),
    ("v % d + k", "v % d - k"), ("j - c", "j + c"), ("abs(x - y)", "abs(x + y)"),
    ("w = max", "w = min"), ("runner = max", "runner = min"), ("gap[w] - runner", "gap[w] + runner"),
    ("+= 1", "+= 2"), ("+= 1", "+= 2"), ("-= 1", "-= 2"), ("-= 1", "-= 2"),
    ("q * z - p", "q * z + p"), ("sign = -sign", "sign = sign"), ("a[i][j] - a[i][k]", "a[i][j] + a[i][k]"),
    ("sign * a[-1][-1]", "-sign * a[-1][-1]"), ("a * b < 0", "a * b > 0"), ("+= x * y", "-= x * y"),
    ("coeff(f, i) - coeff(g, i)", "coeff(f, i) + coeff(g, i)"), ("-len(g[u])", "len(g[u])"),
    ("minus(f, term)", "minus(term, f)"), ("x * v + c", "x * v - c"),
    ("range(d + 1, 2 * d)", "range(d + 2, 2 * d)"), ("-(d + 2)", "-(d + 1)"),
    ("<= 4", "< 4"), ("== 1:", "== 2:"), ("len(g[v]) == 1", "len(g[v]) == 2"),
    ("7 * p * q", "6 * p * q"),
)


def core():
    n = check_four()
    m = check_five()
    print("K8: %d eligible unlabeled trees; two above 1/3; H8 packing budget 4 < 6." % n)
    print("K10: 45 strict colours; minimum gap %d; five copies of the certified nine-edge tree." % m)
    print("At 3/10: witness inertia (1 negative,9 positive); double star (2 negative,8 positive).")


def mutate():
    with open(__file__, encoding="ascii", newline="") as f:
        lines = f.readlines()
    with tempfile.TemporaryDirectory() as d:
        for j, (a, b) in enumerate(MUT, 1):
            tag = "# m%02d" % j
            idx = [i for i, l in enumerate(lines) if l.rstrip().endswith(tag)]
            check(len(idx) == 1 and lines[idx[0]].count(a) == 1, "mutation source %d" % j)
            copy = lines[:]
            copy[idx[0]] = copy[idx[0]].replace(a, b)
            path = os.path.join(d, "case%02d.py" % j)
            with open(path, "w", encoding="ascii", newline="\n") as f:
                f.writelines(copy)
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [path]
            p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=40)
            check(p.returncode == 2 and p.stderr.startswith(b"REJECT: "), "mutation survived/crashed %d" % j)
    print("Mathematical single-line mutations rejected in fresh subprocesses: %d/%d." % (len(MUT), len(MUT)))


if __name__ == "__main__":
    try:
        core()
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        else:
            check(not sys.argv[1:], "usage: [--mutate]")
    except Failure as ex:
        print("REJECT: " + str(ex), file=sys.stderr)
        sys.exit(2)
