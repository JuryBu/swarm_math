"""Finite, exact replay for the parallel chip-firing period theorem."""
import hashlib
import itertools
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(test, label):
    if not test:
        raise ValueError(label)


def graph(n, edges):
    mat = [[0] * n for _ in range(n)]
    for i, j in edges:
        mat[i][j] += 1
    deg = tuple(map(sum, mat))
    return tuple(map(tuple, mat)), deg


def step(g, x):
    a, d = g
    f = tuple(b >= m for b, m in zip(x, d))
    return tuple(x[j] - d[j] * f[j] + sum(a[i][j] for i in range(len(d)) if f[i]) for j in range(len(d)))


def odo(g, x, h):
    a, d = g
    def val(v):
        if d[v] == 0:
            return h[v] + 1
        inc = sum(a[u][v] * h[u] for u in range(len(d)))
        budget = (x[v] + inc) // d[v]
        return min(h[v] + 1, budget)
    return tuple(map(val, range(len(d))))


def lap(g):
    a, d = g
    return [[(d[i] if i == j else 0) - a[j][i] for j in range(len(d))] for i in range(len(d))]


def det(a):
    if len(a) == 0:
        return 1
    return sum((-1)**j * k * det([r[:j] + r[j+1:] for r in a[1:]]) for j, k in enumerate(a[0]) if k)


def primitive(g):
    l = lap(g)
    t = [det([r[:j]+r[j+1:] for i, r in enumerate(l) if i != j]) for j in range(len(l))]
    f = math.gcd(*t)
    return tuple(b // f for b in t)


def comps(n, c):
    if n == 1:
        yield (c,)
        return
    for k in range(c + 1):
        for t in comps(n-1, c-k):
            yield (k,) + t


def periods(g, c):
    n = len(g[1])
    seen, result = set(), set()
    for x in comps(n, c):
        if x in seen:
            continue
        idx = {}
        while x not in seen and x not in idx:
            check(sum(x) == c and min(x) >= 0, "transition domain")
            idx[x] = len(idx)
            x = step(g, x)
        if x in idx:
            result.add(len(idx) - idx[x])
        seen.update(idx)
    check(len(seen) == math.comb(c+n-1, n-1), "composition coverage")
    return tuple(sorted(result))


def cycle(n):
    return [(i, (i+1) % n) for i in range(n)]


def tour(n):
    return [(i, j) if j == i+1 else (j, i) for i in range(n) for j in range(i+1, n)]


def reservoir():
    e = cycle(4) + [(i, j) for i in range(4) for j in (4, 5)]
    return graph(6, e + [(4, 0), (4, 1), (5, 2), (5, 3)])


def flood(g):
    q = primitive(g)
    p = max(q)
    x = tuple(p*d for d in g[1])
    h = (0,) * len(q)
    old = h
    hit = False
    for k in range(1000):
        for t in range(p):
            h = odo(g, x, h)
        diff = tuple(b-a for a, b in zip(old, h))
        check(all(e >= f for e, f in zip(diff, q)), "block subsolution")
        if diff == q:
            hit = True
            break
        old = h
    check(hit, "exact primitive block")
    return q


def orbit(g, x, p):
    states = []
    for k in range(p):
        check(x not in states, "least period witness")
        states.append(x)
        x = step(g, x)
    check(x == states[0], "state return")
    return states


def deviations(g, initial, p):
    # For the four ring coordinates, (3I-shift)^(-1) has denominator 80.
    x = initial
    ring = x[:4]
    shifts = [sum(3**(3-j)*ring[(i-j) % 4] for j in range(4)) for i in range(4)]
    counts = [0]*4
    for t in range(p+1):
        dev = [80*counts[i] - 40*t - shifts[i] for i in range(4)]
        restored = [dev[(i-1) % 4] - 3*dev[i] for i in range(4)]
        check(restored == [80*b for b in x[:4]], "subcritical mass recovery")
        check(all(-240 < b <= 0 for b in dev), "grounded minimum and maximum")
        counts = [a + int(b >= 3) for a, b in zip(counts, x)]
        x = step(g, x)


def basics():
    edges = [(0, 0), (0, 1), (0, 1), (1, 2)]
    g = graph(3, edges)
    check(g[1] == (3, 1, 0), "degrees")
    check(step(g, (3, 1, 9)) == (1, 2, 10), "simultaneous threshold and sink")
    check(step(g, (2, 0, 0)) == (2, 0, 0), "waiting")
    for x in comps(3, 7):
        h = (0, 0, 0)
        state = x
        for t in range(8):
            f = tuple(int(b >= d) for b, d in zip(state, g[1]))
            nxt = tuple(k+i for k, i in zip(h, f))
            check(odo(g, x, h) == nxt, "odometer versus exact edge flow")
            state = step(g, state)
            h = nxt
    check(det([]) == 1 and det([[2, 3], [7, 11]]) == 1, "signed determinant")
    check(set(comps(2, 2)) == {(0, 2), (1, 1), (2, 0)}, "weak compositions")
    check(periods(graph(2, cycle(2)), 1) == (2,), "isolated two-cycle period")
    check(periods(graph(2, []), 2) == (1,), "sink periods")
    s = graph(3, [(0, 1), (0, 2), (1, 0), (2, 1)])
    check(primitive(s) == (1, 2, 1), "primitive balance")
    check(flood(s) == (1, 2, 1), "asymmetric saturation")
    h = reservoir()
    check(flood(h) == (1, 1, 1, 1, 2, 2), "two bottlenecks")
    check(flood(graph(4, tour(4))) == (3, 4, 2, 1), "four vertex tournament")
    check(max(flood(graph(5, tour(5)))) == 17, "five vertex tournament")
    check(flood(graph(2, [(0, 1)]*2 + [(1, 0)]*2)) == (1, 1), "cofactor normalization")
    for c in (16, 17, 200, 10003):
        for ring, p in [((2, 4, 2, 4), 2), ((1, 3, 4, 2), 4)]:
            x = ring + (c-sum(ring)-2, 2)
            states = orbit(h, x, p)
            deviations(h, x, p)
            check(all(y[4:] == x[4:] for y in states), "reservoir flux")
            check(all(sum(b >= 3 for b in y[:4]) == 2 for y in states), "two ring firings")
    check(lap(s) == [[2, -1, 0], [-1, 1, -1], [-1, 0, 1]], "column Laplacian")


def packet(s):
    return tuple(tuple(map(int, item.split(','))) for item in s.split())


def verify():
    basics()
    named = [
        (graph(2, cycle(2)), "1 2 " + "1 "*11),
        (graph(3, [(0, 1), (0, 2), (1, 0), (2, 1)]), "1 1 3 " + "2 "*10),
        (graph(4, [(0, 1), (0, 2), (2, 3), (3, 2)]), "1 " + "1,2 "*12),
        (graph(4, tour(4)), "1 1 1 7 5 " + "4 "*8),
        (graph(5, tour(5)), "1 "*6 + "21 18 " + "17 "*5),
        (graph(6, cycle(4) + [(0, 4), (4, 5), (5, 0)]), "1 1 4 3 2,4 3 4 " + "1 "*6),
        (reservoir(), "1 "*7 + "1,6,8 1,4,5,6,7 1,4,5,6 1,3,4,5,7 3,4,7 2,3,5,8 2,3,5 2,3,4,5,7 2,4,7 " + "2,4 "*3)
    ]
    rows = []
    for n in (2, 3):
        arcs = [(i, j) for i in range(n) for j in range(n) if i != j]
        for mask in range(1 << len(arcs)):
            g = graph(n, [e for i, e in enumerate(arcs) if (mask >> i) & 1])
            for c in range(7):
                ps = periods(g, c)
                rows.append("%d:%d:%d:" % (n, mask, c) + ",".join(map(str, ps)))
    data = ("\n".join(rows)+"\n").encode("ascii")
    check(len(rows) == 476, "number of labelled graph and mass pairs")
    check(hashlib.sha256(data).hexdigest() == "68dac01d9a6d1145ae27359054139c079d7613d484672c0c3a24b795b978267f",
          "independent exhaustive digest")
    count = 0
    for g, s in named:
        for c, ps in enumerate(packet(s)):
            check(periods(g, c) == ps, "complete named graph spectrum")
            count += math.comb(c+len(g[1])-1, len(g[1])-1)
    print("labelled graph/mass pairs=476; exact states=5488")
    print("named graph/mass pairs=97; exact states=%d" % count)
    print("primitive blocks, coupled clocks, sinks, loops and parallel arcs: verified")


# Each operator changes an actual computation, not its reference answer.
EDITS = (
    ("3**(3-j)*ring", "3**j*ring"),
    ("80*counts[i] - 40*t", "80*counts[i] - 39*t"),
    ("dev[(i-1) % 4] - 3*dev[i]", "dev[(i+1) % 4] - 3*dev[i]"),
    ("mat[i][j] += 1", "mat[j][i] += 1"),
    ("mat[i][j] += 1", "mat[i][j] = 1"),
    ("b >= m for", "b > m for"),
    ("d[j] * f[j]", "d[j] * int(not f[j])"),
    ("a[i][j] for i", "a[j][i] for i"),
    ("if f[i])", "if not f[i])"),
    ("return h[v] + 1", "return h[v]"),
    ("a[u][v] * h[u]", "a[v][u] * h[u]"),
    ("x[v] + inc", "x[v] - inc"),
    ("// d[v]", "// (d[v]+1)"),
    ("min(h[v] + 1, budget)", "min(h[v] + 2, budget)"),
    ("min(h[v] + 1, budget)", "max(h[v] + 1, budget)"),
    ("d[i] if i == j", "d[i]+1 if i == j"),
    ("- a[j][i] for j", "- a[i][j] for j"),
    ("return 1", "return 0"),
    ("(-1)**j * k", "1**j * k"),
    ("b // f for b", "b for b"),
    ("yield (c,)", "yield (0,)"),
    ("range(c + 1)", "range(c)"),
    ("comps(n-1, c-k)", "comps(n-1, c)"),
    ("len(idx) - idx[x]", "len(idx) + 1 - idx[x]"),
    ("if x in idx:", "if x in idx and len(idx) == 0:"),
    ("(i+1) % n", "(i+2) % n"),
    ("j == i+1", "j == i+2"),
    ("p = max(q)", "p = min(q)"),
    ("range(p):", "range(p-1):"),
    ("b-a for a, b", "a-b for a, b"),
    ("e >= f for e", "e > f for e"),
    ("if diff == q:", "if diff == old:"),
    ("(5, 2), (5, 3)", "(5, 2), (4, 3)"),
)


def mutate():
    s = Path(__file__).read_bytes().decode("ascii")
    delim = "# Each operator"
    body, sep, tests = s.partition(delim)
    flags = (["-B"] if sys.dont_write_bytecode else []) + (["-S"] if sys.flags.no_site else [])
    if sys.flags.optimize:
        flags.append("-" + "O"*sys.flags.optimize)
    signature = "%d,%d,%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    with tempfile.TemporaryDirectory(prefix="period-firings-") as tmp:
        p = Path(tmp).joinpath("changed.py")
        for i, (u, v) in enumerate(EDITS):
            # The range(p) mutation is intentionally local to the flooding loop.
            if u == "range(p):":
                u, v = "for t in range(p):", "for t in range(p-1):"
            check(body.count(u) == 1, "unique operator %d" % (i+1))
            p.write_bytes((body.replace(u, v, 1) + sep + tests).encode("ascii"))
            run = subprocess.run([sys.executable, *flags, str(p), "--child", signature], capture_output=True,
                                 timeout=60, env=os.environ.copy())
            check(run.returncode == 7 and run.stdout.startswith(b"REJECT:") and not run.stderr,
                  "mutation not numerically rejected: %d %r %r" % (i+1, run.stdout, run.stderr))
    print("single-line physical mutations killed=%d/%d" % (len(EDITS), len(EDITS)))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        elif len(sys.argv) == 3 and sys.argv[1] == "--child":
            got = "%d,%d,%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
            if got != sys.argv[2]:
                sys.exit(8)
            verify()
        elif not sys.argv[1:]:
            verify()
        else:
            sys.exit(2)
    except ValueError as err:
        print("REJECT:", err)
        sys.exit(7)
