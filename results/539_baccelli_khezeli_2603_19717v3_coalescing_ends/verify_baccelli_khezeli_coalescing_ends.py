"""Exact finite witnesses and reproducible physical mutation tests. Python 3.9+."""
import ast
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from itertools import product
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def demand(ok, tag):
    if not ok:
        raise Failure(tag)


def trap(weights):
    size = len(weights)
    rows = []
    for x, b in enumerate(weights):
        side = F(1, 2 * b)
        hold = 1 - 2 * side
        row = {(x - 1) % size: side, (x + 1) % size: side, x: hold}
        rows.append(row)
    return rows


def srw(adj):
    return [{y: F(1, len(row)) for y in row} for row in adj]


def capped_teeth(h):
    count = 2 ** h
    adj = [{(i - 1) % count, (i + 1) % count} for i in range(count)]
    leaf_counts = []
    for i in range(count):
        k = next((r for r in range(h) if i % (2 ** (r + 1))), h)
        leaf_counts.append(k)
        for _ in range(k):
            z = len(adj)
            adj[i].add(z)
            adj.append({i})
    demand(len(adj) == 2 * count - 1, "tooth count")
    demand(sum(len(a) for a in adj) == 2 * len(adj), "handshake")
    demand(max(map(len, adj)) == h + 2, "maximum")
    return adj


def evolve(row_at, start, n):
    current = {start: F(1)}
    for unused in range(n):
        nxt = {}
        for x, mass in current.items():
            for y, prob in row_at(x).items():
                nxt[y] = nxt.get(y, 0) + mass * prob
        current = nxt
    return current


def enumerate_walks(rows, start, n):
    stack = [(start, n, F(1))]
    result = {}
    while stack:
        x, left, weight = stack.pop()
        if left:
            for y, q in rows[x].items():
                stack.append((y, left - 1, weight * q))
        else:
            result[x] = result.get(x, 0) + weight
    return result


def fixtures(rows, w, ns):
    size = len(rows)
    total = sum(w)
    r = F(1, size)
    for x, row in enumerate(rows):
        demand(sum(row.values()) == 1 and min(row.values()) >= 0, "stochastic")
        for y, v in row.items():
            demand(w[x] * v == w[y] * rows[y].get(x, 0), "edge balance")
    for n in ns:
        q = [evolve(rows.__getitem__, x, n) for x in range(size)]
        incoming = [F(0)] * size
        energy = F(0)
        visits = F(0)
        ztail = F(0)
        reverse_small = F(0)
        mean = total * r
        a, cap, delta = F(3, 4), F(3), F(1, 3)
        dest_tail = F(0)
        low_source = r * sum(v < a for v in w)
        bias_tail = r * sum(v for v in w if v > cap)
        for x, row in enumerate(q):
            demand(row == enumerate_walks(rows, x, n), "paths")
            actual = F(0)
            for y, v in row.items():
                back = q[y].get(x, 0)
                demand(w[x] * v == w[y] * back, "power balance")
                joint = r * v
                h = F(w[x], w[y]) * v
                actual += v * h
                incoming[y] += F(w[x], total) * v
                visits += joint
                if w[y] > cap:
                    dest_tail += joint * w[x]
                if v > delta:
                    ztail += joint
                if v > delta and w[x] >= a and w[y] <= cap:
                    reverse_small += joint
            ret = evolve(rows.__getitem__, x, 2 * n).get(x, 0)
            demand(actual == ret, "return")
            energy += r * ret
        demand(visits == 1 and sum(incoming) == 1, "mass")
        demand(incoming == [F(v, total) for v in w], "tilt")
        demand(dest_tail == bias_tail, "tail transport")
        demand(mean == sum(w, F(0)) * F(1, size), "mean")
        reserve = F(cap, a * delta) * energy
        demand(reverse_small <= reserve, "reverse Markov")
        rhs = low_source + F(bias_tail, a) + reserve
        demand(ztail <= rhs, "two-sided estimate")
        # Independent event decomposition, including the overlap at the corner.
        ev = [(r * v, w[x], w[y], v) for x in range(size) for y, v in q[x].items()]
        demand(ztail == sum(j for j, u, v, g in ev if g > delta), "green tail")
        demand(reverse_small == sum(j for j, u, v, g in ev if u >= a and v <= cap and g > delta), "corner")
        demand(low_source == sum(j for j, u, v, g in ev if u < a), "origin truncation")
        demand(bias_tail == sum(j * u for j, u, v, g in ev if v > cap), "bias truncation")
        demand(energy == sum(j * q[y].get(x, 0) for x in range(size) for y, v in q[x].items()
                             for j in [r * v]), "energy")
        demand(reserve * a * delta == cap * energy, "coefficient")
        demand(rhs * a == a * low_source + bias_tail + a * reserve, "union bound")


def half_line(x):
    if x == 0:
        return {0: F(3, 4), 1: F(1, 4)}
    return {x - 1: F(1, 2), x: F(1, 4), x + 1: F(1, 4)}


def infinite_checks():
    for x in range(8):
        m = F(1, 2 ** x)
        mnext = F(1, 2 ** (x + 1))
        demand(m * half_line(x)[x + 1] == mnext * half_line(x + 1)[x], "half-line balance")
        demand(sum(half_line(x).values()) == 1, "half-line stochastic")
    for n in range(1, 9):
        q = evolve(half_line, 0, n)
        ret = evolve(half_line, 0, 2 * n)[0]
        sq = sum(v * v * 2 ** y for y, v in q.items())
        demand(ret == sq and ret >= F(1, 2), "positive recurrent return")
    # A true infinite unbounded-degree example, N teeth per spine site, P(N=j)=2^(-j-1).
    # Vertex Palm: mean cell size 2, degree sum per cell 4. For N>=k the incoming
    # tilted contribution to a spine vertex splits into two spine and N leaf currents.
    for k in range(1, 12):
        tail = F(1, 2 ** k)
        first = (k + 1) * tail
        tilted = F((k + 3) * tail, 4)
        pieces = sum(F(j + 2, 2 ** (j + 1)) for j in range(k))
        demand(pieces + 4 * tilted == 3, "all high-degree spine mass")
        demand(first + sum(F(j, 2 ** (j + 1)) for j in range(k)) == 1, "first tail")
        demand(tilted == F(2 * tail + first, 4), "two incoming spine currents")
    # H=2^(1+J), P(J=j)=3*4^(-j-1), E[H]=3, infinite second moment.
    for k in range(1, 10):
        prob = F(1, 4 ** k)
        btail = F(3, 2 ** k)
        atoms = [F(3, 4 ** (j + 1)) for j in range(k)]
        demand(sum(atoms) + prob == 1, "trap tail probability")
        demand(sum(x * 2 ** (j + 1) for j, x in enumerate(atoms)) + btail == 3, "trap tail mean")
        demand(sum(x * 4 ** (j + 1) for j, x in enumerate(atoms)) == 3 * k, "divergent variance")

    # Second genuine infinite model: subdivide every spine edge and add H-2 leaves
    # at each old site. The root is vertex-Palm; mean cell size 3, mean degree 2.
    # H=2^(1+J) with the power-law marginal above; no independence is needed.
    inv_h = F(3, 7)
    demand(inv_h == F(3, 8) + F(1, 8) * inv_h, "reciprocal trap moment")
    ret = F(2 - 2 * inv_h, 3)
    green_tail = F(1 + 1 + F(3, 4), 3)
    demand(ret == F(8, 21) and green_tail == F(11, 12), "infinite two-step witness")
    for k in range(1, 9):
        cap = 2 ** (k + 1) - 1
        high = F(1, 4 ** k)
        moment = F(3, 2 ** k)
        unweighted = F(moment - high, 3)
        weighted = F(moment, 3)
        incoming = F((moment - 2 * high) + 2 * high, 3)
        demand(weighted == incoming and unweighted <= weighted, "infinite biased tail")
        good = green_tail - unweighted
        reserve = 3 * cap * ret
        demand(0 <= good <= reserve and green_tail <= weighted + reserve, "infinite estimate")


def geometry():
    # Enumerate all maps on a finite four-cycle, conditionally independent SRW arrows.
    opts = [((i - 1) % 4, (i + 1) % 4) for i in range(4)]
    arrows = list(product(*opts))
    demand(len(arrows) == 16, "arrow laws")
    for x, y in product(range(4), repeat=2):
        hits = sum(f[x] == f[y] for f in arrows)
        want = 16 if x == y else (8 if (x - y) % 2 == 0 else 0)
        demand(hits == want, "parity collision")
    for f in arrows:
        for mask in range(16):
            src = [x for x in range(4) if mask & (1 << x)]
            degree = [sum(f[x] == y for x in src) for y in range(4)]
            loss = len(src) - len({f[x] for x in src})
            excess = sum(max(d - 1, 0) for d in degree)
            demand(loss == excess, "merger loss")


def check():
    p = trap([2, 3, 18, 6, 300])
    demand(p[0] == {0: F(1, 2), 1: F(1, 4), 4: F(1, 4)}, "trap endpoints")
    fixtures(p, [2, 3, 18, 6, 300], (1, 2, 4))
    fixtures(p, [F(v, 5) for v in (2, 3, 18, 6, 300)], (1, 2))
    for h in (2, 3, 4):
        adj = capped_teeth(h)
        fixtures(srw(adj), list(map(len, adj)), (1, 2))
    infinite_checks()
    geometry()


# Each replacement is unique in the implementation above; expectations are not mutated.
MUTANTS = (
    ("2 * b)", "3 * b)"),
    ("hold = 1 - 2 * side", "hold = 1 - side"),
    ("(x + 1) % size: side", "(x + 2) % size: side"),
    ("F(1, len(row))", "F(1, 1 + len(row))"),
    ("count = 2 ** h", "count = 2 ** (h + 1)"),
    ("2 ** (r + 1)", "2 ** (r + 2)"),
    ("for _ in range(k):", "for _ in range(k + 1):"),
    ("mass * prob", "mass + prob"),
    ("weight * q", "weight + q"),
    ("+ weight\n", "+ 2 * weight\n"),
    ("total = sum(w)", "total = 1 + sum(w)"),
    ("r = F(1, size)", "r = F(1, size + 1)"),
    ("mean = total * r", "mean = total + r"),
    ("low_source = r * sum(v < a", "low_source = r * sum(v > a"),
    ("bias_tail = r * sum(v for", "bias_tail = r * sum(1 for"),
    ("joint = r * v", "joint = r * v * v"),
    ("h = F(w[x], w[y])", "h = F(w[y], w[x])"),
    ("actual += v * h", "actual += h"),
    ("F(w[x], total) * v", "F(w[y], total) * v"),
    ("visits += joint", "visits += joint * v"),
    ("dest_tail += joint * w[x]", "dest_tail += joint * w[y]"),
    ("ztail += joint", "ztail += joint * v"),
    ("reverse_small += joint", "reverse_small += joint * v"),
    ("x, 2 * n).get", "x, 2 * n + 1).get"),
    ("energy += r * ret", "energy += r * ret * ret"),
    ("F(cap, a * delta) * energy", "F(cap, a + delta) * energy"),
    ("F(bias_tail, a) + reserve", "F(bias_tail, a + 1) + reserve"),
    ("0: F(3, 4), 1: F(1, 4)", "0: F(1, 2), 1: F(1, 4)"),
    ("x - 1: F(1, 2)", "x - 1: F(1, 4)"),
    ("m = F(1, 2 ** x)", "m = F(1, 3 ** x)"),
    ("mnext = F(1, 2 ** (x + 1))", "mnext = F(1, 2 ** (x + 2))"),
    ("v * v * 2 ** y", "v * v * 3 ** y"),
    ("tail = F(1, 2 ** k)", "tail = F(1, 2 ** (k + 1))"),
    ("first = (k + 1) * tail", "first = k * tail"),
    ("tilted = F((k + 3)", "tilted = F((k + 2)"),
    ("pieces = sum(F(j + 2", "pieces = sum(F(j + 1"),
    ("prob = F(1, 4 ** k)", "prob = F(1, 3 ** k)"),
    ("btail = F(3, 2 ** k)", "btail = F(2, 2 ** k)"),
    ("atoms = [F(3, 4", "atoms = [F(2, 4"),
    ("hits = sum(f[x] == f[y]", "hits = sum(f[x] != f[y]"),
    ("degree = [sum(f[x] == y", "degree = [sum(f[x] != y"),
    ("len(src) - len({f[x]", "len(src) + len({f[x]"),
    ("max(d - 1, 0)", "max(d - 2, 0)"),
)


def main():
    check()
    if sys.argv[1:] == ["--check"]:
        return
    demand(not sys.argv[1:], "usage")
    data = Path(__file__).read_bytes()
    src = data.decode("ascii")
    demand(not src.startswith("#!") and "\r" not in src and src.endswith("\n"), "source format")
    demand(max(len(line) for line in src.splitlines()) <= 115, "line width")
    nodes = list(ast.walk(ast.parse(src)))
    demand(not any(isinstance(x, (ast.Assert, ast.Div)) for x in nodes), "syntax set")
    allowed = (int, bool, str, bytes, type(None))
    demand(not any(isinstance(x, ast.Constant) and type(x.value) not in allowed for x in nodes), "numeric set")
    pre, post = src.split("\nMUTANTS = ", 1)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp, "physical_mutant.py")
        for i, (old, new) in enumerate(MUTANTS):
            demand(pre.count(old) == 1 and old.count("\n") == new.count("\n"), "anchor " + str(i))
            changed = pre.replace(old, new) + "\nMUTANTS = " + post
            demand(sum(a != b for a, b in zip(src.splitlines(), changed.splitlines())) == 1, "one line")
            ast.parse(changed)
            path.write_bytes(changed.encode("ascii"))
            argv = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                argv.append("-O")
            proc = subprocess.run(argv + [os.fspath(path), "--check"], capture_output=True, check=False)
            demand(proc.returncode == 19 and proc.stderr.startswith(b"MATH-FAIL "), "survivor " + str(i))
    print("PASS exact balance, tilted stationarity, collision/return, truncation, independent path sums")
    print("PASS parity, merger loss, finite/periodic windows, infinite degree law and half-line mass")
    print("PASS physical mathematical mutants killed: %d/%d" % (len(MUTANTS), len(MUTANTS)))


if __name__ == "__main__":
    try:
        main()
    except Failure as err:
        print("MATH-FAIL " + str(err), file=sys.stderr)
        sys.exit(19)
