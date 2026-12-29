"""Exact finite consistency checks, not a numerical test of recurrence."""

import itertools
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Rejected(Exception):
    pass


def need(ok, label):
    if not ok:
        raise Rejected(label)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def times(a, x):
    return [dot(row, x) for row in a]


def graph(n, edges):
    e = {tuple(sorted(pair)) for pair in edges}
    return [[int(tuple(sorted((i, j))) in e) for j in range(n)] for i in range(n)]


def star(m):
    return graph(m + 1, [(0, i + 1) for i in range(m)])


def complete(n):
    return graph(n, itertools.combinations(range(n), 2))


def tree(q):
    edges = [(0, j) for j in [1, 2, 3]]
    for j in range(q):
        edges.extend([(0, 4 + 2 * j), (4 + 2 * j, 5 + 2 * j)])
    return graph(4 + 2 * q, edges)


def drift(a, h, b, x):
    return [h * u + b * z for u, z in zip(x, times(a, x))]  # m01


def pot(a, h, b, x):
    e = sum(x[i] * x[j] for i in range(len(a)) for j in range(i) if a[i][j])
    return F(1, 2) * h * dot(x, x) + b * e  # m02


def grad_u(a, h, b, x):
    # Central unit differences are exact for a quadratic.
    out = []
    for i in range(len(x)):
        v, w = x[:], x[:]
        v[i] += 1
        w[i] -= 1
        out.append(F(1, 2) * (pot(a, h, b, v) - pot(a, h, b, w)))
    return out


def det(m):
    a = [list(row) for row in m]
    d = 1
    for i in range(len(a)):
        j = next((j for j in range(i, len(a)) if a[j][i]), None)
        if j is None:
            return 0
        if j != i:
            a[i], a[j] = a[j], a[i]
            d = -d
        v = a[i][i]
        d *= v
        for j in range(i + 1, len(a)):
            q = a[j][i] * F(1, v)
            a[j] = [z - q * w for z, w in zip(a[j], a[i])]
    return d


def algebra():
    a = graph(3, [(0, 1), (1, 2)])
    for x0 in itertools.product([0, F(2, 3), 2], repeat=3):
        x = list(x0)
        for h, b in [(-1, -3), (-2, 1), (2, -5), (0, -1)]:
            v = drift(a, h, b, x)
            g = grad_u(a, h, b, x)
            need(v == g, "gradient")
            trace_d = 3 * h
            delta_rho = trace_d + dot(g, g)  # m03
            div_vrho = len(x) * h + dot(v, g)
            need(delta_rho == div_vrho, "adjoint")
            current = [p - q for p, q in zip(v, g)]  # m04
            need(current == [0] * 3, "flux")
            f1 = [2 * (i + 1) * x[i] for i in range(3)]
            f2 = 12
            test = 1 + sum((i + 1) * x[i] ** 2 for i in range(3))
            w1 = [2 * (4 - i) * x[i] for i in range(3)]
            w = 2 + sum((4 - i) * x[i] ** 2 for i in range(3))
            gen = f2 + dot(v, f1)  # m05
            div_w = w * (f2 + dot(g, f1)) + dot(w1, f1)
            need(w * gen + dot(f1, w1) == div_w, "green")
            product_gen = test * (18 + dot(v, w1)) + w * gen + 2 * dot(f1, w1)  # m06
            lap_product = test * 18 + w * 12 + 2 * dot(w1, f1)
            grad_product = [test * t + w * s for t, s in zip(w1, f1)]
            need(product_gen == lap_product + dot(g, grad_product), "product")
            lyap = 2 * len(a) + 4 * pot(a, h, b, x)  # m07
            need(lyap == 6 + 2 * dot(v, x), "lyapunov")
            if h < 0 and b < 0:
                need(2 * pot(a, h, b, x) <= h * dot(x, x), "orthant")
            for i in range(3):
                if not x[i]:
                    need(f1[i] == 0 and w1[i] == 0, "neumann")
                    need(g[i] == b * times(a, x)[i], "face")
    v = grad_u(a, -2, -3, [0, 2, 1])
    need(v[0] == -6, "face_nonzero")
    h = drift(star(1), -1, -2, [1, -1])
    need(h == [1, -1], "indefinite")
    x = [F(1, 100), 1, F(1, 100)]
    need(pot(a, 1, -10, x) > 0, "positive_cone")


def spectra():
    c4 = graph(4, [(0, 1), (1, 2), (2, 3), (3, 0)])
    pairs = list(itertools.combinations(range(5), 2))
    p = graph(10, [(i, j) for i in range(10) for j in range(i) if not set(pairs[i]) & set(pairs[j])])
    graphs = [(c4, lambda t: t ** 2 * (t - 2) * (t + 2))]  # m08
    graphs += [(p, lambda t: (t - 3) * (t - 1) ** 5 * (t + 2) ** 4)]  # m09
    for m in [1, 2, 3, 4, 5, 8]:
        graphs.append((star(m), lambda t, m=m: t ** (m - 1) * (t * t - m)))  # m10
    for n in [2, 3, 4, 5, 7]:
        graphs.append((complete(n), lambda t, n=n: (t - n + 1) * (t + 1) ** (n - 1)))  # m11
    for a, expected in graphs:
        for t in range(-2, len(a) - 1 + 2):
            mat = [[t * int(i == j) - z for j, z in enumerate(row)] for i, row in enumerate(a)]
            need(det(mat) == expected(t), "spectrum")
    # The root sqrt(m) times r+s*sqrt(m) has pair (m*s,r).
    for m in [2, 3, 5, 8]:
        a = star(m)
        r, s = [0] + [1] * m, [1] + [0] * m
        need(times(a, r) == [m * z for z in s] and times(a, s) == r, "perron")
    v, z = [2, 1, 1, 1, 1], [-1, 2, 0, 0, 0]
    a = star(4)
    need(dot(v, z) == 0 and not any(drift(a, -2, 1, v)), "kernel")
    for t in [1, 3, 7, F(5, 2)]:
        x = [t * w + y for w, y in zip(v, z)]
        e = pot(a, -2, 1, x)
        need(e == pot(a, -2, 1, z) < 0, "transverse")
        need(dot(v, drift(a, -2, 1, x)) == 0, "proj_drift")


def counts(a):
    n = len(a)
    adj = [sum(v << j for j, v in enumerate(row)) for row in a]
    sets = {}
    for mask in range(1, 1 << n):
        ne = 0
        for j in range(n):
            if (mask >> j) & 1:
                ne |= adj[j]
        if mask & ne:
            continue
        sets[mask] = bin(mask).count("1") - bin(ne).count("1")  # m12
    d = max(sets.values())  # m13
    depth = {}
    for m, v in sets.items():
        if v == d:
            sub = [depth[x] for x in depth if (m & x) == x]  # m14
            depth[m] = 1 + max(sub, default=0)
    return d, max(depth.values())


def by_orders(a):
    # Independent of bit masks: enumerate orderings and integrate the negative log coordinates.
    n = len(a)
    best = (-n - 1, 0)
    todo = [([], [])]
    while todo:
        seq, history = todo.pop()
        for v in range(n):
            if v in seq or any(a[v][i] for i in seq):
                continue
            ss = seq + [v]
            ne = {j for j in range(n) if any(a[k][j] for k in ss)}
            hh = history + [len(ss) - len(ne)]
            d = max(hh)
            best = max(best, (d, hh.count(d)))
            g = list(range(1, len(ss) + 1))
            u = [sum(g[j:]) for j in range(len(ss))]
            mass = sum(u)
            for j in range(n):
                if j not in ss:
                    mass -= max([0] + [b for b, k in zip(u, ss) if a[k][j]])  # m15
            need(mass == dot(hh, g), "layers")
            todo.append((ss, hh))
    return best


def category(d, length):
    if d < 0:  # m16
        return "P"
    if d > 2 or (d == 2 and length >= 3):  # m17
        return "T"
    return "N"


def graph_cases():
    rows = [(complete(2), (0, 1), "N"), (complete(3), (-1, 1), "P")]
    rows += [(star(2), (1, 1), "N"), (star(4), (3, 1), "T")]
    rows += [(tree(q), (2, q + 1), ["N", "N", "T"][q]) for q in range(3)]
    for a, expect, name in rows:
        d, le = counts(a)
        need((d, le) == expect, "graph_row")
        need(category(d, le) == name, "phase")
        need(by_orders(a) == (d, le), "order")
    cases = 0
    for n in range(2, 6):
        pairs = list(itertools.combinations(range(n), 2))
        for m in range(1 << len(pairs)):
            a = graph(n, [p for j, p in enumerate(pairs) if (m >> j) & 1])
            reached = {0}
            for _ in range(n):
                reached |= {j for k in reached for j in range(n) if a[j][k]}
            if len(reached) == n:
                cases += 1
                need(counts(a) == by_orders(a), "enumeration")
    need(cases == 771, "connected_count")


def coords(v):
    t, u, v2, p, q, z0, z4, z6 = v
    r = t - u - v2  # m18
    g = [u, v2, r * p, r * q, r * (1 - p - q)]  # m19
    a, b, c, d, e = [sum(g[i:]) for i in range(5)]
    return [-a - z0, a, b, c, -d - z4, d, -e - z6, e]  # m20


def tube():
    v = [19, 1, 2, F(1, 4), F(1, 3), F(3, 2), 1, 2]
    y = coords(v)
    need(y[1] == v[0] and all(x <= v[0] for x in y), "tube_top")
    a = tree(2)
    need(all(y[i] + y[j] <= 0 for i in range(8) for j in range(i) if a[i][j]), "tube_edges")
    # d_j for the ordered leaves 1,2,3,5,7 are 0,1,2,2,2.
    mass = 2 * v[0] - 2 * v[1] - v[2] - sum(v[5:])
    need(sum(y) == mass, "tube_mass")
    mat = []
    for j in range(8):
        vv = v[:]
        vv[j] += 1
        mat.append([z - w for z, w in zip(coords(vv), y)])
    need(abs(det(mat)) == (v[0] - v[1] - v[2]) ** 2, "jacobian")
    need(all(abs(z) <= 1 for z in mat[0]), "speed")


# (marker, old term, replacement); only the marked executable line is changed.
MUTANTS = [
    (1, "+ b * z", "- b * z"), (2, "+ b * e", "- b * e"),
    (3, "+ dot", "- dot"), (4, "p - q", "p + q"),
    (5, "f2 +", "f2 -"), (6, "2 * dot", "3 * dot"),
    (7, "4 * pot", "2 * pot"), (8, "t + 2", "t + 1"),
    (9, "t - 3", "t - 4"), (10, "t * t - m", "t * t + m"),
    (11, "t - n + 1", "t - n - 1"), (12, ' - bin', ' + bin'),
    (13, "max(", "min("), (14, "== x", "== m"),
    (15, "mass -=", "mass +="), (16, "d < 0", "d <= 0"),
    (17, "length >= 3", "length >= 2"), (18, "t - u", "t + u"),
    (19, "1 - p - q", "1 - p + q"), (20, "-d - z4", "-d + z4"),
]


def flags():
    return "%d:%d:%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)


def mutate():
    src = Path(__file__).read_bytes().decode("ascii")
    args = []
    if sys.flags.dont_write_bytecode:
        args.append("-B")
    if sys.flags.no_site:
        args.append("-S")
    args += ["-O"] * sys.flags.optimize
    with tempfile.TemporaryDirectory() as folder:
        for num, old, new in MUTANTS:
            lines = src.splitlines(keepends=True)
            marker = "# m%02d" % num
            ix = [i for i, line in enumerate(lines) if line.rstrip().endswith(marker)]
            need(len(ix) == 1 and lines[ix[0]].count(old) == 1, "physical_edit")
            at = ix[0]
            lines[at] = lines[at].replace(old, new, 1)
            dst = os.path.join(folder, "mutant_%02d.py" % num)
            Path(dst).write_bytes("".join(lines).encode("ascii"))
            proc = subprocess.run([sys.executable] + args + [dst], capture_output=True, check=False)
            allowed = {"gradient", "adjoint", "flux", "green", "product", "lyapunov", "spectrum", "graph_row",
                       "layers", "phase", "tube_top", "tube_mass", "tube_edges", "jacobian"}
            allowed = {("REJECT " + k + " " + flags() + "\n").encode("ascii") for k in allowed}
            need(proc.returncode == 79 and proc.stdout in allowed and not proc.stderr, "mutant_%d" % num)


def main():
    need(sys.argv[1:] in ([], ["--mutate"]), "bad_arguments")
    algebra()
    spectra()
    tube()
    graph_cases()
    if sys.argv[1:]:
        mutate()
    print("PASS: generator, current, form, spectra, projection, shell layers, curve Jacobian.")
    print("Connected labelled graphs n=2..5: 771. Physical single-line mutation targets: 20.")


if __name__ == "__main__":
    try:
        main()
    except Rejected as err:
        print("REJECT " + str(err) + " " + flags())
        sys.exit(79)

