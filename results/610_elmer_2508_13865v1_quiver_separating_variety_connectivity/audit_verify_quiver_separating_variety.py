"""Independent exact checks. Run normally, or with --mutations for physical negative controls."""
import itertools as it
import math
from pathlib import Path
import random
import subprocess
import sys
import tempfile
from fractions import Fraction as F

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def test(ok, tag):
    if not ok:
        raise Mismatch(tag)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def wedge(x, y, i, j):
    return x[i] * y[j] - x[j] * y[i]  # M01


def pf(v):
    a, b, c, d, e, f = v
    return a * f - b * e + c * d  # M02


PAIRS = tuple(it.combinations(range(4), 2))
OMEGA = ((0, 1, 0, 0), (-1, 0, 0, 0), (0, 0, 0, -1), (0, 0, 1, 0))


def gram(y):
    oy = [[sum(a * row[k] for a, row in zip(o, y)) for k in range(4)] for o in OMEGA]
    return tuple(sum(y[t][i] * oy[t][j] for t in range(4)) for i, j in PAIRS)  # M03


def lift(v):
    k = [[0] * 4 for _ in range(4)]
    for (i, j), a in zip(PAIRS, v):
        k[i][j], k[j][i] = a, -a  # M04
    y = [[0] * 4 for _ in range(4)]
    pivot = next(((i, j) for i, j in PAIRS if k[i][j]), None)
    if pivot is None:
        return y
    i, j = pivot
    y[0] = k[i][:]
    y[1] = [F(t, k[i][j]) for t in k[j]]  # M05
    l, m = sorted(set(range(4)) - {i, j})
    residual = k[l][m] - wedge(y[0], y[1], l, m)  # M06
    y[2][l] = 1
    y[3][m] = -residual  # M07
    return y


def brackets():
    rng = random.Random(5861)
    cases = [list(it.islice(it.cycle(a), 16)) for a in it.product((-1, 1), repeat=8)]
    cases.extend([[rng.randrange(-5, 6) for _ in range(16)] for _ in range(200)])
    cases.extend([[0] * 16, [int(i % 5 == 0) for i in range(16)]])
    for v in cases:
        y = [v[i:i + 4] for i in range(0, 16, 4)]
        a = tuple(wedge(y[0], y[1], i, j) for i, j in PAIRS)
        b = tuple(wedge(y[2], y[3], i, j) for i, j in PAIRS)
        dif = tuple(s - t for s, t in zip(a, b))  # M08
        test(gram(y) == dif and pf(a) == 0 and pf(b) == 0, "gram")
    # Formal Pluecker expansion in eight independent commuting generators (no evaluations).
    poly = {}
    for (i, j), (k, l), sign in ((PAIRS[0], PAIRS[5], 1), (PAIRS[1], PAIRS[4], -1), (PAIRS[2], PAIRS[3], 1)):
        for u, v, s in ((i, j, 1), (j, i, -1)):
            for w, x, t in ((k, l, 1), (l, k, -1)):
                mon = tuple(sorted((u, v + 4, w, x + 4)))
                poly[mon] = poly.get(mon, 0) + sign * s * t  # M09
    test(not any(poly.values()), "expansion")
    counts = [0, 0, 0]
    for v in it.product((-1, 0, 1), repeat=6):
        y = lift(v)
        test(gram(y) == v, "surjectivity")
        rankhalf = int(any(v)) + int(pf(v) != 0)
        counts[rankhalf] += 1
    test(all(counts), "all ranks")
    return len(cases), tuple(counts)


def euler(u, v, e):
    return dot(u, v) - sum(u[i] * v[j] for i, j in e)  # M10


def adj(u, edges):
    w = [0] * len(u)
    for i, j in edges:
        w[i] += u[j]  # M11
        w[j] += u[i]  # M12
    return w


def arms(ls):
    center = math.lcm(*ls)
    edges, d = [], [center]
    for l in ls:
        j = 0
        for k in range(1, l):
            edges.append((j, len(d)))
            j = len(d)
            d.append(center * (l - k) // l)  # M13
    return edges, d


def smallgraphs():
    g = [([(0, 0)] * 2, [2]), ([(0, 1)] * 3, [2, 2])]
    g += [arms(s) for s in ((2,) * 5, (2, 2, 2, 3), (2, 3, 7), (2, 4, 5), (3, 3, 4))]
    # One additional leaf at a loop, double edge, or ordinary cycle of length 3 through 7.
    for n in range(1, 8):
        g.append(([(i, (i + 1) % n) for i in range(n)] + [(0, n)], [2] * n + [1]))
    # Two degree-three vertices with one lengthened leaf, separated by distance 1 through 4.
    for m in range(1, 5):
        e = [(i, i + 1) for i in range(m)] + [(0, m + 1), (0, m + 2), (m, m + 3), (m, m + 4)]
        g.append((e + [(m + 1, m + 5)], [4] * (m + 1) + [2] * 4 + [1]))
    return g


def semidefinite(a):
    while a:
        d, h = a[0][0], a[0][1:]
        if d < 0 or (d == 0 and any(h)):
            return False
        sub = [row[1:] for row in a[1:]]
        if d:
            sub = [[d * x - u * v for x, v in zip(row, h)] for row, u in zip(sub, h)]
            fac = math.gcd(*(abs(z) for row in sub for z in row)) or 1
            sub = [[z // fac for z in row] for row in sub]
        a = sub
    return True


def cartan(n, e):
    return [defect([int(i == j) for j in range(n)], e) for i in range(n)]


def allgraphs():
    g = smallgraphs()
    for e, d in g:
        test(not semidefinite(cartan(len(d), e)), "minimal wild")
        for i in range(len(e)):
            test(semidefinite(cartan(len(d), e[:i] + e[i + 1:])), "all edge deletions")
    g += [arms((2, 3, 8)), arms((2,) * 6)]
    g += [([(0, 1), (1, 2), (2, 3), (3, 0), (2, 0), (0, 2)], [1, 1, 1, 1])]
    g.append(([(0, 1), (0, 2), (0, 3), (3, 4), (4, 5), (4, 6), (3, 7)], [2, 1, 1, 2, 2, 1, 1, 1]))
    return g


def defect(d, e):
    return [2 * v - w for v, w in zip(d, adj(d, e))]  # M14


def identity(d, e, b):
    h = [u - v for u, v in zip(d, b)]  # M15
    c = defect(d, e)
    # Multiply identity by lcm(d)^2 to use integer coordinates only.
    den = math.lcm(*d)
    x = [u * den // v for u, v in zip(b, d)]  # M16
    diag = sum(d[i] * c[i] * u * (den - u) for i, u in enumerate(x))  # M17
    diff = sum(d[i] * d[j] * (x[i] - x[j]) ** 2 for i, j in e)  # M18
    l, m = euler(b, h, e), euler(h, b, e)
    test(den * den * (l + m) == diag - diff, "polar identity")
    return l, m, h


def graphs():
    rng = random.Random(72455)
    samples = forms = orients = 0
    for e, d in allgraphs():
        r = len(d)
        c = defect(d, e)
        test(max(c) <= 0 and min(c) < 0, "cartan")
        strict = d[:]
        for _ in range(r):
            strict = [x + y for x, y in zip(strict, adj(strict, e))]  # M19
        test(max(defect(strict, e)) < 0 and min(strict) > 0, "strict spectral certificate")
        q = euler(d, d, e)
        test(dot(c, d) == 2 * q and 1 - q >= 2, "negative norm")
        # Check the entire quadratic polynomial on its unisolvent degree-two stencil.
        units = [tuple(int(k == i) for k in range(r)) for i in range(r)]
        stencil = [(0,) * r] + units + [tuple(x + y for x, y in zip(u, v))
                                        for i, u in enumerate(units) for v in units[i:]]
        for b in stencil:
            identity(d, e, b)
        forms += len(stencil)
        # All orientations: check asymmetry by direct forbidden-block counts, with boundary probes.
        probes = [tuple(v // 2 for v in d)] + units
        probes += [tuple(rng.randrange(v + 1) for v in d) for _ in range(5)]
        for mask in range(1 << len(e)):
            f = [(j, i) if mask >> a & 1 else (i, j) for a, (i, j) in enumerate(e)]
            orients += 1
            b = probes[mask % len(probes)]
            if not any(b) or tuple(b) == tuple(d):
                b = units[0]
            l, m, h = identity(d, f, b)
            theta = euler(d, b, f) - euler(b, d, f)  # M20
            test(l + m < 0 and theta == m - l, "stable sign")
            forbidden = sum(h[j] * b[i] for i, j in f)  # M21
            base = sum(x * y for x, y in zip(b, h))
            test(l == base - forbidden and (theta < 0 or l < 0), "incidence")
            samples += 1
        # Exhaust all b for small boxes; randomized probes for large arms.
        if math.prod(v + 1 for v in d) <= 12000:
            pool = it.product(*(range(v + 1) for v in d))
        else:
            pool = (tuple(rng.randrange(v + 1) for v in d) for _ in range(200))
        for b in pool:
            if any(b) and tuple(b) != tuple(d):
                l, m, _ = identity(d, e, b)
                test(l + m < 0 and (m < l or l < 0), "proper subweight")
                samples += 1
    return len(allgraphs()), orients, forms, samples


def matrix_rank(rows):
    """Exact integer elimination, including rectangular and zero matrices."""
    a = [list(row) for row in rows]
    if not a:
        return 0
    rank = 0
    for j in range(len(a[0])):
        i = next((i for i in range(rank, len(a)) if a[i][j]), None)
        if i is None:
            continue
        a[rank], a[i] = a[i], a[rank]
        top = a[rank]
        for i in range(rank + 1, len(a)):
            if a[i][j]:
                row = [top[j] * x - a[i][j] * y for x, y in zip(a[i], top)]
                g = math.gcd(*row)
                a[i] = [x // (g or 1) for x in row]
        rank += 1
    return rank


def tangent(ds, es, ws, p):
    dims = [v * p for v in ds]
    blocks = [(v, i, j) for v, m in enumerate(dims) for i in range(m) for j in range(m)]
    def basis(v, i, j):
        row = []
        for (s, t), w in zip(es, ws):
            for a in range(dims[t]):
                for b in range(dims[s]):
                    head = int(v == t and a == i and j % p == b % p)
                    tail = int(v == s and b == j and a % p == i % p)
                    left = w[j // p][b // p] if head else 0
                    right = w[a // p][i // p] if tail else 0
                    row.append(left - right)  # M22
        return row
    allrows = {k: basis(*k) for k in blocks}
    special = []
    for (v, i, j), row in allrows.items():
        if i != j:
            special.append(row)
        elif i:
            special.append([x - y for x, y in zip(row, allrows[v, 0, 0])])  # M23
    rd, rg = matrix_rank(allrows.values()), matrix_rank(special)
    test(len(blocks) - rd == p * p, "ordinary stabilizer")
    test(rd - rg == len(ds) - 1, "trace quotient")
    vdim = sum(dims[s] * dims[t] for s, t in es)
    loops = 1 - euler(ds, ds, es)  # M24
    test(vdim - rg == len(ds) - 1 + loops * p * p, "slice normal")
    return rd, rg


def stabilizers():
    mats = [[[1, 0], [0, 1]], [[2, 0], [0, 0]], [[0, 1], [1, 0]]]
    g = [([2, 2], [(0, 1)] * 3, mats), ([1], [(0, 0)] * 2, [[[1]], [[2]]])]
    e = [(0, i) for i in range(1, 6)]
    g.append(([1] * 6, e, [[[1]]] * 5))
    tang = [tangent(d, e, w, p) for d, e, w in g for p in (2, 3)]
    test(tang == [(28, 27), (63, 62), (0, 0), (0, 0), (20, 15), (45, 40)], "tangent controls")
    for d in ([1], [2], [6, 9], [10, 15, 25], [6, 10, 15], [4, 8]):
        m = math.lcm(*d)
        good = [k for k in range(m) if all((v * k) % m == 0 for v in d)]  # M25
        test(len(good) == math.gcd(*d), "component index")
        for p in (2, 3, 4):
            # Realize a determinant root as a diagonal GL element; central p-th root corrects to SL.
            for k in range(m):
                exps = [p * k] + [0] * (p - 1)
                fixed = [t - k for t in exps]  # M26
                test(sum(fixed) % (p * m) == 0, "det correction")
                test(all((fixed[i] - fixed[j]) == (exps[i] - exps[j])
                         for i in range(p) for j in range(p)), "conjugation")
    return tuple(tang)


def dimensions():
    vals = []
    for p, n, r in it.product((4, 5, 6, 19), (2, 3, 4, 7), (1, 2, 3, 12)):
        trivial = r - 1  # M27
        ambient = 2 * (n * p * p + trivial)  # M28
        component = (n + 1) * p * p - p + trivial  # M29
        largest = (n + 1) * p * p - 1 + trivial  # M30
        orbit = p * p - 1  # M31
        quotient = n * p * p - orbit + trivial  # M32
        excess = ambient - component - quotient  # M33
        test(ambient - largest == quotient, "generic orbit")
        test(ambient - component == (n - 1) * p * p + p + r - 1, "smallest component")
        test(excess == p - 1 and excess > 1, "excess")
        vals.append(excess)
    return len(vals), min(vals), max(vals)


PARTS = (brackets, graphs, stabilizers, dimensions)
# id, suite, exact edit to the arithmetic on its tagged source line.
MUT = (
    (1, 0, " - ", " + "), (2, 0, " - ", " + "), (3, 0, "oy[t][j]", "oy[t][i]"),
    (4, 0, "a, -a", "a, a"), (5, 0, "t, k", "-t, k"), (6, 0, " - ", " + "),
    (7, 0, "-residual", "residual"), (8, 0, "s - t", "s + t"), (9, 0, "* t", "+ t"),
    (10, 1, " - ", " + "), (11, 1, "+=", "-="), (12, 1, "+=", "-="),
    (13, 1, "l - k", "l + k"), (14, 1, "2 * v", "3 * v"), (15, 1, "u - v", "u + v"),
    (16, 1, "u * den", "(u + 1) * den"), (17, 1, "den - u", "den + u"),
    (18, 1, " ** 2", " ** 3"), (19, 1, "x + y", "x - y"), (20, 1, ") - ", ") + "),
    (21, 1, "h[j] * b[i]", "h[i] * b[j]"), (22, 2, " - ", " + "), (23, 2, "x - y", "x - x"),
    (24, 2, "1 -", "1 +"), (25, 2, "== 0", "!= 0"), (26, 2, "t - k", "t + k"),
    (27, 3, "r - 1", "r + 1"), (28, 3, "2 *", "3 *"), (29, 3, "- p", "+ p"),
    (30, 3, "- 1", "+ 1"), (31, 3, "- 1", "+ 1"), (32, 3, "- orbit", "+ orbit"),
    (33, 3, "- quotient", "+ quotient")
)


def flags():
    return (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)


def physical():
    raw = Path(__file__).read_bytes()
    lines = raw.decode("ascii").splitlines(True)
    opts = (["-B"] if flags()[0] else []) + (["-S"] if flags()[1] else []) + ["-O"] * flags()[2]
    expected = ",".join(map(str, flags()))
    def invoke(path, part):
        return subprocess.run([sys.executable] + opts + [str(path), "--worker", str(part), expected],
                              capture_output=True, timeout=120)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp).joinpath("trial.py")
        path.write_bytes(raw)
        for part in range(len(PARTS)):
            c = invoke(path, part)
            test((c.returncode, c.stdout, c.stderr) == (0, b"control passed\n", b""), "positive control")
        for serial, part, old, new in MUT:
            marker = "  # M%02d\n" % serial
            indexes = [i for i, s in enumerate(lines) if s.endswith(marker)]
            test(len(indexes) == 1, "unique site")
            i = indexes[0]
            test(lines[i].count(old) == 1, "one replacement")
            trial = list(lines)
            trial[i] = trial[i].replace(old, new)
            test(sum(a != b for a, b in zip(trial, lines)) == 1, "physical difference")
            path.write_bytes("".join(trial).encode("ascii"))
            c = invoke(path, part)
            if not (c.returncode == 23 and c.stdout.startswith(b"math mismatch: ") and not c.stderr):
                raise RuntimeError("unclean mutant %02d: %r" % (serial, (c.returncode, c.stdout, c.stderr)))
    print("single-line math edits rejected:", len(MUT), "positive worker controls:", len(PARTS))


def main():
    if not sys.version_info >= (3, 9):
        raise RuntimeError("Python 3.9 or newer required")
    if sys.argv[1:2] == ["--worker"]:
        if sys.argv[3] != ",".join(map(str, flags())):
            raise RuntimeError("worker mode mismatch")
        try:
            PARTS[int(sys.argv[2])]()
        except Mismatch as ex:
            print("math mismatch:", ex)
            return 23
        print("control passed")
    elif sys.argv[1:] == ["--mutations"]:
        physical()
    elif not sys.argv[1:]:
        for part in PARTS:
            print(part.__name__, part())
    else:
        raise RuntimeError("unknown option")
    return 0


if __name__ == "__main__":
    sys.exit(main())
