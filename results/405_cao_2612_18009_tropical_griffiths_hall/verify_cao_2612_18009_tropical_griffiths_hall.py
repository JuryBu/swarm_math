"""Exact arithmetic certificates for tropical width and prescribed coordinate tangent data."""
import hashlib
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")

EX = ((0, 0, 0, 3), (0, 0, 1, 2), (0, 1, 0, 2), (0, 2, 0, 1), (0, 3, 0, 0),
      (1, 0, 0, 2), (1, 0, 1, 1), (1, 0, 2, 0), (1, 1, 1, 0), (2, 0, 1, 0))
HEIGHT = (-898, -463, -490, -473, -860, -375, -168, -377, -166, -72)
BAD = (-8976, -4966, -4994, -4964, -8985, -4000, -1954, -3987, -1974, -983)
EXU = (0, 1, 2, 1)
NEG = ((1, 1, 0), (0, 2, 0), (0, 1, 1), (0, 0, 2))
NC = (0, 0, 1, 0)
NUT = (1, 0, 0)
FREE2 = ((1, 1, 0), (0, 0, 2))
REM511_A = ((0, 0, 3), (1, 2, 0), (2, 1, 0))
REM511_B = ((3, 0, 0), (1, 2, 0), (0, 1, 2))
REM511_S1 = ((0, 0, 3), (1, 1, 1), (1, 2, 0), (2, 1, 0))
REM511_S2 = ((0, 1, 2), (1, 1, 1), (1, 2, 0), (2, 1, 0), (3, 0, 0))
CUBIC_RAY_DIGEST = "4cd65349a1255e744b958c5fc82b7377be2ba5e91823319e4fc18f74a748eb21"


def need(test, tag):
    if not test:
        print("MATH-FAIL " + tag, file=sys.stderr)
        raise SystemExit(73)


def dot(p, u):
    return sum(i * j for i, j in zip(p, u))


def spread(x):
    return max(x) - min(x)


def width(points, u):
    return spread(tuple(dot(p, u) for p in points))


def defect(points, u):
    d = sum(points[0])
    return 1 - F(width(points, u), d * spread(u))


def enddef(points, a, b):
    upper = max(dot(p, a) for p in points)
    lower = min(dot(p, b) for p in points)
    return 1 - F(upper - lower, sum(points[0]) * (max(a) - min(b)))


def det(m):
    if not m:
        return 1
    return sum((-1) ** i * x * det([row[:i] + row[i + 1:] for row in m[1:]]) for i, x in enumerate(m[0]))


def prim(z):
    g = math.gcd(*z)
    return tuple(x // g for x in z) if g else None


def upper_cells(points, heights):
    # These explicit examples have full affine dimension n in the degree hyperplane.
    rows = [(1,) + p[1:] for p in points]
    size = len(rows[0])
    out = []
    for ind in itertools.combinations(range(len(rows)), size):
        basis = [rows[i] for i in ind]
        vol = det(basis)
        if not vol:
            continue
        nums = []
        for k in range(size):
            nums.append(det([row[:k] + (heights[i],) + row[k + 1:] for row, i in zip(basis, ind)]))
        gaps = [F(dot(row, nums), vol) - h for row, h in zip(rows, heights)]
        if min(gaps) >= 0:
            cell = tuple(i for i, x in enumerate(gaps) if x == 0)
            out.append((cell, abs(vol)))
    return out


def unimod(points, heights):
    cells = upper_cells(points, heights)
    return bool(cells) and all(len(c) == len(points[0]) and v == 1 for c, v in cells)


def monomial(n, d, k, i):
    return tuple((d - 1) * (j == k) + (j == i) for j in range(n + 1))


def profile(points):
    d = sum(points[0])
    n = len(points[0]) - 1
    return tuple(None if monomial(n, d, k, k) in points else
                 tuple(i for i in range(n + 1) if i != k and monomial(n, d, k, i) in points)
                 for k in range(n + 1))


def r23(points):
    n = len(points[0]) - 1
    d = sum(points[0])
    return all(max(p[k] for p in points) >= d - 1 and
               (n < 2 or min(p[k] for p in points) == 0) for k in range(n + 1))


def capacity_count(data, k, subset):
    return sum(p[k] is not None and set(p[k]).issubset(subset) for p in data)


def failures(data):
    bad = []
    for k in range(len(data[0])):
        others = [i for i in range(len(data[0])) if i != k]
        for r in range(len(others) + 1):
            for s in itertools.combinations(others, r):
                m = capacity_count(data, k, s)
                if m > len(s):
                    bad.append((k, s, m))
    return bad


def lines(points, coeff, u, shift=0):
    return [(dot(p, u), c + shift * dot(p, u)) for p, c in zip(points, coeff)]


def value(terms, t):
    return max(m * t + c for m, c in terms)


def jensen(terms, r):
    return F(value(terms, r) + value(terms, -r), 2) - value(terms, 0)


def bends(terms):
    events = set()
    for (a, b), (c, d) in itertools.combinations(terms, 2):
        if a != c:
            events.add(F(d - b, a - c))
    out = []
    for t in sorted(events):
        top = value(terms, t)
        active = [m for m, c in terms if m * t + c == top]
        mass = max(active) - min(active)
        if mass:
            out.append((t, mass))
    return out


def from_bends(events, r):
    return sum(F(m * max(0, r - abs(t)), 2) for t, m in events)


def degree_grid(n, d):
    if n == 0:
        yield (d,)
    else:
        for i in range(d + 1):
            for tail in degree_grid(n - 1, d - i):
                yield (i,) + tail


def rays2(d):
    # In quotient u0=0 the normal to a nonzero difference (x,y) is (y,-x).
    grid = tuple(degree_grid(2, d))
    rays = set()
    for p, q in itertools.combinations(grid, 2):
        x, y = p[1] - q[1], p[2] - q[2]
        for sign in (-1, 1):
            u = (0, sign * y, -sign * x)
            rays.add(tuple(F(a - min(u), spread(u)) for a in u))
    return rays


def rays3_with_prim(d):
    grid = tuple(degree_grid(3, d))
    normals = set()
    for p, q in itertools.combinations(grid, 2):
        v = tuple(p[j] - q[j] for j in (1, 2, 3))
        first = next(j for j in v if j)
        g = math.gcd(*v) * (1 if first > 0 else -1)
        normals.add(tuple(j // g for j in v))
    rays = set()
    prims = set()
    for (a, b, c), (x, y, z) in itertools.combinations(normals, 2):
        raw = (0, b * z - c * y, c * x - a * z, a * y - b * x)
        if max(raw) == min(raw):
            continue
        for sign in (1, -1):
            v = tuple(sign * j for j in raw)
            rays.add(tuple(F(j - min(v), spread(v)) for j in v))
            prims.add(prim(tuple(j - min(v) for j in v)))
    return len(normals), rays, sorted(prims)


def diff_sum(pts_a, pts_b):
    out = set()
    for a1 in pts_a:
        for a2 in pts_a:
            for b1 in pts_b:
                for b2 in pts_b:
                    out.add(tuple(a1[i] - a2[i] + b1[i] - b2[i] for i in range(len(a1))))
    return out


def core():
    need(dot((1, 2, 3), (6, 8, 5)) == 37, "pairing")
    need(spread((-3, 1, 3)) == 6, "spread")
    need(width(EX, EXU) == 2, "newton-width")
    need(defect(EX, EXU) == F(2, 3), "defect-scale")
    need(enddef(NEG, (5, 3, 3), (2, 1, 3)) == F(1, 4), "two-ends")
    need(det([(2, 1), (3, 4)]) == 5, "oriented-volume")
    need(profile(NEG) == ((1,), None, None), "incidence")
    need(profile(EX) == ((2,), None, (0,), None), "critical-tangents")
    need(monomial(3, 3, 2, 1) == (0, 1, 2, 0), "directed-neighbour")
    need(r23(NEG) and r23(EX), "order-or-no-factor")
    need(not r23(((0, 0, 3), (0, 3, 0))), "order-failure")
    need(not r23(((1, 1, 0), (1, 0, 1))), "common-factor")
    need(r23(((1, 1), (0, 2))), "line-boundary")
    dneg = [profile(NEG)] * 2
    need(capacity_count(dneg, 0, (1, 2)) == 2, "hall-subset")
    need(failures(dneg) == [(0, (1,), 2)], "strict-capacity")
    need(failures([profile(EX)] * 2) == [(0, (2,), 2), (2, (0,), 2)], "critical-hall")
    need(upper_cells(NEG, NC) == [((0, 1, 2), 1), ((0, 2, 3), 1)], "upper-facets")
    cells = upper_cells(EX, HEIGHT)
    need(len(cells) == 15 and all(v == 1 and len(c) == 4 for c, v in cells), "critical-volume")
    need(unimod(EX, HEIGHT) and not unimod(EX, BAD), "unimodularity")
    need(((3, 5, 6, 9), 2) in upper_cells(EX, BAD), "bad-tetrahedron")
    square = ((2, 0, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1))
    need(not unimod(square, (0, 0, 0, 0)), "nonsimplicial")
    need(not unimod(NEG, (0, 0, 0, 0)), "nonsimplicial")
    gg = tuple(degree_grid(2, 2))
    need(len(gg) == 6 and len(set(gg)) == 6 and all(sum(p) == 2 for p in gg), "lattice")
    poss = []
    heights = (0, 1, 0, 0, 0, 0)
    for k in range(2, len(gg) + 1):
        for subset in itertools.combinations(gg, k):
            if profile(subset) == dneg[0] and r23(subset):
                poss.append(subset)
    need(len(poss) == 2, "forced-supports")
    good = [s for s in poss if unimod(s, [heights[gg.index(p)] for p in s])]
    need(len(good) == 1 and set(good[0]) == set(NEG), "regular-fiber")
    rays = rays2(2)
    need(len(rays) == 12 and NUT in rays and (0, 1, F(1, 2)) in rays, "arrangement-rays")
    need(min(width(NEG, u) for u in rays) == 1, "minimum-width")
    need(max(2 * defect(NEG, u) for u in rays) == 1 < F(3, 2), "negative-threshold")
    for h in range(1, 4):
        terms = lines(NEG, (0, 0, h, 0), NUT)
        need(bends(terms) == [(F(h), 1)], "negative-bend")
        for r in (0, F(1, 2), 1, 2, 4):
            need(jensen(terms, r) == F(max(0, r - h), 2), "negative-count")
    for s in (0, 1, 2):
        terms = lines(EX, HEIGHT, EXU, s)
        ev = bends(terms)
        need(ev == [(F(94 - s), 1), (F(211 - s), 1)], "critical-bend")
        for r in (0, 1, 93, 94, 95, 208, 211, F(425, 2), 500):
            nf = F(max(0, r - 94 + s) + max(0, r - 211 + s), 2)
            need(jensen(terms, r) == nf, "jensen-both-ends")
            need(from_bends(ev, r) == nf, "mass-count")
            need(jensen([(v, 0) for v in EXU], r) == r, "characteristic")
    t = [(0, 0), (2, 1), (3, -3)]
    need(value(t, -2) == 0, "max-plus")
    need(bends(t) == [(F(-1, 2), 2), (F(4), 1)], "multiplicity")
    need(from_bends(bends(t), 5) == 5, "negative-event")
    need(2 * defect(EX, EXU) == F(4, 3) and 3 * defect(EX, EXU) == 2 > F(4, 3), "strict-excess")
    need(failures([profile(EX)] * 3) and not failures([profile(EX)]), "three-divisors")
    print("critical: 15 unimodular tetrahedra; bends 94,211; defects 4/3 and 2")
    print("negative: 12 rays, 1 regular support; maximum 1 < 3/2")
    for w in itertools.product(range(2), repeat=4):
        if spread(w):
            need(3 * defect(EX, w) <= 1, "binary-directions-insufficient")

    walls3, row3, prim3 = rays3_with_prim(3)
    half = (0, F(1, 2), 1, F(1, 2))
    need(walls3 == 61 and len(row3) == 1010 and half in row3, "cubic-ray-table")
    opt3 = [u for u in row3 if width(EX, u) == 1]
    need(len(opt3) == 6 and min(width(EX, u) for u in row3) == 1, "cubic-direction-optimum")
    payload = ";".join(",".join(str(x) for x in r) for r in prim3).encode("ascii")
    need(hashlib.sha256(payload).hexdigest() == CUBIC_RAY_DIGEST, "cubic-ray-digest")

    small = [(p, q) for p, q in itertools.combinations(degree_grid(1, 2), 2)
             if profile((p, q))[0] == (1,)]
    need(len(small) == 1 and set(small[0]) == {(1, 1), (0, 2)}, "line-partial-data")
    need(unimod(small[0], (1, 0)) and defect(small[0], (0, 1)) == F(1, 2), "line-obstruction")

    # Single-vertex partial plane reading allows primitive edge support with zero width.
    edge_vec = tuple(FREE2[0][i] - FREE2[1][i] for i in range(3))
    need(profile(FREE2)[0] == (1,) and r23(FREE2) and math.gcd(*edge_vec) == 1, "free-plane-support")
    need(width(FREE2, (0, 2, 1)) == 0 and 2 * defect(FREE2, (0, 2, 1)) == 2 > F(3, 2), "free-plane-excess")

    # Priority certificate for Cao Remarks 5.11 / 5.17: complete cubic data lock total defect <= 1.
    d511 = diff_sum(REM511_A, REM511_B)
    need(all(v in d511 for v in ((3, -3, 0), (-3, 3, 0), (3, 0, -3), (-3, 0, 3), (0, 3, -3), (0, -3, 3))),
         "priority-diff-body")
    need(failures([profile(REM511_S1), profile(REM511_S2)]) == [(1, (0,), 2)], "priority-hall")
    h1 = tuple(-sum(x * x for x in p) for p in REM511_S1)
    h2 = tuple(-sum(x * x for x in p) for p in REM511_S2)
    need(len(upper_cells(REM511_S1, h1)) == 3 and unimod(REM511_S1, h1), "priority-lift-a")
    need(len(upper_cells(REM511_S2, h2)) == 4 and unimod(REM511_S2, h2), "priority-lift-b")
    need(defect(REM511_S1, (0, 2, 1)) + defect(REM511_S2, (0, 2, 1)) == 1, "priority-equality")
    print("cubic comparison: 61 walls, 1010 normalized rays, 6 optima; Remark 5.11 lock verified")


# Mutation catalogue: change only the executable prefix above this delimiter.
MUTATIONS = [
    ("i * j for i, j", "i + j for i, j", "pairing"),
    ("max(x) - min(x)", "max(x) + min(x)", "spread"),
    ("return spread(tuple(dot(p, u)", "return max(tuple(dot(p, u)", "newton-width"),
    ("d * spread(u)", "d + spread(u)", "defect-scale"),
    ("upper - lower", "upper + lower", "two-ends"),
    ("max(a) - min(b)", "max(a) + max(b)", "two-ends"),
    ("(-1) ** i * x", "1 ** i * x", "oriented-volume"),
    ("if min(gaps) >= 0", "if max(gaps) <= 0", "upper-facets"),
    ("if x == 0)", "if x >= 0)", "upper-facets"),
    ("and v == 1 for c, v", "and v >= 1 for c, v", "unimodularity"),
    ("len(c) == len(points[0]) and", "len(c) >= len(points[0]) and", "nonsimplicial"),
    ("(d - 1) * (j == k)", "(d - 1) * (j == i)", "incidence"),
    ("max(p[k] for p in points) >= d - 1", "max(p[k] for p in points) >= d", "order-or-no-factor"),
    ("n < 2 or min", "n <= 2 or min", "common-factor"),
    ("n < 2 or min", "n < 1 or min", "line-boundary"),
    ("set(p[k]).issubset(subset)", "set(p[k]) == set(subset)", "hall-subset"),
    ("if m > len(s)", "if m >= len(s)", "strict-capacity"),
    ("c + shift * dot", "c - shift * dot", "critical-bend"),
    ("max(m * t + c for m, c", "min(m * t + c for m, c", "negative-bend"),
    ("value(terms, -r), 2)", "value(terms, r), 2)", "negative-count"),
    ("- value(terms, 0)", "+ value(terms, 0)", "negative-count"),
    ("F(d - b, a - c)", "F(b - d, a - c)", "negative-bend"),
    ("max(active) - min(active)", "int(max(active) != min(active))", "multiplicity"),
    ("r - abs(t)", "r - t", "negative-event"),
    ("F(m * max(0, r - abs(t)), 2)", "F(m * max(0, r - abs(t)), 1)", "mass-count"),
    ("for i in range(d + 1)", "for i in range(d)", "lattice"),
    ("sign * y, -sign * x", "sign * y, sign * x", "arrangement-rays"),
    ("b * z - c * y", "b * z + c * y", "cubic-ray-table"),
    ("a1[i] - a2[i] + b1[i] - b2[i]", "a1[i] - a2[i] + b1[i] + b2[i]", "priority-diff-body"),
    ("prims.add(prim(tuple(j - min(v) for j in v)))",
     "prims.add(prim(tuple(j + min(v) for j in v)))", "cubic-ray-digest"),
    ("width(FREE2, (0, 2, 1)) == 0", "width(FREE2, (0, 2, 1)) == 1", "free-plane-excess"),
    ("h1 = tuple(-sum(x * x for x in p) for p in REM511_S1)",
     "h1 = tuple(sum(x * x for x in p) for p in REM511_S1)", "priority-lift-a"),
]


def run_mutants():
    src = Path(__file__).read_text(encoding="ascii")
    prefix, mark, suffix = src.partition("# Mutation catalogue:")
    need(bool(mark), "delimiter")
    with tempfile.TemporaryDirectory() as td:
        for i, (old, new, tag) in enumerate(MUTATIONS):
            need(prefix.count(old) == 1, "unique-edit-" + str(i))
            path = Path(td, "mutant_%02d.py" % i)
            path.write_bytes((prefix.replace(old, new) + mark + suffix).encode("ascii"))
            args = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                args.append("-O")
            r = subprocess.run(args + [str(path), "--core"], capture_output=True, timeout=30)
            sig = ("MATH-FAIL " + tag + "\n").encode("ascii")
            if r.returncode != 73 or r.stderr != sig:
                print("unexpected mutation result", i + 1, r.returncode, r.stderr, file=sys.stderr)
                raise SystemExit(74)
    print("physical source mutations: %d/%d killed by designated mathematical checks" %
          (len(MUTATIONS), len(MUTATIONS)))


if __name__ == "__main__":
    core()
    if sys.argv[1:] != ["--core"]:
        run_mutants()
