"""Exact finite controls for radial embeddings, contraction ratios, and local homology.

Run with -B -S, optionally -O, and optionally --mutate. Mutants change real
model code in temporary files. Finite tests are not a proof about all spaces.
"""
from __future__ import annotations

import ast
import hashlib
import itertools
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from fractions import Fraction as Q


def coord(arm, u):
    return (-1 if u == 0 else arm, u)


def tree_distance(a, b):
    i, u = a
    j, v = b
    if i == j:
        return abs(u - v)
    return u + v


def tree_radial(p, a, t):
    i, u = p
    j, v = a
    if i == j:
        return coord(i, (1 - t) * u + t * v)
    left = u - t * (u + v)
    if left >= 0:
        return coord(i, left)
    return coord(j, -left)


def affine(p, x, t):
    return tuple((1 - t) * a + t * b for a, b in zip(p, x))


def norm_square(x, y):
    return sum((a - b) ** 2 for a, b in zip(x, y))


def signed_strip(p, r, t):
    return (1 - t) * p - t * r


def book_volumes(weights, dim, t, p):
    k = weights.index(min(weights))
    lo = signed_strip(p, 2, t)
    hi = signed_strip(p, 1, t)
    image = (hi - lo) * (2 * t) ** dim * weights[k]
    source = 2 ** dim * (sum(weights) - weights[k])
    return lo, hi, source, image


def ray_mass(a, b, k):
    return Q(b ** (k + 1) - a ** (k + 1), k + 1)


def waist_pair(h):
    start = ray_mass(1, 1 + h, 1)
    end = ray_mass(0, Q(h, 2), 1)
    return start, end


def triangulation(side, offset, stride):
    def point(x, y):
        return (x + offset) + stride * (y + offset)
    facets = []
    for y in range(side):
        for x in range(side):
            a, b = point(x, y), point(x + 1, y)
            c, d = point(x, y + 1), point(x + 1, y + 1)
            facets.extend([(a, b, d), (a, c, d)])
    return facets


def simplices(facets):
    ans = set()
    for facet in facets:
        for k in range(1, len(facet) + 1):
            ans.update(itertools.combinations(sorted(facet), k))
    return ans


def cells(k, omitted, dim):
    return sorted(s for s in k if len(s) == dim + 1 and s not in omitted)


def xor_rank(vectors):
    pivots = {}
    for vector in vectors:
        while vector:
            pivot = vector.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = vector
                break
            vector ^= pivots[pivot]
    return len(pivots)


def boundary(k, omitted, dim):
    low = {s: j for j, s in enumerate(cells(k, omitted, dim - 1))}
    columns = []
    for cell in cells(k, omitted, dim):
        v = 0
        for i in range(len(cell)):
            face = cell[:i] + cell[i + 1:]
            if face in low:
                v ^= 1 << low[face]
        columns.append(v)
    return columns


def betti(k, omitted, dim):
    n = len(cells(k, omitted, dim))
    return n - xor_rank(boundary(k, omitted, dim)) - xor_rank(boundary(k, omitted, dim + 1))


def multiply(columns, v):
    w = 0
    for i, col in enumerate(columns):
        if v & (1 << i):
            w ^= col
    return w


def complement(k, vertex):
    return {s for s in k if vertex not in s}


def chain_vector(k, sub, dim, support):
    return sum(1 << i for i, s in enumerate(cells(k, sub, dim)) if s in support)


def fundamental(k, sub, support):
    v = chain_vector(k, sub, 2, support)
    cols = boundary(k, sub, 3)
    return multiply(boundary(k, sub, 2), v) == 0 and xor_rank(cols + [v]) > xor_rank(cols)


class Failure(Exception):
    pass


def test(ok, label):
    if not ok:
        raise Failure(label)


def checks():
    half = Q(1, 2)
    z = coord(9, 0)
    test(z == (-1, 0), "vertex")
    test(tree_distance((1, 2), (1, 5)) == 3, "same metric")
    test(tree_distance((1, 2), (2, 5)) == 7, "cross metric")
    test(tree_radial((2, 2), (2, 6), Q(1, 4)) == (2, 3), "same path")
    test(tree_radial((1, 3), (2, 1), Q(1, 4)) == (1, 2), "before vertex")
    test(tree_radial((1, 1), (2, 3), half) == (2, 1), "after vertex")
    pts = [z] + [coord(i, Q(n)) for i in range(3) for n in (1, 2)]
    tc = 0
    for p, a, b in itertools.product(pts, repeat=3):
        for t in (Q(0), Q(1, 3), half, Q(2, 3), Q(1)):
            u, v = tree_radial(p, a, t), tree_radial(p, b, t)
            test(tree_distance(u, v) <= t * tree_distance(a, b), "tree convexity")
            test(tree_distance(p, u) == t * tree_distance(p, a), "length parameter")
            tc += 1
    test(affine((1, 0), (4, 3), Q(1, 3)) == (2, 1), "flat affine")
    test(norm_square((1, 2), (4, 6)) == 25, "flat norm")
    verts = ((0, 0), (4, 0), (0, 4), (1, 2))
    pc = 0
    for p, a, q, b in itertools.product(verts, repeat=4):
        for t in (Q(1, 4), half, Q(3, 4)):
            u, v = affine(p, a, t), affine(q, b, t)
            test(u[0] >= 0 and u[1] >= 0 and sum(u) <= 4, "convex triangle")
            # Squared Jensen dominates the squared norm of an affine combination.
            test(norm_square(u, v) <= (1 - t) * norm_square(p, q) + t * norm_square(a, b), "Jensen")
            # Check the true (unsquared) Busemann inequality without square roots.
            A, B = norm_square(p, q), norm_square(a, b)
            excess = norm_square(u, v) - (1 - t) ** 2 * A - t ** 2 * B
            test(excess <= 0 or excess ** 2 <= 4 * (1 - t) ** 2 * t ** 2 * A * B, "flat convexity")
            if p == q:
                test(norm_square(u, v) == t ** 2 * norm_square(a, b), "flat radial")
            pc += 1
    # An off-axis apex sweeps a two-dimensional strip; on-axis the map collides.
    t1, t2 = Q(2, 3), Q(1, 3)
    test(affine((0, 0), (1, 0), t1) == affine((0, 0), (2, 0), t2), "collinear control")
    quad = {affine((0, 3), (s, 0), t) for s in range(-3, 4) for t in (Q(1, 3), half, Q(1))}
    test(len(quad) == 21, "transverse strip")
    test(signed_strip(12, 2, Q(3, 4)) == Q(3, 2), "seam coordinate")
    lo, hi, den, num = book_volumes([4, 2, 9, 5], 2, Q(3, 4), 12)
    test((lo, hi) == (Q(3, 2), Q(9, 4)), "slab endpoints")
    test(den == 72, "book source")
    test(num == Q(27, 8), "book image")
    bc = 0
    for weights in ([1, 1, 1], [8, 2, 3], [5, 7, 3, 9]):
        for d in range(5):
            t = Q(127, 128)
            lo, hi, den, num = book_volumes(weights, d, t, 384)
            test(0 < lo < hi and hi - lo == t, "seam width")
            test(Q(num, den) <= Q(t ** (d + 1), len(weights) - 1), "lightest sheet")
            for n in range(1, 33):
                test(num < t ** n * den, "book contraction fails")
                bc += 1
    test(ray_mass(1, 3, 2) == Q(26, 3), "power primitive")
    test(waist_pair(half) == (Q(5, 8), Q(1, 32)), "waist intervals")
    rc = 0
    for n in range(1, 25):
        h = Q(1, 2 ** n)
        den, num = waist_pair(h)
        test(num < Q(den, 2 ** n), "waist contraction fails")
    for a, b, p, k, t in itertools.product(range(3), (3, 4), (0, 1, 3), range(5), (Q(1, 3), half, Q(1))):
        aa, bb = affine((p,), (a,), t)[0], affine((p,), (b,), t)[0]
        test(ray_mass(aa, bb, k) >= t ** (k + 1) * ray_mass(a, b, k), "weighted ray")
        if p == 0:
            test(ray_mass(aa, bb, k) == t ** (k + 1) * ray_mass(a, b, k), "sharp radial weight")
        rc += 1
    fac = triangulation(4, 0, 5)
    test(len(fac) == 32 and (0, 1, 6) in fac and (0, 5, 6) in fac, "mesh")
    k = simplices(fac)
    test([len(cells(k, set(), j)) for j in range(3)] == [25, 56, 32], "face closure")
    test(xor_rank([3, 5, 6, 8]) == 3, "binary elimination")
    test(multiply([3, 5, 6], 5) == 5, "binary application")
    test(betti(k, set(), 0) == 1 and betti(k, set(), 1) == betti(k, set(), 2) == 0, "disk homology")
    inner = simplices(triangulation(2, 1, 5))
    inner_facets = {s for s in inner if len(s) == 3}
    test(inner <= k and len(inner_facets) == 8, "smaller disk")
    test(chain_vector(inner, set(), 2, inner_facets) == 255, "chain projection")
    lc = 0
    for vertex in range(25):
        sub = complement(k, vertex)
        test((vertex,) not in sub and len(sub) < len(k), "point complement")
        interior = int(0 < vertex % 5 < 4 and 0 < vertex // 5 < 4)
        test(betti(k, sub, 2) == interior, "local degree")
        test(betti(sub, set(), 1) == interior, "punctured link")
        local = inner_facets.intersection(cells(k, sub, 2))
        test(fundamental(k, sub, local) == (vertex == 12), "embedded carrier")
        if (vertex,) in inner:
            ys = complement(inner, vertex)
            test(fundamental(inner, ys, inner_facets) == (vertex == 12), "intrinsic carrier")
        cols = boundary(k, sub, 1)
        test(all(multiply(cols, col) == 0 for col in boundary(k, sub, 2)), "boundary squared")
        lc += 1
    tet = simplices([(0, 1, 2, 3)])
    bdry = tet - {(0, 1, 2, 3)}
    test(betti(bdry, set(), 2) == 1 and betti(tet, set(), 2) == 0, "ceiling needed")
    # The finite-intersection detection map in degree one on a subdivided interval.
    path = simplices([(0, 1), (1, 2), (2, 3), (3, 4)])
    A, B = complement(path, 1), complement(path, 3)
    both = A.intersection(B)
    test(betti(path, both, 1) == 2 and betti(path, A, 1) == betti(path, B, 1) == 1, "MV dimensions")
    left, right = {(0, 1), (1, 2)}, {(2, 3), (3, 4)}
    for support, expected in ((left, (1, 0)), (right, (0, 1)), (left | right, (1, 1))):
        vector = chain_vector(path, both, 1, support)
        test(multiply(boundary(path, both, 1), vector) == 0, "MV cycle")
        restrictions = []
        for sub in (A, B):
            v = chain_vector(path, sub, 1, support)
            test(multiply(boundary(path, sub, 1), v) == 0, "MV projected cycle")
            restrictions.append(int(v != 0))
        test(tuple(restrictions) == expected, "MV joint detection")
    return "tree=%d triangle=%d book=%d weighted-ray=%d local-homology=%d" % (tc, pc, bc, rc, lc)


# Physical mutation specifications follow; they never change an oracle.
MUTATIONS = [
    ("-1 if u == 0 else arm", "arm", "vertex"),
    ("return abs(u - v)", "return u + v", "same metric"),
    ("return u + v\n", "return abs(u - v)\n", "cross metric"),
    ("(1 - t) * u + t * v", "t * u + (1 - t) * v", "same path"),
    ("u - t * (u + v)", "u - t * v", "before vertex"),
    ("coord(i, left)", "coord(j, left)", "before vertex"),
    ("coord(j, -left)", "coord(i, -left)", "after vertex"),
    ("(1 - t) * a + t * b", "t * a + (1 - t) * b", "flat affine"),
    ("(a - b) ** 2", "abs(a - b)", "flat norm"),
    ("(1 - t) * p - t * r", "(1 - t) * p + t * r", "seam coordinate"),
    ("min(weights)", "max(weights)", "book source"),
    ("signed_strip(p, 2, t)", "signed_strip(p, 3, t)", "slab endpoints"),
    ("signed_strip(p, 1, t)", "signed_strip(p, 0, t)", "slab endpoints"),
    ("(2 * t) ** dim", "(2 * t) ** (dim + 1)", "book image"),
    ("(hi - lo)", "(hi + lo)", "book image"),
    ("sum(weights) - weights[k]", "sum(weights)", "book source"),
    ("k + 1), k + 1)", "k + 1), k + 2)", "power primitive"),
    ("ray_mass(1, 1 + h, 1)", "ray_mass(0, h, 1)", "waist intervals"),
    ("ray_mass(0, Q(h, 2), 1)", "ray_mass(0, h, 1)", "waist intervals"),
    ("(y + offset)", "(y - offset)", "smaller disk"),
    ("(a, c, d)", "(b, c, d)", "mesh"),
    ("range(1, len(facet) + 1)", "range(1, len(facet))", "face closure"),
    ("and s not in omitted", "and True", "local degree"),
    ("return len(pivots)", "return len(pivots) + 1", "binary elimination"),
    ("face = cell[:i] + cell[i + 1:]", "face = cell[:i] + cell[i + 2:]", "boundary squared"),
    ("return n - xor_rank", "return n + xor_rank", "disk homology"),
    ("v & (1 << i)", "v == (1 << i)", "binary application"),
    ("vertex not in s", "vertex in s", "point complement"),
    ("if s in support", "if s not in support", "chain projection"),
    ("xor_rank(cols + [v]) > xor_rank(cols)", "xor_rank(cols + [v]) >= xor_rank(cols)", "embedded carrier"),
]


def audit(raw):
    raw.decode("ascii")
    test(b"\r" not in raw and raw.endswith(b"\n"), "LF source")
    test(max(map(len, raw.splitlines())) <= 115, "source width")
    tree = ast.parse(raw)
    for node in ast.walk(tree):
        test(not isinstance(node, (ast.Div, ast.Assert)), "no division or assert")
        if isinstance(node, ast.Constant):
            test(not isinstance(node.value, (float, complex)), "no inexact literal")


def execute(path, optimized):
    flags = ["-B", "-S"] + (["-O"] if optimized else [])
    env = dict(os.environ, PYTHONIOENCODING="utf-8")
    return subprocess.run([sys.executable] + flags + [str(path), "--child"], env=env, capture_output=True)


def mutate(raw):
    body, tail = raw.decode("ascii").split("# Physical mutation specifications follow;", 1)
    core, tests = body.split("class Failure(Exception):", 1)
    with TemporaryDirectory() as tmp:
        for index, (old, new, label) in enumerate(MUTATIONS, 1):
            test(core.count(old) == 1, "mutation locator %d" % index)
            edited = core.replace(old, new) + "class Failure(Exception):" + tests
            edited += "# Physical mutation specifications follow;" + tail
            path = Path(tmp, "case_%02d.py" % index)
            path.write_bytes(edited.encode("ascii"))
            expected = ("FAIL " + label + "\n").encode("ascii")
            for opt in (False, True):
                out = execute(path, opt)
                observed = out.returncode, out.stdout, out.stderr
                test(observed == (3, expected, b""), "mutant diagnostic %d" % index)
            print("KILL %02d %s" % (index, label))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    args = sys.argv[1:]
    test(args in ([], ["--child"], ["--mutate"]), "usage")
    raw = Path(__file__).read_bytes()
    if args != ["--child"]:
        audit(raw)
    summary = checks()
    print("PASS " + summary)
    if args == ["--mutate"]:
        ordinary, optimized = [execute(Path(__file__), x) for x in (False, True)]
        test(ordinary.returncode == optimized.returncode == 0, "clean exits")
        test(ordinary.stdout == optimized.stdout and ordinary.stderr == optimized.stderr == b"", "clean bytes")
        mutate(raw)
        print("MUTANTS %d/%d in both modes" % (len(MUTATIONS), len(MUTATIONS)))
        print("clean-output-sha256 " + hashlib.sha256(ordinary.stdout).hexdigest())


if __name__ == "__main__":
    try:
        main()
    except Failure as exc:
        print("FAIL " + str(exc))
        sys.exit(3)
