"""Exact tests of coordinate truncations, local bounds, and extended enclosures."""

import argparse
import ast
import itertools
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q


class VerificationError(Exception):
    pass


def check(condition, label):
    if not condition:
        raise VerificationError(label)


NEG = (-1, Q(0))
POS = (1, Q(0))


def f(value):
    return (0, Q(value))


def point(*values):
    return tuple(f(x) for x in values)


def negate(x):
    return (-x[0], -x[1])


def reverse(p):
    return tuple(negate(x) for x in p)


def le(a, b):
    return all(x <= y for x, y in zip(a, b))


def lt(a, b):
    return all(x < y for x, y in zip(a, b))


def mx(a, b):
    return tuple(max(x, y) for x, y in zip(a, b))


def mn(a, b):
    return tuple(min(x, y) for x, y in zip(a, b))


def maximal(candidates):
    pts = set(candidates)
    return frozenset(p for p in pts if not any(p != q and le(p, q) for q in pts))


def put(u, i, a):
    return u[:i] + (a,) + u[i + 1:]


def upper_update(old, p, top):
    pool = []
    for u in old:
        if not lt(p, u):
            pool.append(u)
            continue
        for i in range(len(u)):
            cap = put(u, i, p[i])
            v = top(cap)
            if v is not None:
                pool.append(v)
    return maximal(pool)


def batch(data, dim, top):
    candidates = []
    for choices in itertools.product(range(dim), repeat=len(data)):
        v = (POS,) * dim
        for p, i in zip(data, choices):
            v = put(v, i, min(v[i], p[i]))
        u = top(v)
        if u is not None:
            candidates.append(u)
    return maximal(candidates)


def column(n, i, sign=1):
    return tuple(Q(sign if j == i else 0) for j in range(n))


def rectangle(lo, hi):
    n = len(lo)
    rows = []
    for i in range(n):
        if hi[i] is not None:
            rows.append((column(n, i), Q(hi[i])))
        if lo[i] is not None:
            rows.append((column(n, i, -1), -Q(lo[i])))
    return tuple(rows)


def dot(a, x):
    return sum((b * y for b, y in zip(a, x)), Q(0))


def inside(rows, x):
    return all(dot(a, x) < b for a, b in rows)


def weak(rows, x):
    return all(dot(a, x) <= b for a, b in rows)


def combine(rows):
    result = {}
    for a, b, strict in rows:
        key = (a, b)
        result[key] = result.get(key, False) or strict
    return [(a, b, strict) for (a, b), strict in result.items()]


def project(rows):
    """Eliminate the last variable, retaining strict and weak inequalities."""
    upper = [(a, b, s) for a, b, s in rows if a[-1] > 0]
    lower = [(a, b, s) for a, b, s in rows if a[-1] < 0]
    result = [(a[:-1], b, s) for a, b, s in rows if not a[-1]]
    for a, b, s in upper:
        for c, d, t in lower:
            v, w = -c[-1], a[-1]
            h = tuple(v * x + w * y for x, y in zip(a[:-1], c[:-1]))
            result.append((h, v * b + w * d, s or t))
    return combine(result)


def feasible(rows, n):
    for _ in range(n):
        rows = project(rows)
    return all(b > 0 if s else b >= 0 for a, b, s in rows)


def supremum(rows, n, i):
    """Coordinate supremum on a known nonempty weak polyhedron."""
    axes = (i,) + tuple(j for j in range(n) if j != i)
    data = [(tuple(a[j] for j in axes), b, False) for a, b in rows]
    for _ in range(n - 1):
        data = project(data)
    bounds = [Q(b, a[0]) for a, b, s in data if a[0] > 0]
    return f(min(bounds)) if bounds else POS


def poly_top(rows, cap):
    n = len(cap)
    if NEG in cap:
        return None
    cuts = [(column(n, i), x[1]) for i, x in enumerate(cap) if x[0] == 0]
    rows = tuple(rows) + tuple(cuts)
    if not feasible([(a, b, True) for a, b in rows], n):
        return None
    return tuple(supremum(rows, n, i) for i in range(n))


def box_top(lo, hi, cap):
    v = mn(hi, cap)
    return v if lt(lo, v) else None


def lower_update(old, p, negated_top):
    result = upper_update({reverse(x) for x in old}, reverse(p), negated_top)
    return frozenset(reverse(x) for x in result)


def survives(data, z):
    return not any(le(p, z) for p in data)


def covered(u, z):
    return any(lt(z, top) for top in u)


def envelope(lower, upper, z):
    return any(le(l, z) for l in lower) and any(le(z, u) for u in upper)


def compatible(face, p):
    return all(end is None or value <= end for end, value in zip(face, p))


def free(face, p):
    return tuple(value for end, value in zip(face, p) if end is None)


def face_upper(face, data):
    cuts = [free(face, p) for p in data if compatible(face, p)]
    d = face.count(None)
    if not d:
        return frozenset() if cuts else frozenset([()])
    top = lambda v: box_top((NEG,) * d, (POS,) * d, v)
    return batch(cuts, d, top)


def chart(v):
    sign, x = v
    return Q(sign) if sign else Q(x, 1 + abs(x))


def unchart(a):
    if abs(a) == 1:
        return POS if a > 0 else NEG
    return f(Q(a, 1 - abs(a)))


def dist_diag(x, y):
    return Q(abs(x + y), 2)


def mesh_error(knots):
    return max(Q(b - a, 2) for a, b in zip(knots, knots[1:]))


def square_member(knots, x, y):
    return any(a <= x <= b and -b <= y <= -a for a, b in zip(knots, knots[1:]))


def basic_tests():
    z = point(0, 0)
    a, b = point(1, 2), point(2, 1)
    check(le(z, point(0, 1)) and not le(a, b) and le(z, z), "product weak order")
    check(not lt(z, point(0, 1)) and lt(z, a), "strict in every coordinate")
    check(mx(a, b) == point(2, 2) and mn(a, b) == point(1, 1), "coordinate lattice")
    check(maximal([z, a, b, a]) == {a, b}, "maximal antichain")
    check(negate(NEG) == POS and negate(f(2)) == f(-2), "order reflection")
    check(put(a, 1, f(4)) == point(1, 4), "coordinate replacement")
    check(not survives([z], z) and survives([a], z), "weak dominance excludes data")
    check(covered([a], z) and not covered([a], point(1, 0)), "strict zone")
    t = lambda cap: box_top(z, point(4, 4), cap)
    init = {point(4, 4)}
    want = {point(1, 4), point(4, 1)}
    check(upper_update(init, point(1, 1), t) == want, "split all children")
    check(upper_update(want, point(1, 1), t) == want, "equal-coordinate retention")
    check(upper_update(init, z, t) == set() and not t(point(0, 1)), "zero interior discard")
    check(t(point(7, 2)) == point(4, 2), "clip by box")
    check(batch([point(2, 2), point(1, 1)], 2, t) == want, "batch cap intersection")
    check(envelope([z], [a], a) and not envelope([z], [a], b), "closed two-sided envelope")
    check(not envelope([point(1, 1)], [a], z), "lower cover necessary")
    # Equality on one cap must not cause an active update even if a different coordinate is smaller.
    calls = []
    def observed(cap):
        calls.append(cap)
        return t(cap)
    check(upper_update(init, point(4, 0), observed) == init and not calls, "inactive equality")


def poly_tests():
    r = rectangle([0, 0], [4, 4]) + (((Q(2), -Q(1)), Q(2)),)
    top = lambda v: poly_top(r, v)
    check(top((POS, POS)) == point(3, 4), "inclined top")
    check(top((POS, f(1))) == point(Q(3, 2), 1), "rational slope projection")
    check(top((POS, f(0))) is None, "weak boundary without interior")
    check(top((NEG, POS)) is None, "impossible negative infinite cap")
    check(inside(r, (Q(1), Q(1))) and not inside(r, (Q(1), Q(0))), "interior strict")
    check(weak(r, (Q(1), Q(0))) and not weak(r, (Q(3), Q(0))), "weak support")
    check(column(3, 1, -1) == (0, -1, 0), "signed coordinate rows")
    check(dot((2, -1), (3, 2)) == 4, "weighted support")
    pts = [p for p in itertools.product(range(5), repeat=2) if weak(r, p)]
    for x, y in itertools.product(pts, repeat=2):
        check(weak(r, mx(x, y)) and weak(r, mn(x, y)), "weighted lattice")
    check(combine([((1,), 4, True), ((1,), 4, False)]) == [((1,), 4, True)], "strict coalescing")
    rows = [((1,), 0, True), ((-1,), 0, False)]
    check(not feasible(rows, 1), "project strict equality")
    check(feasible([((1,), 0, False), ((-1,), 0, False)], 1), "weak singleton retained")
    check(not feasible([((0, 1), 0, True), ((0, -1), 0, False)], 2), "nested strict projection")
    check(not feasible([((1, 0), 0, True), ((-1, 0), 0, False)], 2), "zero rows retained")
    check(feasible([((1,), 1, True), ((-1,), 0, True)], 1), "positive width")
    check(supremum([((1,), Q(4)), ((2,), Q(3))], 1, 0) == f(Q(3, 2)), "tightest upper row")
    check(poly_top((((Q(2), -Q(1)), Q(0)),), (POS, f(5))) == point(Q(5, 2), 5), "mixed ray bounded")
    check(poly_top((((Q(2), -Q(1)), Q(0)),), (f(3), POS)) == (f(3), POS), "mixed ray unbounded")
    data = [point(2, 1), point(1, 2), point(2, 2), point(2, 1)]
    q = {top((POS, POS))}
    for i, p in enumerate(data):
        q = upper_update(q, p, top)
        check(q == batch(data[:i + 1], 2, top), "incremental versus branch enumeration")
        for h in itertools.product(range(1, 12), repeat=2):
            x = tuple(Q(k, 3) for k in h)
            if inside(r, x):
                z = point(*x)
                check(covered(q, z) == survives(data[:i + 1], z), "inclined strict coverage")
    # Three-dimensional diagonal corridor, independently expected corners.
    d = rectangle([0] * 3, [4] * 3)
    for i, j in itertools.permutations(range(3), 2):
        a = tuple(Q(int(k == i) - int(k == j)) for k in range(3))
        d += ((a, Q(2)),)
    t = lambda v: poly_top(d, v)
    seq = [point(1, 2, 3), point(2, 2, 1)]
    expected = {point(2, 4, 3), point(3, 3, 1), point(4, 2, 4)}
    check(batch(seq, 3, t) == expected, "three dimensional corridor")
    check(upper_update(upper_update({t((POS,) * 3)}, seq[1], t), seq[0], t) == expected, "reverse order")
    count = 0
    for h in itertools.product(range(1, 8), repeat=3):
        x = tuple(Q(k, 2) for k in h)
        if inside(d, x):
            count += 1
            z = point(*x)
            check(covered(expected, z) == survives(seq, z), "corridor grid")
    check(count == 175, "corridor interior count")


def bad_shape_tests():
    tri = rectangle([0, 0], [2, 2]) + (((1, 1), 2),)
    edge = [(Q(k, 12), 2 - Q(k, 12)) for k in range(1, 24)]
    for x in edge:
        check(weak(tri, x) and not inside(tri, x), "sloping face")
        check(inside(tri, tuple(v - Q(1, 25) for v in x)), "approachable sloping face")
        check(not weak(tri, (x[0], x[1] + Q(1, 100))), "face maximal certificate")
    for x, y in itertools.combinations(edge, 2):
        check(not le(x, y) and not le(y, x) and not weak(tri, mx(x, y)), "face antichain")
    # x + y - z <= 1, cube [0,3]^3. (1,1,1) is not maximal before the interior cut.
    rows = rectangle([0] * 3, [3] * 3) + (((1, 1, -1), 1),)
    p = (Q(3, 4), Q(3, 4), Q(1))
    check(inside(rows, p) and weak(rows, (1, 1, 2)), "mixed facet needs its cut")
    face = [(1 + Q(k, 40), 1 - Q(k, 40), Q(1)) for k in range(-7, 8)]
    for x in face:
        w = tuple(v - Q(1, 100) for v in x)
        check(inside(rows, w) and not le(p, w), "interior cut approachable")
        check(lt(p, (x[0], x[1], Q(101, 100))), "increase blocked by cut")
        check(not weak(rows, (x[0] + Q(1, 100), x[1], x[2])), "increase blocked by support")
    for u in ((1, 1), (2, 2), (2, 3)):
        for x in itertools.product([Q(i, 4) for i in range(13)], repeat=2):
            d = all(0 < v < 1 for v in x) or all(2 < v < 3 for v in x)
            check((d and lt(x, u)) == (d and not le((2, 2), x)), "nonunique two-box cover")
    check(lt((Q(1, 2), Q(1, 2)), (2, 2)) and not le((2, 2), (1, 1)), "inaccessible tip")


def infinity_tests():
    lo, hi = (NEG, NEG), (POS, POS)
    t = lambda v: box_top(lo, hi, v)
    up = {hi}
    u = upper_update(up, point(0, 0), t)
    check(u == {(POS, f(0)), (f(0), POS)}, "unbounded two-child split")
    check(upper_update(u, (f(0), POS), t) == u, "infinite inactive axis")
    check(upper_update(up, (NEG, f(3)), t) == {(POS, f(3))}, "negative infinite split")
    check(upper_update(up, lo, t) == set(), "bottom erases upper search")
    check(lower_update({lo}, hi, t) == set(), "top erases lower search")
    check(lower_update({lo}, (POS, f(3)), t) == {(NEG, f(3))}, "dual one-child split")
    semi = lambda v: box_top((f(0), NEG), (POS, f(2)), v)
    check(semi((f(3), POS)) == point(3, 2) and semi((f(0), POS)) is None, "one-sided box")
    for p in [point(0, 0), (f(0), POS), (NEG, f(3)), lo, hi]:
        u = upper_update(up, p, t)
        for z in itertools.product(map(f, [-1, 0, 1, 2, 3]), repeat=2):
            check(covered(u, z) == survives([p], z), "full finite slice")
    check(compatible((POS, None), (POS, f(1))), "compatible upper face")
    check(not compatible((NEG, None), (f(0), f(1))), "incompatible lower face")
    check(free((NEG, None, POS), point(1, 2, 3)) == (f(2),), "free projection")
    check(face_upper((NEG, POS), [point(0, 0)]) == {()}, "vertex survives")
    check(face_upper((POS, POS), [point(0, 0)]) == set(), "vertex dominated")
    check(face_upper((POS, None), [(POS, f(2))]) == {(f(2),)}, "top face threshold")
    check(face_upper((NEG, None), [(POS, f(2))]) == {(POS,)}, "bottom face unaffected")


def empty_upper_query(front, p):
    return not any(le(p, z) for z in front)


def open_rise(p, x):
    return all(a == NEG or a < b for a, b in zip(p, x))


def oracle_tests():
    lo, hi = (NEG, NEG), (POS, POS)
    top = lambda cap: box_top(lo, hi, cap)
    check(open_rise((NEG, f(1)), (NEG, POS)), "omitted coordinate at the bottom")
    check(not open_rise((NEG, f(1)), (POS, f(1))), "open cylinder equality")
    check(not empty_upper_query({point(1, 1)}, point(1, 1)), "weak oracle equality")
    cuts = [NEG] + [f(Q(k, 2)) for k in range(-3, 8, 2)]
    probes = list(itertools.product([NEG] + list(map(f, range(-1, 4))) + [POS], repeat=2))
    for front in [{point(0, 2), point(2, 0)}, {point(0, 0), point(2, 2)}, {(NEG, f(0)), (f(0), NEG)}]:
        u, l = {hi}, {lo}
        accepted = []
        dual_front = {reverse(z) for z in front}
        for p in itertools.product(cuts, repeat=2):
            if empty_upper_query(front, p):
                accepted.append(p)
                u = upper_update(u, p, top)
            if empty_upper_query(dual_front, p):
                l = lower_update(l, reverse(p), top)
            for z in probes:
                actual = any(le(z, v) for v in u)
                want = not any(open_rise(q, z) for q in accepted)
                check(actual == want, "open cylinders versus upper closures")
        for z in probes:
            want = any(le(x, z) for x in front) and any(le(z, x) for x in front)
            check(envelope(l, u, z) == want, "order hull on observed grid")
        for z in front:
            check(envelope(l, u, z), "oracle target containment")


def approximation_tests():
    lo, hi = (NEG, NEG), (POS, POS)
    top = lambda cap: box_top(lo, hi, cap)
    check(chart(NEG) == -1 and chart(POS) == 1 and chart(f(-2)) == Q(-2, 3), "compactification")
    for k in range(-8, 9):
        y = Q(k, 8)
        check(chart(unchart(y)) == y, "chart inversion")
    u, l = {hi}, {lo}
    knots = [Q(-1), Q(1)]
    for h in [Q(0), Q(-1, 2), Q(1, 2), Q(-3, 4), Q(-1, 4), Q(1, 4), Q(3, 4)]:
        p = (unchart(h), unchart(-h))
        prev_u, prev_l = u, l
        u = upper_update(u, p, top)
        l = lower_update(l, p, top)
        left = max(k for k in knots if k < h)
        right = min(k for k in knots if k > h)
        witness = (unchart(Q(left + h, 2)), unchart(-Q(right + h, 2)))
        check(envelope(prev_l, prev_u, witness) and not envelope(l, u, witness), "proper shrinking")
        knots = sorted(knots + [h])
        error = Q(0)
        for a, b in itertools.product((Q(i, 8) for i in range(-8, 9)), repeat=2):
            z = (unchart(a), unchart(b))
            check(envelope(l, u, z) == square_member(knots, a, b), "exact compact enclosure")
            if envelope(l, u, z):
                check(envelope(prev_l, prev_u, z), "nesting")
                error = max(error, dist_diag(a, b))
            if a == -b:
                check(envelope(l, u, z), "target retained")
        check(error == mesh_error(knots), "exact mesh distance")
    check(mesh_error(knots) == Q(1, 8), "final error")
    check(dist_diag(Q(1), Q(0)) == Q(1, 2), "distance to line")
    check(upper_update(u, (f(0), f(0)), top) == u, "redundant update not strict")


MUTATIONS = [
    ("omitted-cylinder", "a == NEG or a < b", "a < b"),
    ("oracle-strict", "any(le(p, z) for z in front)", "any(lt(p, z) for z in front)"),
    ("weak-coordinate", "all(x <= y for x, y", "all(x < y for x, y"),
    ("strict-coordinate", "all(x < y for x, y", "all(x <= y for x, y"),
    ("join-to-meet", "tuple(max(x, y) for x, y", "tuple(min(x, y) for x, y"),
    ("meet-to-join", "tuple(min(x, y) for x, y", "tuple(max(x, y) for x, y"),
    ("antichain-direction", "p != q and le(p, q)", "p != q and le(q, p)"),
    ("reflect-endpoint", "return (-x[0], -x[1])", "return (x[0], -x[1])"),
    ("reflect-value", "return (-x[0], -x[1])", "return (-x[0], x[1])"),
    ("replace-old", "u[:i] + (a,) + u[i + 1:]", "u[:i] + (u[i],) + u[i + 1:]"),
    ("activate-ties", "if not lt(p, u):", "if not le(p, u):"),
    ("drop-last-split", "for i in range(len(u)):", "for i in range(len(u) - 1):"),
    ("skip-reprojection", "v = top(cap)", "v = cap"),
    ("merge-caps-by-join", "min(v[i], p[i])", "max(v[i], p[i])"),
    ("flip-lower-facet", "column(n, i, -1), -Q(lo[i])", "column(n, i, 1), -Q(lo[i])"),
    ("interior-to-weak", "dot(a, x) < b for", "dot(a, x) <= b for"),
    ("support-to-strict", "dot(a, x) <= b for", "dot(a, x) < b for"),
    ("strict-coalescing", "result.get(key, False) or strict", "result.get(key, False) and strict"),
    ("projection-strictness", "v * b + w * d, s or t", "v * b + w * d, s and t"),
    ("projection-coeff", "v * x + w * y", "v * x - w * y"),
    ("projection-rhs", "v * b + w * d", "v * b - w * d"),
    ("drop-constant-rows", "in rows if not a[-1]]", "in rows if False]"),
    ("strict-feasibility", "b > 0 if s else b >= 0", "b >= 0 if s else b >= 0"),
    ("weak-feasibility", "b > 0 if s else b >= 0", "b > 0 if s else b > 0"),
    ("coordinate-supremum", "f(min(bounds)) if bounds", "f(max(bounds)) if bounds"),
    ("unbounded-ray", "if bounds else POS", "if bounds else NEG"),
    ("negative-cap", "if NEG in cap:", "if POS in cap:"),
    ("weak-degenerate-box", "if lt(lo, v) else None", "if le(lo, v) else None"),
    ("survival-boundary", "any(le(p, z) for p in data)", "any(lt(p, z) for p in data)"),
    ("zone-boundary", "any(lt(z, top) for top in u)", "any(le(z, top) for top in u)"),
    ("omit-lower-cover", "any(le(l, z) for l in lower) and", "True and"),
    ("face-compatibility", "value <= end for end", "value < end for end"),
    ("vertex-rule", "frozenset() if cuts else frozenset([()])", "frozenset([()]) if cuts else frozenset()"),
    ("chart-forward", "Q(x, 1 + abs(x))", "Q(x, 2 + abs(x))"),
    ("chart-inverse", "Q(a, 1 - abs(a))", "Q(a, 1 + abs(a))"),
    ("diagonal-distance", "Q(abs(x + y), 2)", "Q(abs(x - y), 2)"),
    ("mesh-constant", "Q(b - a, 2) for a, b", "Q(b - a, 1) for a, b"),
    ("square-closed-edge", "a <= x <= b and -b <= y <= -a", "a < x < b and -b < y < -a"),
]


def mutate(source):
    begin, end = source.split("\nMUTATIONS = [", 1)
    killed = []
    with tempfile.TemporaryDirectory(prefix="local_bounds_tests_") as directory:
        for label, old, new in MUTATIONS:
            check(begin.count(old) == 1, "mutation source ownership: " + label)
            path = pathlib.Path(directory).joinpath(label + ".py")
            path.write_bytes((begin.replace(old, new) + "\nMUTATIONS = [" + end).encode("ascii"))
            cmd = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                cmd.append("-O")
            result = subprocess.run(cmd + [str(path)], capture_output=True, timeout=90)
            check(result.returncode == 54 and b"CHECK FAILED:" in result.stderr,
                  "survived or non-mathematical failure: " + label + " " + str(result.stderr[-140:]))
            issue = result.stderr.decode("utf-8").strip().split("CHECK FAILED:", 1)[1].strip()
            style = {"line width", "LF encoding", "forbidden syntax", "floating constant", "no shebang"}
            check(issue not in style,
                  "style change is not a mathematical kill: " + label)
            killed.append(label + ": " + issue)
    print("Mutations killed:", str(len(killed)) + " of " + str(len(MUTATIONS)))
    print("Killed:", ", ".join(killed))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    source = pathlib.Path(__file__).read_bytes()
    check(b"\r" not in source and source.endswith(b"\n"), "LF encoding")
    content = source.decode("ascii")
    check(max(map(len, content.splitlines())) <= 115, "line width")
    check(not content.startswith("#!"), "no shebang")
    for n in ast.walk(ast.parse(content)):
        check(not isinstance(n, (ast.Div, ast.Assert)), "forbidden syntax")
        check(not (isinstance(n, ast.Constant) and isinstance(n.value, float)), "floating constant")
    basic_tests()
    poly_tests()
    bad_shape_tests()
    infinity_tests()
    approximation_tests()
    oracle_tests()
    print("Exact fixtures passed; finite, unbounded, endpoint, stratum and convergence tests.")
    if args.mutate:
        mutate(content)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    try:
        main()
    except VerificationError as error:
        print("CHECK FAILED:", error, file=sys.stderr)
        sys.exit(54)
