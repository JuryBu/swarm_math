"""Characteristic-zero audit. Integral representatives of field elements and projective rows."""
import ast
import itertools
import math
import os
import subprocess
import sys
import tempfile
from functools import reduce
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(ok, label):
    if not ok:
        raise ArithmeticError("check: " + label)


def sc(a):
    return (a, 0, 0, 0)


Z = sc(0)
U = sc(1)
T = (0, 1, 0, 0)
TI = (4, -10, 4, -1)
D = range(3)
I = range(4)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def times(k, a):
    return tuple(k * x for x in a)


def mul(a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    e = a3 * b3
    g = a2 * b3 + a3 * b2 + 4 * e
    k = a1 * b3 + a2 * b2 + a3 * b1 - 10 * e + 4 * g
    return (a0 * b0 - k, a0 * b1 + a1 * b0 - g + 4 * k,
            a0 * b2 + a1 * b1 + a2 * b0 - e + 4 * g - 10 * k,
            a0 * b3 + a1 * b2 + a2 * b1 + a3 * b0 + 4 * e - 10 * g + 4 * k)


def dot(a, b):
    return reduce(add, (mul(x, y) for x, y in zip(a, b)), Z)


def cross(a, b):
    return tuple(sub(mul(a[i - 2], b[i - 1]), mul(b[i - 2], a[i - 1])) for i in D)


def mv(a, v):
    return tuple(dot(row, v) for row in a)


def bil(a, v, w):
    return dot(v, mv(a, w))


def adj(a):
    return tuple(zip(*(cross(a[i - 2], a[i - 1]) for i in D)))


def det(a):
    return dot(a[0], cross(a[1], a[2]))


def nz(v):
    return any(x != Z for x in v)


def scalar_product(a, b):
    return not nz(cross(a, b)) and nz(a) and nz(b)


def unit(k):
    return tuple(sc(int(i == k)) for i in D)


frame = [unit(i) for i in D] + [(sc(-1),) * 3]
bb = sub(sub(sc(2), T), TI)
ring = [Z, T, bb, TI]


def entry(i, j, k):
    if j == k:
        return sc(4) if i == j else Z
    if i in (j, k):
        return sub(ring[(j + k - 2 * i) % 4], sc(2))
    left, = set(I) - {i, j, k}
    return ring[(left - i) % 4]


def matrices():
    need(mul(T, TI) == U, "reciprocal roots")
    need(mul(bb, bb) == sc(-4), "imaginary unit")
    need(reduce(add, ring, Z) == sc(2), "sum of roots")
    disc = sub(mul(sub(sc(2), bb), sub(sc(2), bb)), sc(4))
    need(disc == sub(sc(-4), times(4, bb)), "quadratic discriminant")
    need(1 + 2 ** 2 == 5 and math.isqrt(5) ** 2 != 5, "nonsquare rational norm")
    out = [tuple(tuple(entry(i, j, k) for k in D) for j in D) for i in I]
    for i, a in enumerate(out):
        need(det(a) == times(2, mul(T, mul(bb, TI))) != Z, "conic determinant")
        for j, p in enumerate(frame):
            for k, v in enumerate(frame):
                need(bil(a, p, v) == entry(i, j, k), "frame contraction")
            need((bil(a, p, p) != Z) == (i == j), "missing frame label")
    return out


def geometry(forms):
    marked = []
    for j, p in enumerate(frame):
        normals = [mv(a, p) for i, a in enumerate(forms) if i != j]
        need(len(normals) == 3 and all(dot(p, v) == Z for v in normals), "triple count")
        need(all(nz(cross(v, w)) for v, w in itertools.combinations(normals, 2)), "triple transversality")
    for i, j in itertools.combinations(I, 2):
        k, l = sorted(set(I) - {i, j})
        basis = (frame[k], frame[l], frame[i])
        a, b = [tuple(tuple(bil(v, s, t) for t in basis) for s in basis) for v in (forms[i], forms[j])]
        m, n = a[0][1], b[0][1]
        need(m != Z and n != Z, "shared chord")
        pencil = [[sub(mul(n, a[u][v]), mul(m, b[u][v])) for v in D] for u in D]
        need(all(pencil[u][v] == Z for u in range(2) for v in range(2)), "residual factor")
        line = (times(2, pencil[0][2]), times(2, pencil[1][2]), pencil[2][2])
        need(line[0] != Z and line[1] != Z, "residual avoids marked roots")
        pole = mv(adj(a), line)
        need(nz(pole) and dot(line, pole) == Z, "dual discriminant")
        point = mv(tuple(zip(*basis)), pole)
        need(nz(point) and pole[2] != Z, "residual point outside chord")
        hits = [idx for idx, v in enumerate(forms) if bil(v, point, point) == Z]
        need(hits == [i, j], "only designated branches")
        normal = mv(forms[i], point)
        need(scalar_product(normal, mv(forms[j], point)), "two smooth tangent branches")
        need(all(nz(cross(point, t)) for t in frame + marked), "ten distinct singular points")
        marked.append(point)
    need(len(marked) == 6 and len(frame) == 4, "all six pairs")
    need(3 * len(marked) + 4 * len(frame) == 34, "local Tjurina sum")
    return marked


def mon(n):
    return [(i, j, n - i - j) for i in range(n + 1) for j in range(n - i + 1)]


def shift(a, b):
    return tuple(x + y for x, y in zip(a, b))


def inc(p, k, v):
    v = add(p.get(k, Z), v)
    if v != Z:
        p[k] = v
    else:
        p.pop(k, None)


def product(p, q):
    out = {}
    for a, v in p.items():
        for b, w in q.items():
            inc(out, shift(a, b), mul(v, w))
    return out


def partial(p, i):
    out = {}
    for a, v in p.items():
        if a[i]:
            b = list(a)
            b[i] -= 1
            out[tuple(b)] = times(a[i], v)
    return out


def gradient(forms):
    f = {(0, 0, 0): U}
    for v in forms:
        p = {}
        for i in D:
            for j in D:
                inc(p, tuple(int(i == k) + int(j == k) for k in D), v[i][j])
        f = product(f, p)
    need(bool(f) and all(sum(a) == 8 for a in f), "octic")
    grad = [partial(f, i) for i in D]
    euler = {}
    for i, q in enumerate(grad):
        for a, v in q.items():
            inc(euler, shift(a, tuple(int(i == k) for k in D)), v)
    need(euler == {a: times(8, v) for a, v in f.items()}, "Euler identity")
    return grad


def minor3(rows):
    a, b, c = rows
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def inverse_num(a):
    # First column of adjugate of multiplication by a in the power basis.
    rows = list(zip(*(mul(a, tuple(int(i == k) for i in I)) for k in I)))
    w = tuple((-1) ** j * minor3([r[:j] + r[j + 1:] for r in rows[1:]]) for j in I)
    need(mul(a, w)[1:] == (0, 0, 0) and mul(a, w)[0] != 0, "field inverse numerator")
    return w


def prim(r):
    if r:
        d = reduce(math.gcd, (n for a in r.values() for n in a))
        if d > 1:
            return {i: tuple(n // d for n in a) for i, a in r.items()}
    return r


def clear(r, s, k):
    c = r.get(k, Z)
    if c == Z:
        return r
    d = s[k][0]
    row = {j: times(d, x) for j, x in r.items()}
    for j, x in s.items():
        inc(row, j, times(-1, mul(c, x)))
    return prim(row)


def pivots(rows):
    piv = {}
    for row in rows:
        r = dict(row)
        while r:
            k = min(r)
            if k not in piv:
                h = inverse_num(r[k]) if r[k][1:] != (0, 0, 0) else U
                piv[k] = prim({j: mul(x, h) for j, x in r.items()})
                break
            r = clear(r, piv[k], k)
    return piv


def basis_null(piv, n):
    reduced = dict(piv)
    for k in sorted(reduced, reverse=True):
        for j in list(reduced):
            if j < k:
                reduced[j] = clear(reduced[j], reduced[k], k)
    result = []
    for free in sorted(set(range(n)) - set(piv)):
        den = math.lcm(*(r[k][0] for k, r in reduced.items()))
        v = {free: sc(den)}
        for k, r in reduced.items():
            if free in r:
                v[k] = times(-(den // r[k][0]), r[free])
        result.append(prim(v))
    return result


def columns(deg):
    return [(j, a) for j in D for a in mon(deg)]


def syzygies(grad):
    quartics = []
    expected = [0, 0, 0, 0, 2, 6, 13]
    counts = []
    ranks = []
    products = []
    for deg in range(7):
        cols = columns(deg)
        rows = {a: {} for a in mon(7 + deg)}
        for k, (j, a) in enumerate(cols):
            for b, x in grad[j].items():
                rows[shift(a, b)][k] = x
        piv = pivots(rows.values())
        ranks.append(len(piv))
        counts.append(len(cols) - len(piv))
        need(counts[-1] == expected[deg], "Jacobian nullity " + str(deg))
        if deg == 4:
            quartics = basis_null(piv, len(cols))
            for v in quartics:
                for row in rows.values():
                    need(dot([row.get(k, Z) for k in v], v.values()) == Z, "quartic basis")
        if deg >= 4:
            grid = {key: k for k, key in enumerate(cols)}
            src = columns(4)
            mults = []
            for v in quartics:
                for b in mon(deg - 4):
                    mults.append({grid[src[k][0], shift(src[k][1], b)]: x for k, x in v.items()})
            products.append(len(pivots(mults)))
    need(products == [2, 6, 12], "ranks of quartic multiples")
    need([u - v for u, v in zip(counts[4:], products)] == [0, 0, 1], "new sextic generator")
    return ranks, counts, products


def motions(forms, points):
    rows = []
    for (i, j), point in zip(itertools.combinations(I, 2), points):
        normal = mv(forms[i], point)
        rows.append({3 * k + v: times(1 if k == i else -1, normal[v]) for k in (i, j) for v in D})
    for omit, point in enumerate(frame):
        hit = [i for i in I if i != omit]
        normals = [mv(forms[i], point) for i in hit]
        coords = list(zip(*normals))
        rel = next(cross(a, b) for a, b in itertools.combinations(coords, 2) if nz(cross(a, b)))
        need(all(dot(rel, a) == Z for a in coords), "triple cokernel")
        rows.append({3 * i + v: mul(h, a[v]) for i, h, a in zip(hit, rel, normals) for v in D})
    rows = [{k: x for k, x in row.items() if x != Z} for row in rows]
    need(len(pivots(rows)) == 8, "rank of polar constraints")
    g = tuple(zip(*frame[1:]))
    def act(x, it):
        for _ in range(it):
            x = mv(g, x)
        return x
    for k in I:
        need(act(frame[k], 1) == frame[(k + 1) % 4], "frame cycle")
    pairs = list(itertools.combinations(I, 2))
    for idx, (i, j) in enumerate(pairs):
        nx = pairs.index(tuple(sorted(((i + 1) % 4, (j + 1) % 4))))
        need(scalar_product(mv(g, points[idx]), points[nx]), "residual pole orbit")
    folded = []
    for row in rows:
        co = {}
        for j in D:
            cov = [row.get(3 * k + v, Z) for k in I for v in D]
            value = dot(cov, [act(unit(j), k)[v] for k in I for v in D])
            if value != Z:
                co[j] = value
        folded.append(co)
    need(not folded[pairs.index((0, 2))] and not folded[pairs.index((1, 3))], "opposite tangents invariant")
    need(len(pivots(folded)) == 2, "equivariant polar constraint rank")


def verify():
    forms = matrices()
    points = geometry(forms)
    motions(forms, points)
    return syzygies(gradient(forms))


MUTANTS = [
    ("TI = (4, -10, 4, -1)", "TI = (4, -9, 4, -1)"),
    ("bb = sub(sub(sc(2), T), TI)", "bb = sub(sub(sc(2), T), T)"),
    ("+ 4 * e - 10 * g + 4 * k)", "+ 3 * e - 10 * g + 4 * k)"),
    ("[Z, T, bb, TI]", "[Z, T, T, TI]"),
    ("sc(4) if i == j", "sc(3) if i == j"),
    ("(j + k - 2 * i) % 4", "(j + k - i) % 4"),
    ("ring[(left - i) % 4]", "ring[(left + i) % 4]"),
    ("[(sc(-1),) * 3]", "[(sc(-1), sc(-1), sc(1))]"),
    ("mul(T, mul(bb, TI))", "mul(T, mul(bb, T))"),
    ("normals = [mv(a, p)", "normals = [mv(a, frame[0])"),
    ("a[u][v]), mul(m, b[u][v])", "a[u][v]), mul(n, b[u][v])"),
    ("times(2, pencil[0][2])", "times(3, pencil[0][2])"),
    ("mv(adj(a), line)", "mv(a, line)"),
    ("mv(tuple(zip(*basis)), pole)", "mv(tuple(zip(*basis)), unit(0))"),
    ("sub(mul(a[i - 2], b[i - 1])", "add(mul(a[i - 2], b[i - 1])"),
    ("3 * len(marked) + 4 * len(frame)", "2 * len(marked) + 4 * len(frame)"),
    ("f = product(f, p)", "f = product(p, p)"),
    ("out[tuple(b)] = times(a[i], v)", "out[tuple(b)] = times(a[i] + 1, v)"),
    ("for b, x in grad[j].items()", "for b, x in grad[0].items()"),
    ("[0, 0, 0, 0, 2, 6, 13]", "[0, 0, 0, 0, 2, 6, 12]"),
    ("den // r[k][0]", "den // r[k][0] + 1"),
    ("shift(src[k][1], b)", "shift(src[k][1], mon(deg - 4)[0])"),
    ("times(1 if k == i else -1, normal[v])", "times(1, normal[v])"),
    ("g = tuple(zip(*frame[1:]))", "g = tuple(zip(*frame[:3]))"),
    ("3 * k + v: times(1 if", "3 * k + v: times(2 if"),
    ("rows[shift(a, b)][k] = x", "rows[shift(a, b)][k] = U"),
]


def static(source):
    need(source.isascii() and b"\r" not in source and source.endswith(b"\n"), "transport")
    need(not source.startswith(b"#!") and max(map(len, source.splitlines())) <= 115, "layout")
    tree = ast.parse(source)
    banned = (ast.Div, ast.Assert)
    for n in ast.walk(tree):
        need(not isinstance(n, banned), "forbidden syntax")
        need(not isinstance(n, ast.Constant) or type(n.value) in (type(None), int, bool, str, bytes), "literal")
        need(not (isinstance(n, ast.Attribute) and n.attr == "write_text"), "text output")


def mutations(source):
    head, tail = source.split(b"\nMUTANTS = ", 1)
    flags = ["-B", "-S"] + ["-O"] * sys.flags.optimize
    rejected = []
    with tempfile.TemporaryDirectory() as folder:
        for i, (original, replacement) in enumerate(MUTANTS, 1):
            a, b = original.encode("ascii"), replacement.encode("ascii")
            need(head.count(a) == 1 and a != b and b"\n" not in a + b, "unique one-line mutation")
            path = os.path.join(folder, "variant%02d.py" % i)
            changed = head.replace(a, b) + b"\nMUTANTS = " + tail
            with open(path, "wb") as f:
                f.write(changed)
            cmd = [sys.executable] + flags + [path, "child", str(sys.flags.optimize)]
            r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=150)
            need(r.returncode == 1 and b"ArithmeticError: check: " in r.stderr, "surviving mutant %d" % i)
            rejected.append(i)
    return rejected


if __name__ == "__main__":
    if sys.argv[1:2] == ["child"]:
        if not sys.flags.no_site or not sys.flags.dont_write_bytecode or sys.flags.optimize != int(sys.argv[2]):
            raise RuntimeError("incorrect child interpreter mode")
        verify()
    else:
        raw = Path(__file__).read_bytes()
        static(raw)
        r, n, m = verify()
        print("Characteristic zero: four smooth labelled conics; four D4 and six A3; tau=34.")
        print("Polar constraints: rank 8 on 12 unknowns; cyclic restriction: rank 2 on 3.")
        print("Jacobian ranks 0..6:", r)
        print("Jacobian nullities 0..6:", n)
        print("Quartic multiple ranks 4..6:", m)
        print("Extra minimal generators in degrees 5,6: 0,1.")
        print("Rejected one-line mathematical variants:", mutations(raw))
