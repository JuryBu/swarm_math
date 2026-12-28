"""Independent exact-arithmetic referee experiment; finite checks are not a continuum proof."""
import ast
from functools import lru_cache
import itertools
import pathlib
import random
import subprocess
import sys
import tempfile


class Failure(Exception):
    pass


def need(condition, label):
    if not condition:
        raise Failure(label)


@lru_cache(None)
def digits(m):
    b = 1 << m
    return {(i, j) for i in range(b) for j in range(b) if i == j or i + j == b - 1}  # M01


def project(p):
    mid = [p[i][0] + 2 * p[i - 1][1] for i in range(1, len(p))]  # M02
    return (p[0][0], *mid, p[-1][1])  # M03


def decode(y, m):
    base = 1 << m
    v = y[-1] % base  # M04
    bits = []
    for i in range(m, 0, -1):
        mod = 1 << i  # M05
        bit = (v - y[i - 1]) & 1  # M06
        bits.append(bit)
        u = -v - 1 if bit else v  # M07
        v = ((y[i - 1] - u) % mod) // 2  # M08
    prev = 0  # M09
    out = []
    for c, b in zip(y, reversed(bits)):  # M10
        u = (c - 2 * prev) % base  # M11
        prev = base - 1 - u if b else u  # M12
        out.append((u, prev))
    return tuple(out)


def matrix(m):
    def col(j):
        return project([((j == 2 * i), (j == 2 * i + 1)) for i in range(m)])
    return list(zip(*(col(j) for j in range(2 * m))))


def fold(x, den):
    r = x % den  # M13
    return 2 * min(r, den - r)  # M14


def lift(z, m, depth):
    base = 1 << m
    q = tuple(z)
    scale = 1
    num = [(0, 0)] * m
    alphabet = digits(m)
    for _ in range(depth):
        digit = decode(q, m)
        need(all(p in alphabet for p in digit), "lift alphabet")
        a = project(digit)
        r = tuple(x - y for x, y in zip(q, a))  # M15
        need(all(x % base == 0 for x in r), "carry integrality")
        q = tuple(x // base for x in r)  # M16
        num = [(u + scale * c, v + scale * b) for (u, v), (c, b) in zip(num, digit)]  # M17
        scale *= base  # M18
    need(tuple(x + scale * y for x, y in zip(project(num), q)) == tuple(z), "lift telescope")
    need(all(0 <= a < scale and 0 <= b < scale for a, b in num), "lift square")
    return num, q


def staircase(base):
    corners = [(0, 0)]
    for j in range(base):
        if j < base // 2:
            corners.extend([(j + 1, j), (j + 1, j + 1)])  # M19
        else:
            corners.extend([(j, base - 1 - j), (j + 1, base - 1 - j)])  # M20
    return corners


def curve(m, level):
    base = 1 << m
    path = [(0, 0), (1, 0)]
    den = 1
    stair = staircase(base)
    for _ in range(level):
        nxt = []
        for a, b in zip(stair, stair[1:]):
            dx, dy = b[0] - a[0], b[1] - a[1]
            for u, v in path[:-1]:
                nxt.append((a[0] * den + dx * u - dy * v, a[1] * den + dy * u + dx * v))  # M21
        den *= base  # M22
        path = nxt + [(den, 0)]
    result = []
    for _ in range(4):
        result.extend(path[:-1])  # M23
        path = [(den - v, u) for u, v in path]  # M24
    return result + [(0, 0)], den


def hilbert(level):
    path = [(0, 0), (1, 0)]
    den = 1
    for _ in range(level):
        p = [[(v, u) for u, v in path],
             [(u, den + v) for u, v in path],  # M25
             [(den + u, den + v) for u, v in path],  # M26
             [(2 * den - v, den - u) for u, v in path]]  # M27
        for a, b in zip(p, p[1:]):
            need(a[-1] == b[0], "Hilbert joins")
        path = [v for word in p for v in word[:-1]] + [p[-1][-1]]
        den *= 2  # M28
    return path, den


def power_ok(dx, tx, dy, ty, m, bound):
    return dy ** (m + 1) * tx ** m <= (bound * ty) ** (m + 1) * dx ** m  # M29


def tests():
    rng = random.Random(5691)
    nd, nw, nr, ng = 0, 0, 0, 0
    need(power_ok(1, 4, 1, 1, 1, 2) and not power_ok(1, 5, 1, 1, 1, 2), "power sentinel")
    need(power_ok(8, 27, 4, 9, 2, 1) and not power_ok(1, 4, 2, 3, 2, 1), "nonhalf sentinel")
    need(not power_ok(2, 4, 4, 5, 1, 1), "strict dyadic ratio")
    # Addresses 0, 1, 2, 3 repeated in base four give t = j thirds.
    # Phi_j(W) equals W iff its numerator at denominator two equals 2W.
    for j, (u, v) in enumerate(((0, 0), (0, 1), (1, 1), (1, 0))):
        im = ((v, u), (u, 1 + v), (1 + u, 1 + v), (2 - v, 1 - u))[j]
        need(im == (2 * u, 2 * v) and j + 3 * j == 4 * j, "Hilbert vertex fixed address")
    for m in range(1, 8):
        base = 1 << m
        d = digits(m)
        ref = {(a, a ^ mask) for a in range(base) for mask in (0, base - 1)}
        need(d == ref and len(d) == 2 * base, "alphabet")
        a = matrix(m)
        gram = [[sum(v * w for v, w in zip(i, j)) for j in a] for i in a]
        rows = [sum(abs(t) for t in row) for row in a]
        need(rows == [1] + [3] * (m - 1) + [1], "infinity matrix")
        for i, row in enumerate(gram):
            diag = 1 if i in (0, m) else 5
            need(row == [diag * (j == i) for j in range(m + 1)], "Gram matrix")
        if m <= 3:
            seen = set()
            for p in itertools.product(sorted(d), repeat=m):
                y = tuple(x % base for x in project(p))
                need(decode(y, m) == p, "exhaustive inverse")
                seen.add(y)
                nd += 1
            need(len(seen) == base ** (m + 1), "exhaustive count")
        else:
            for _ in range(9):
                prefix = tuple(rng.randrange(base) for _ in range(m))
                family = []
                for last in range(base):
                    y = prefix + (last,)
                    p = decode(y, m)
                    need(set(p) <= d and tuple(t % base for t in project(p)) == y, "fiber")
                    family.append(tuple(int(a != b) for a, b in p))
                    nd += 1
                need(len(set(family)) == base, "fiber size")
                for x in range(base):
                    y = (x + 3) % base
                    js = [k for k, ab in enumerate(zip(family[x], family[y])) if ab[0] != ab[1]]
                    val = m - 1 - max(js)
                    need((x - y) % (2 << val) == 1 << val, "last differing bit")
        if m >= 2:
            nodes, denom = curve(m, 1)
            times = {point: t for t, point in enumerate(nodes)}
            need(denom == base, "boundary parameter grid")
        for k in (1, 2, 4):
            den = base ** k
            for vertex in itertools.product((0, 1), repeat=m + 1):
                z = tuple(t * (den // 2) for t in vertex)
                p, _ = lift(z, m, k)
                need(tuple(fold(t, den) for t in project(p)) == tuple(v * den for v in vertex), "vertices")
                if k == 1 and m >= 2:
                    need(all(point in times for point in p), "corner time existence")
                    pulls = [nodes[times[point]] for point in p]
                    target = tuple(v * den for v in vertex)
                    need(tuple(fold(t, den) for t in project(pulls)) == target, "F corner")
                nw += 1
            for _ in range(11):
                z = tuple(rng.randrange(-4 * den, 4 * den) for _ in range(m + 1))
                p, _ = lift(z, m, k)
                need(tuple(fold(t, den) for t in z) == tuple(fold(v, den) for v in project(p)), "fold signed")
                nw += 1
        need((2 * base) ** m == base ** (m + 1), "critical scale")
        need(2 ** (m + 1) * m <= 3 ** (m + 1), "Euclidean concavity budget")
        if m == 1:
            small, side = hilbert(2)
            need(side == 4 and small[5] == (0, 3) and small[10] == (3, 3), "Hilbert interior")
            path, den = hilbert(4)
            need(path[0] == (0, 0) and path[-1] == (16, 0) and den == 16 and len(path) == 257, "Hilbert grid")
        else:
            level = 2 if m <= 4 else 1
            path, den = curve(m, level)
            n = 4 * (2 * base) ** level
            need(len(path) == n + 1 and den == base ** level, "X grid size")
            need([path[j * n // 4] for j in range(5)] == [(0, 0), (den, 0), (den, den), (0, den), (0, 0)],
                 "quarter endpoints")
            need(path[n // 8] == (den // 2, den // 2), "triangle apex")
            for v, w in zip(path, path[1:]):
                need(sum(abs(c - b) for c, b in zip(v, w)) == 1, "unit step")
                need(all(0 <= c <= den for c in v), "unit range")
            if level >= 2:
                need(path[2 * base + 1] == (base, 1), "orientation")
                need(path[2 * base + 2] == (base - 1, 1), "left of upward edge")
        n = len(path) - 1
        for _ in range(200):
            i, j = rng.randrange(n + 1), rng.randrange(n + 1)
            gap = max(abs(x - y) for x, y in zip(path[i], path[j]))
            need(power_ok(abs(i - j), n, gap, den, m, 4), "curve Holder")
            nr += 1
            if m == 1:
                continue
            ids = [rng.randrange(n + 1) for _ in range(m)]
            jds = [rng.randrange(n + 1) for _ in range(m)]
            p = [path[k] for k in ids]
            q = [path[k] for k in jds]
            dx = [abs(v - w) for v, w in zip(ids, jds)]
            out = [[fold(t, den) for t in project(pair)] for pair in (p, q)]
            dy = [abs(v - w) for v, w in zip(*out)]
            need(power_ok(max(dx), n, max(dy), den, m, 24), "composite supremum")
            need(power_ok(sum(t*t for t in dx), n*n, sum(t*t for t in dy), den*den, m, 960), "composite Euclidean")
            ng += 1
    p, q = lift((1, 0, 0), 2, 1)
    need(p == [(1, 2), (0, 0)] and q == (0, -1, 0), "negative witness")
    need(2 * 3 * 4 == 24 and (2 * 4) ** 2 * 2 * 5 * 3 == 2 * 960 and 960 < 32 ** 2, "constants")
    return nd, nw, nr, ng


# Each triple identifies an executed expression by line tag, old fragment, and replacement.
MUT = [
    (1, "== j or", "!= j or"), (1, "b - 1", "b - 2"),
    (2, "+ 2 *", "- 2 *"), (2, "p[i - 1][1]", "p[i][1]"),
    (3, "p[0][0]", "p[0][1]"), (3, "p[-1][1]", "p[0][1]"),
    (4, "y[-1]", "y[0]"), (5, "1 << i", "1 << (i - 1)"),
    (6, " & 1", " & 0"), (6, "v - y", "v + 1 - y"),
    (7, "-v - 1", "-v"), (7, "if bit", "if not bit"),
    (8, "// 2", "// 3"), (8, " - u", " + u"),
    (9, "= 0", "= 1"), (10, "reversed(bits)", "bits"),
    (11, "- 2 *", "+ 2 *"), (11, "% base", "% (base + 1)"),
    (12, "base - 1", "base"), (12, "else u", "else 0"),
    (13, "x % den", "abs(x) % (den + 1)"), (14, "2 * min", "1 * min"),
    (14, "den - r", "den + r"), (15, "x - y", "x + y"),
    (16, "x // base", "abs(x) // base"), (17, "u + scale", "u - scale"),
    (17, "v + scale", "v - scale"), (18, "*= base", "*= base + 1"),
    (19, "(j + 1, j)", "(j, j)"), (19, "(j + 1, j + 1)", "(j, j + 1)"),
    (20, "(j, base", "(j + 1, base"), (20, "j + 1, base", "j + 2, base"),
    (21, "- dy * v", "+ dy * v"), (21, "+ dy * u", "- dy * u"),
    (22, "*= base", "*= 2 * base"), (23, "path[:-1]", "path[1:]"),
    (24, "den - v", "den + v"), (24, ", u)", ", v)"),
    (25, "den + v", "den - v"), (26, "den + u", "den - u"),
    (27, "2 * den", "3 * den"), (28, "*= 2", "+= 2"),
    (29, "tx ** m", "tx ** (m + 1)"), (29, "dx ** m", "dx ** (m + 1)"),
]


def lint(raw):
    need(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"), "encoding")
    need(max(map(len, raw.splitlines())) <= 115, "source width")
    for node in ast.walk(ast.parse(raw)):
        need(not isinstance(node, (ast.Div, ast.Assert)), "source AST")
        need(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "float literal")


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] == ["--mutant"]:
        try:
            tests()
        except Failure as exc:
            print("REJECT", str(exc))
            return 73
        return 0
    src = pathlib.Path(__file__).read_bytes()
    lint(src)
    nd, nw, nr, ng = tests()
    lines = src.decode("ascii").splitlines(True)
    with tempfile.TemporaryDirectory() as td:
        for k, (tag, old, new) in enumerate(MUT, 1):
            suffix = "# M%02d" % tag
            idx, = (i for i, line in enumerate(lines) if line.rstrip().endswith(suffix))
            need(lines[idx].count(old) == 1, "unambiguous replacement")
            edit = lines.copy()
            edit[idx] = edit[idx].replace(old, new)
            need(sum(a != b for a, b in zip(lines, edit)) == 1, "physical line count")
            f = pathlib.Path(td).joinpath("mutation_%02d.py" % k)
            f.write_bytes("".join(edit).encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if not __debug__ else [])
            r = subprocess.run(cmd + [str(f), "--mutant"], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            need(r.returncode == 73 and not r.stderr and r.stdout.startswith(b"REJECT "), "survivor %d" % k)
    print("dimensions=1..7 digit_tests=%d signed_grid_and_corner_witnesses=%d" % (nd, nw))
    print("curve_holder_pairs=%d product_holder_pairs=%d operator_norms=exact" % (nr, ng))
    print("sup_bound=24 euclidean_bound_squared=960 continuum=analytic_only")
    print("physical_single_line_mutants=%d rejected=%d" % (len(MUT), len(MUT)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
