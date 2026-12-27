"""Finite exact checks accompanying the proofs. No numerical optimization."""
import ast
import itertools
import math
import subprocess
import sys
import tempfile
from collections import deque
from fractions import Fraction as Q
from pathlib import Path


def check(ok, label):
    if not ok:
        raise ValueError("check failed: " + label)


def inverse(word):
    return tuple(-j for j in reversed(word))


def perms(m):
    s = [(i + 1) % m for i in range(m)]
    t = [(i + 1) % (m - 1) for i in range(m - 1)] + [m - 1]
    return [s, t, list(range(m))]


def lift(m, start, word):
    p = perms(m)
    row = [0] * (3 * m)
    i = start
    for letter in word:
        slot = abs(letter) - 1
        if letter < 0:
            i = p[slot].index(i)
        row[slot * m + i] += 1 if letter > 0 else -1
        if letter > 0:
            i = p[slot][i]
    return i, row


def face_word():
    b = (1, 3, -1, -3, -3)
    return (2,) + b + (-2,) + inverse(b)


def formula(m, i):
    row = [0] * (3 * m)
    t = (i + 1) % (m - 1) if i < m - 1 else i
    for k, c in [(t, 1), (i, -1)]:
        row[2 * m + (k + 1) % m] += c
        row[2 * m + k] -= 2 * c
    return row


def vertex_boundary(m, row):
    out = [0] * m
    for g, p in enumerate(perms(m)):
        for i, j in enumerate(p):
            c = row[g * m + i]
            out[i] -= c
            out[j] += c
    return out


def rank(rows):
    a = [list(map(Q, row)) for row in rows]
    r = 0
    for j in range(len(a[0])):
        k = next((i for i in range(r, len(a)) if a[i][j]), None)
        if k is None:
            continue
        a[k], a[r] = a[r], a[k]
        for i in range(r + 1, len(a)):
            t = Q(a[i][j], a[r][j])
            a[i] = [x - t * y for x, y in zip(a[i], a[r])]
        r += 1
    return r


def determinant(rows):
    a = [list(map(Q, row)) for row in rows]
    value = Q(1)
    for j in range(len(a)):
        k = next((i for i in range(j, len(a)) if a[i][j]), None)
        if k is None:
            return 0
        if k != j:
            a[j], a[k] = a[k], a[j]
            value = -value
        value *= a[j][j]
        for i in range(j + 1, len(a)):
            t = Q(a[i][j], a[j][j])
            a[i] = [x - t * y for x, y in zip(a[i], a[j])]
    return value


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def radius_data(m):
    d = 2 ** (m - 1) - 1
    return d, Q(d + 1, 4), Q(1 - d, 4), Q(1, 2)


def cost(d, x, y, k):
    b = d * (y + k)
    h = math.floor(-x - Q(b, 2))
    return min(max(abs(x + j), abs(x + j + b)) for j in (h, h + 1))


def cover_suite():
    count = 0
    for m in range(2, 21):
        rows = []
        bs = []
        for i in range(m):
            end, row = lift(m, i, face_word())
            check(end == i and row == formula(m, i), "attaching map")
            check(not any(vertex_boundary(m, row)), "boundary squared")
            rows.append(row)
            end, br = lift(m, i, (1, 3, -1, -3, -3))
            check(end == i and not any(br[:2 * m]), "BS lifts")
            bs.append(br[2 * m:])
            v = [2 ** j - 1 for j in range(m)]
            check(dot(v, row[2 * m:]) == sum(row[2 * m:]) == 0, "free periods")
        check(rank(rows) == m - 2, "second boundary rank")
        check(3 * m - (m - 1) - rank(rows) == m + 3, "first Betti number")
        minor = [r[2 * m + 2:] for r in rows[:m - 2]]
        check(determinant(minor) == 1, "primitive elimination minor")
        check(abs(determinant(bs)) == 2 ** m - 1, "torsion control")
        d, r, x, y = radius_data(m)
        check(r == Q(2 ** (m - 1), 4) and d == 2 ** (m - 1) - 1, "closed radius")
        check(cost(d, x, y, 0) == cost(d, x, y, -1) == r, "two closest layers")
        check(min(cost(d, x, y, k) for k in range(-4, 5)) == r, "witness")
        for a, b in itertools.product(range(8), repeat=2):
            x, y = Q(a, 8), Q(b, 8)
            c0, c1 = cost(d, x, y, 0), cost(d, x, y, -1)
            check(c0 + c1 == 2 * r and min(c0, c1) <= r, "covering upper bound")
            if m <= 5:
                brute = min(max(abs(x+j), abs(x+j+d*(y+k)))
                            for j in range(-d-2, d+3) for k in (-1, 0))
                check(min(c0, c1) == brute, "independent integer LP")
            count += 1
    return count


def tree_edges():
    return [(0, 1), (0, 2), (1, 3), (1, 4), (2, 5), (2, 6), (5, 7)]


def paths():
    graph = [[] for i in range(8)]
    for a, b in tree_edges():
        graph[a].append(b)
        graph[b].append(a)
    out = {}
    for a in range(len(graph)):
        todo = deque([(a, (a,))])
        while todo:
            b, path = todo.popleft()
            out[a, b] = path
            for c in graph[b]:
                if c not in path:
                    todo.append((c, path + (c,)))
    return out


def projection(path, point):
    return (0, point) if len(path) == 1 else (1, path[1])


def orientation(a, b, c):
    if len({a, b, c}) < 3:
        return 0
    return 1 if (a < b < c or b < c < a or c < a < b) else -1


def calibration_suite():
    tab = paths()
    check(len(tab) == 64 and len(tab[3, 7]) == 6, "tree shape")
    points = [(v, k) for v in range(8) for k in (0, 1)]
    triples = 0
    for triple in itertools.product(points, repeat=3):
        i, j, k = [x[0] for x in triple]
        median = set(tab[i, j]) & set(tab[i, k]) & set(tab[j, k])
        check(len(median) == 1, "median")
        for v in range(8):
            proj = [projection(tab[v, u], p) for u, p in triple]
            check(v in median or len(set(proj)) < 3, "localization")
        triples += 1
    check(projection((3,), 5) == (0, 5) and projection((3, 1, 0), 5) == (1, 1), "branches")
    for four in itertools.product(range(5), repeat=4):
        cob = sum((-1)**i * orientation(*(four[:i]+four[i+1:])) for i in range(4))
        check(not cob, "alternating area model cocycle")
    check([orientation(0, 1, j) for j in (2, 0)] == [1, 0] and orientation(2, 1, 0) == -1, "sign")
    return triples


def hadamard(n):
    rows = [[1]]
    while len(rows) < n:
        rows = [r + r for r in rows] + [r + [-t for t in r] for r in rows]
    return rows


def normalized_area(genus):
    sides = 4 * genus
    triangles = sides - 2
    return triangles - 2


def shuffle_pair():
    out = []
    for hs in itertools.combinations(range(4), 2):
        letters = tuple(int(i not in hs) for i in range(4))
        inv = sum(letters[i] > letters[j] for i in range(4) for j in range(i+1, 4))
        front = letters[:2] == (0, 0)
        back = letters[2:] == (1, 1)
        out.append((-1)**inv * int(front and back))
    return out


def tail_proof():
    x = Q(8, 5)
    ratio = Q(x ** 2, 20)
    return x + Q(x ** 3, 6) * Q(1, 1 - ratio)


def product_suite():
    n = 16
    a = hadamard(n)
    direct = [[(-1)**bin(i & j).count("1") for j in range(n)] for i in range(n)]
    check(a == direct, "Walsh entries")
    check(all(dot(a[i], a[j]) == n * int(i == j)
              for i in range(n) for j in range(n)), "Gram")
    area = normalized_area(2)
    check(area == 4 and normalized_area(3) == 8, "area period")
    check(shuffle_pair() == [1, 0, 0, 0, 0, 0], "cup cross pairing")
    lower = sum(area * area * c * c for row in a for c in row)
    scale = n * math.isqrt(n)
    check(scale == 64 and scale ** 2 == n ** 3, "Hilbert normalization")
    check(tail_proof() == Q(3896, 1635) and tail_proof() < Q(5, 2), "sine series majorant")
    upper = Q(3, 2) * area ** 2 * Q(5, 2) * scale
    check(lower == 4096 and upper == 3840 and upper < lower, "strict dual gap")
    check(96 * Q(5, 2) * 1024 * 32 < 16 * 1024 ** 2, "shuffle-only gap")
    for v in itertools.product((-1, 0, 1), repeat=4):
        signs = list(itertools.product((-1, 1), repeat=4))
        check(max(dot(v, s) for s in signs) == sum(map(abs, v)), "isometric sign rows")
    # Rational Hilbert factors, tested on all distinct pairs for the order-four model.
    h = hadamard(4)
    idx = list(itertools.product((-1, 1), repeat=4)) + [tuple(int(i == j) for i in range(4))
                                                         for j in range(4)]
    for r, s in itertools.product(idx, repeat=2):
        x = [Q(e, 2) for e in r]
        y = [Q(dot(row, s), 4) for row in h]
        mat = sum(r[i]*h[i][j]*s[j] for i in range(4) for j in range(4))
        check(dot(x, x) <= 1 and dot(y, y) <= 1 and 8 * dot(x, y) == mat, "padding")
    return lower, int(upper)


def suite():
    grid = cover_suite()
    triples = calibration_suite()
    lower, upper = product_suite()
    print("covers=19 grid=%d tree_triples=%d sign_pairs=400 lower=%d upper_strict=%d" %
          (grid, triples, lower, upper))


# Mutations target the production mathematics above, never the expectations or runner.
EDITS = [
    ("-j for j in reversed", "j for j in reversed"),
    ("(i + 1) % m for i", "(i + 2) % m for i"),
    ("+ [m - 1]", "+ [0]"),
    ("list(range(m))]", "list(reversed(range(m)))]"),
    ("if letter < 0:", "if letter > 0:"),
    ("else -1\\n        if letter", "else 1\\n        if letter"),
    ("p[slot][i]", "p[slot].index(i)"),
    ("b = (1, 3, -1, -3, -3)", "b = (1, 3, -1, -3)"),
    ("(2,) + b + (-2,)", "(-2,) + b + (2,)"),
    ("(t, 1), (i, -1)", "(t, 1), (i, 1)"),
    ("-= 2 * c", "-= 3 * c"),
    ("r += 1", "r += 0"),
    ("value *= a[j][j]", "value *= abs(a[j][j]) + 1"),
    ("sum(a * b for", "sum(a + b for"),
    ("d = 2 ** (m - 1) - 1", "d = 2 ** m - 1"),
    ("Q(d + 1, 4)", "Q(d, 4)"),
    ("Q(1 - d, 4)", "Q(2 - d, 4)"),
    ("b = d * (y + k)", "b = d * (y - k)"),
    ("math.floor(-x - Q(b, 2))", "math.floor(x + Q(b, 2))"),
    ("(5, 7)]", "(4, 7)]"),
    ("else (1, path[1])", "else (1, path[-1])"),
    ("return (0, point)", "return (0, 0)"),
    ("if len({a, b, c}) < 3:", "if len({a, b, c}) < 2:"),
    ("a < b < c or b < c < a", "a > b > c or b < c < a"),
    ("r + [-t for t in r]", "r + [t for t in r]"),
    ("sides = 4 * genus", "sides = 3 * genus"),
    ("triangles = sides - 2", "triangles = sides - 1"),
    ("return triangles - 2", "return triangles + 2"),
    ("letters[:2] == (0, 0)", "letters[:2] == (1, 1)"),
    ("letters[2:] == (1, 1)", "letters[2:] == (0, 0)"),
    ("x = Q(8, 5)", "x = Q(7, 5)"),
    ("Q(x ** 2, 20)", "Q(x ** 2, 21)"),
    ("Q(x ** 3, 6)", "Q(x ** 3, 7)"),
]


def mutate():
    source = Path(__file__).read_text(encoding="ascii")
    prefix, suffix = source.split("# Mutations target", 1)
    suite()
    dead = 0
    with tempfile.TemporaryDirectory() as temp:
        for i, (old, new) in enumerate(EDITS):
            old, new = old.replace("\\n", "\n"), new.replace("\\n", "\n")
            check(prefix.count(old) == 1, "unique mutation site %d" % i)
            mutated = prefix.replace(old, new, 1) + "# Mutations target" + suffix
            ast.parse(mutated)
            path = Path(temp, "mutant_%02d.py" % i)
            path.write_bytes(mutated.encode("ascii"))
            flags = ["-O"] if sys.flags.optimize else []
            cp = subprocess.run([sys.executable, "-B", "-S"] + flags + [str(path)],
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=60)
            check(cp.returncode != 0 and b"check failed:" in cp.stderr, "survivor or crash %d" % i)
            dead += 1
    print("physical_source_mutants=%d killed=%d survivors=0" % (len(EDITS), dead))


if __name__ == "__main__":
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    elif not sys.argv[1:]:
        suite()
    else:
        raise SystemExit("usage: python verifier.py [--mutate]")
