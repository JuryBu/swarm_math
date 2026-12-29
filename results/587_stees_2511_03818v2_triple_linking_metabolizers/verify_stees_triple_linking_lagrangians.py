"""Exact elementary finite checks; geometric identifications are proved in the manuscript."""
import ast
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
C = itertools.combinations
P = itertools.product


class Failure(Exception):
    pass


def check(ok, message):
    if not ok:
        raise Failure(message)


def count(p, g):
    return 2 * math.prod(1 + p ** i for i in range(1, g))  # m01


def dim3(g):
    return g * (g - 1) * (g - 2) // 6  # m02


def ortho_points(p, g):
    return (p ** g - 1) * (p ** (g - 1) + 1) // (p - 1)  # m03


def linear_points(p, g):
    return (p ** g - 1) // (p - 1)  # m04


def count_tests():
    for p in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]:
        m = 2
        for g in range(2, 13):
            m = m * ortho_points(p, g) // linear_points(p, g)
            check(m == count(p, g), "point incidence")
            check(dim3(g) == math.comb(g, 3), "exterior dimension")
            check((m < p ** dim3(g)) == (g >= 6), "first moment")
    check([count(3, g) for g in range(1, 7)] == [2, 8, 80, 2240, 183680, 44817920], "exact census")
    check(3 ** dim3(6) == 3486784401, "threshold")


def km(x, y):
    a, b = x % 3, x // 3
    c, d = y % 3, y // 3
    return (a*c-b*d) % 3 + 3*((a*d+b*c) % 3)  # m05


def ka(x, y):
    return (x+y) % 3 + 3*((x//3+y//3) % 3)  # m06


def kn(x):
    return (-x) % 3 + 3*((-(x//3)) % 3)  # m07


def norm(x):
    return ((x % 3)**2 + (x // 3)**2) % 3  # m08


def dualq(x, y, z):
    a, b = x % 3, x // 3
    c, d = y % 3, y // 3
    return (a*a-b*b+2*c*d+2*d*d+norm(z)) % 3  # m09


def idq(x, y, z):
    h = norm(y) + norm(z)  # m10
    f = ka(km(x, x), kn(km(4, km(y, y))))  # m11
    return (h + f % 3) % 3


def field_tests():
    check(km(3, 3) == 2 and km(4, 4) == 6, "quadratic extension")
    check(ka(4, 8) == 0 and kn(4) == 8 and norm(4) == 2, "extension laws")
    check(4 not in {km(t, t) for t in range(9)}, "nonsquare")
    for x, y, z in P(range(9), repeat=3):
        check(dualq(x, y, z) == idq(x, y, z), "dual identity")
    lines = [(1, a, b) for a, b in P(range(9), repeat=2)]
    lines += [(0, 1, a) for a in range(9)] + [(0, 0, 1)]
    check(len(lines) == 91, "line census")
    for x, y, z in lines:
        check(any(dualq(km(t, x), km(t, y), km(t, z)) for t in (1, 3, 4)), "dual anisotropy")


def det(a, b, c):
    t = a[0]*(b[1]*c[2]-b[2]*c[1])  # m12
    t += a[1]*(b[2]*c[0]-b[0]*c[2])  # m13
    t += a[2]*(b[0]*c[1]-b[1]*c[0])  # m14
    return t % 3


def kdet(rows):
    s = 0
    for i, j, k in itertools.permutations(range(3)):
        t = km(km(rows[0][i], rows[1][j]), rows[2][k])
        s = ka(s, t if (j-i) % 3 == 1 else kn(t))  # m15
    return s % 3  # m16


BLOCKS = {(0, 1, 2): 1, (0, 2, 5): -1, (0, 3, 5): -1,  # m17
          (1, 3, 4): 1, (2, 4, 5): -1, (3, 4, 5): 1}  # m18
SIGNS = [1, 1, 1, 1, -1, -1, -1, -1]  # m19


def kmap(v):
    x = v[0] % 3 + 3*(v[4] % 3)  # m20
    y = (v[1]-v[5]) % 3 + 3*(v[5] % 3)  # m21
    z = v[2] % 3 + 3*(v[3] % 3)  # m22
    return x, y, z


def top_tensor(rows):
    total = 0
    for (i, j, k), b in BLOCKS.items():
        m = [[r[i], r[j], r[k]] for r in rows]
        weight = b * SIGNS[i] * SIGNS[j] * SIGNS[k]  # m23
        total += weight * det(*m)
    return total % 3


def link_tests():
    eye = [[int(i == j) for i in range(8)] for j in range(8)]
    values = {q: top_tensor([eye[i] for i in q]) for q in C(range(8), 3)}
    for rows in itertools.permutations(eye, 3):
        check(top_tensor(rows) == kdet(list(map(kmap, rows))), "signed tensor correspondence")
    check(len(values) == 56 and sum(bool(s) for s in values.values()) == 6, "block support")
    a, b, c = (1, 2, 3), (0, 1, 2), (1, 0, 0)
    check(all(det(*r) == 1 for r in ((a, b, c), (b, c, a), (c, a, b))), "minor orientation")


def sections(r):
    for piv in C(range(4), r):
        free = [j for j in range(4) if j not in piv]
        cells = [(i, j) for i, c in enumerate(piv) for j in free if j > c]  # m24
        for vals in P(range(3), repeat=len(cells)):
            rows = [[int(c == j) for j in range(4)] for c in piv]
            for (i, j), v in zip(cells, vals):
                rows[i][j] = v
            nulls = [[int(l == j) for l in range(4)] for j in free]
            for y, j in zip(nulls, free):
                for i, c in enumerate(piv):
                    y[c] = -rows[i][j] % 3  # m25
            yield piv, rows, nulls


def merge(x, y):
    return [(a+b) % 3 for a, b in zip(x, y)] + [(a-b) % 3 for a, b in zip(x, y)]  # m26


def enumerate_lags():
    for r in range(5):
        for piv, xs, nulls in sections(r):
            cells = list(C(range(r), 2))
            tail = [merge([0]*4, y) for y in nulls]
            for vals in P(range(3), repeat=len(cells)):
                ys = [[0]*4 for i in range(r)]
                for (i, j), t in zip(cells, vals):
                    ys[i][piv[j]] = t  # m27
                    ys[j][piv[i]] = -t % 3  # m28
                yield r, [merge(x, y) for x, y in zip(xs, ys)] + tail


def bpair(x, y):
    return sum(a*b*e for a, b, e in zip(x, y, SIGNS)) % 3  # m29


def exhaustive():
    counts = Counter()
    hist = Counter()
    for r, rows in enumerate_lags():
        check(len(rows) == 4, "dimension")
        check(not any(bpair(x, y) for x, y in itertools.combinations_with_replacement(rows, 2)), "isotropy")
        vals = [top_tensor(tri) for tri in C(rows, 3)]
        check(any(vals), "null Lagrangian")
        hist[sum(bool(t) for t in vals)] += 1  # m30
        counts[r] += 1
    check([counts[i] for i in range(5)] == [1, 40, 390, 1080, 729], "Schubert counts")
    check(sum(counts.values()) == count(3, 4), "exhaustion")
    return sorted(hist.items())


def checks():
    count_tests()
    field_tests()
    link_tests()
    return exhaustive()


MUTATIONS = [
    ('2 * math.prod', '3 * math.prod'), ('// 6', '// 5'), ('+ 1)', '- 1)'), ('(p - 1)', '(p + 1)'),
    ('a*c-b*d', 'a*c+b*d'), ('x+y', 'x-y'), ('(-x)', '(x)'), (' + ', ' - '),
    ('+2*c*d', '-2*c*d'), (' + ', ' - '), ('km(4,', 'km(3,'), ('b[1]*c[2]', 'b[1]*c[1]'),
    ('b[2]*c[0]', 'b[2]*c[1]'), ('b[0]*c[1]', 'b[0]*c[2]'), ('== 1', '== 2'), ('s % 3', 's // 3'),
    ('2): 1', '2): -1'), ('4): 1', '4): -1'), ('1, 1, 1, 1', '-1, 1, 1, 1'),
    ('v[4]', 'v[5]'), ('v[1]-v[5]', 'v[1]+v[5]'), ('v[3]', 'v[2]'), (' * SIGNS[k]', ''),
    ('j > c', 'j < c'), ('-rows', 'rows'), ('(a-b)', '(a+b)'), ('= t ', '= -t '), ('-t %', 't %'),
    ('a*b*e', 'a*b'), ('bool(t)', 'not bool(t)'),
]


def mutate():
    source = pathlib.Path(__file__).read_text(encoding="ascii")
    base = [sys.executable]
    if sys.dont_write_bytecode:
        base.append("-B")
    if sys.flags.no_site:
        base.append("-S")
    if sys.flags.optimize:
        base.append("-" + "O" * sys.flags.optimize)
    flags = "%s:%s:%s" % (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)
    with tempfile.TemporaryDirectory() as d:
        for i, (a, b) in enumerate(MUTATIONS, 1):
            tag = "  # m%02d" % i
            lines = source.splitlines(True)
            which = [k for k, l in enumerate(lines) if l.rstrip().endswith(tag)]
            check(len(which) == 1, "mutation tag")
            k = which[0]
            check(lines[k].count(a) == 1, "mutation token %d" % i)
            lines[k] = lines[k].replace(a, b)
            path = pathlib.Path(d).joinpath("mutant_%02d.py" % i)
            path.write_bytes("".join(lines).encode("ascii"))
            proc = subprocess.run(base + [str(path), "--child", flags], capture_output=True)
            check(proc.returncode == 13 and proc.stderr.startswith(b"REJECT:"), "mutation survived %d" % i)
    print("mutations killed: %d/%d (physical children, exit 13)" % (len(MUTATIONS), len(MUTATIONS)))


def main():
    child = sys.argv[1:2] == ["--child"]
    if child:
        flags = "%s:%s:%s" % (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)
        if sys.argv[2:] != [flags]:
            return 98
    try:
        hist = checks()
        check(hist == HISTOGRAM, "restriction histogram")
        if not child:
            print("O+(12,3): 44817920 < 3486784401; O+(8,3): 2240; null: 0")
            print("Nonzero coordinate histogram:", hist)
            print("91 dual K-lines; 56 surgery coordinates; 6 signed blocks.")
        if sys.argv[1:] == ["--mutate"]:
            mutate()
    except Failure as error:
        print("REJECT:", error, file=sys.stderr)
        return 13
    return 0


HISTOGRAM = [(1, 240), (2, 716), (3, 860), (4, 424)]


if __name__ == "__main__":
    sys.exit(main())
