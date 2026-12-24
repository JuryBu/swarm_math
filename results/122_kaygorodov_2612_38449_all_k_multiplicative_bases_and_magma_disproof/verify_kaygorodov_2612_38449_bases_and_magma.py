"""Independent exact verification for multiplicative basis counts N(A)=k and magma degeneration disproofs."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
import sys


class Rejection(Exception):
    pass


def check(ok, tag):
    if not ok:
        raise Rejection(tag)


def div(a, b):
    return F(a, b)


def rank(rows):
    if not rows:
        return 0
    a = [list(row) for row in rows]
    pivot = 0
    for j in range(len(a[0])):
        p = next((i for i in range(pivot, len(a)) if a[i][j]), None)
        if p is None:
            continue
        a[pivot], a[p] = a[p], a[pivot]
        for i in range(pivot + 1, len(a)):
            if a[i][j]:
                c, d = a[pivot][j], a[i][j]
                a[i] = [c * x - d * y for x, y in zip(a[i], a[pivot])]
        pivot += 1
    return pivot


def ell(y):
    total = sum((i + 1) * v for i, v in enumerate(y) if i)
    return tuple(total + (v if i == 0 else -i * v) for i, v in enumerate(y))


def mult(x, y):
    return tuple(a * b for a, b in zip(x, ell(y)))


def line(x):
    p = next((t for t in x if t), None)
    return tuple(div(t, p) for t in x) if p else ()


def idems(n):
    ans = []
    for mask in range(1, 1 << n):
        s = [i for i in range(n) if mask & (1 << i)]
        w = sum(div(i + 1, i) for i in s if i)
        h = div(1, w - 1)
        x = tuple((div(h, i) if i else -h) if i in s else 0 for i in range(n))
        check(mult(x, x) == x, "IDEM")
        ans.append(x)
    return ans


def basis(n):
    es = idems(n)
    lines = [line(x) for x in es]
    idx = {x: i for i, x in enumerate(lines)}
    idx[()] = -1
    mul = [[idx.get(line(mult(x, y)), -2) for y in es] for x in es]
    ans = set()

    def extend(s, candidates):
        if len(s) == n:
            if all(mul[i][j] == -1 or mul[i][j] in s for i in s for j in s):
                if rank([es[i] for i in s]) == n:
                    ans.add(frozenset(lines[i] for i in s))
            return
        for t, i in enumerate(candidates):
            rest = [j for j in candidates[t + 1:] if min(mul[i][j], mul[j][i]) >= -1]
            if len(rest) + len(s) + 1 >= n:
                extend(s + [i], rest)

    extend([], list(range(len(es))))
    units = [tuple(int(i == j) for i in range(n)) for j in range(n)]
    want = {frozenset(units)}
    for i in range(1, n):
        x = list(units[i])
        x[0] = -i
        want.add(frozenset(units[:i] + [line(x)] + units[i + 1:]))
    check(ans == want and len(ans) == n, "BASIS")
    return len(es), len(ans)


def tensor(n, data):
    return [[[data(i, j, h) for h in range(n)] for j in range(n)] for i in range(n)]


def tangent(n, m):
    rows = []
    for a, b in product(range(n), repeat=2):
        col = []
        for i, j, h in product(range(n), repeat=3):
            val = int(h == a) * m[i][j][b]
            val -= int(i == b) * m[a][j][h]
            val -= int(j == b) * m[i][a][h]
            col.append(val)
        rows.append(col)
    return rows


def geom(n):
    m = tensor(n, lambda i, j, h: int(i == j == h))
    orb = tangent(n, m)
    par = [
        [int((i, j, h) == (a, b, a)) for i, j, h in product(range(n), repeat=3)]
        for a, b in product(range(n), repeat=2)
        if a != b
    ]
    return rank(orb), rank(par), rank(orb + par)


def magmas():
    dims = []
    for table in product(range(2), repeat=4):
        m = tensor(2, lambda i, j, h: int(table[2 * i + j] == h))
        dims.append(rank(tangent(2, m)))
    return tuple(dims)


def support(n):
    es = idems(n)
    check(len(es) == (1 << n) - 1 and len(set(map(line, es))) == len(es), "IDEM")


def small_geometry():
    check([geom(n) for n in (2, 3, 4)] == [(4, 2, 6), (9, 6, 15), (16, 12, 28)], "GEOM")
    check(magmas() == EXPECT_MAGMA, "GEOM")


def probe(tag):
    if tag == "IDEM":
        for n in range(1, 6):
            support(n)
    elif tag == "BASIS":
        basis(3)
    elif tag == "GEOM":
        small_geometry()
    else:
        raise RuntimeError("unknown probe")


MUTATIONS = [
    ("IDEM", "(i + 1) * v", "(i + 2) * v"),
    ("IDEM", "else -i * v", "else i * v"),
    ("IDEM", "v if i == 0", "-v if i == 0"),
    ("IDEM", "div(i + 1, i)", "div(i + 2, i)"),
    ("IDEM", "div(1, w - 1)", "div(2, w - 1)"),
    ("IDEM", "if i else -h", "if i else h"),
    ("IDEM", "for a, b in zip(x, ell(y))", "for a, b in zip(y, ell(x[::-1]))"),
    ("BASIS", "x[0] = -i", "x[0] = i"),
    ("BASIS", "rank([es[i] for i in s]) == n", "rank([es[i] for i in s]) < n"),
    ("GEOM", "int(h == a) * m[i][j][b]", "0 * m[i][j][b]"),
    ("GEOM", "val -= int(i == b)", "val += int(i == b)"),
    ("GEOM", "val -= int(j == b)", "val += int(j == b)"),
    ("GEOM", "(a, b, a)) for i, j, h", "(a, a, a)) for i, j, h"),
    ("GEOM", "int(i == j == h)", "int(i == j)"),
]


def controls():
    import ast
    src = Path(__file__).read_bytes().decode("ascii")
    check(not any(chr(i) in src for i in (47, 92)), "FORMAT")
    check(
        not any(
            isinstance(n, (ast.Assert, ast.Pow)) or (isinstance(n, ast.Constant) and isinstance(n.value, float))
            for n in ast.walk(ast.parse(src))
        ),
        "FORMAT",
    )
    head, marker, tail = src.partition("MUTATIONS = [")
    with TemporaryDirectory() as tmp:
        for i, (tag, old, new) in enumerate(MUTATIONS):
            check(head.count(old) == 1, "PATCH" + str(i))
            p = Path(tmp).joinpath("m" + str(i) + ".py")
            p.write_bytes((head.replace(old, new, 1) + marker + tail).encode("ascii"))
            args = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                args.append("-O")
            run = subprocess.run(
                args + [str(p), tag],
                capture_output=True,
                timeout=30,
                env=dict(os.environ, PYTHONUTF8="0"),
            )
            ok = run.returncode == 23 and run.stdout == ("REJECT " + tag + chr(10)).encode("ascii") and not run.stderr
            check(ok, "CONTROL" + str(i) + " " + repr((run.returncode, run.stdout, run.stderr)))
    return len(MUTATIONS)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2:
        try:
            probe(sys.argv[1])
        except Rejection as e:
            print("REJECT " + str(e))
            return 23
        print("SURVIVED")
        return 0
    for tag in ("IDEM", "BASIS", "GEOM"):
        probe(tag)
    res_bases = [basis(n) for n in range(1, 6)]
    res_magmas = magmas()
    res_geom = [geom(n) for n in (2, 3, 4)]
    killed = controls()
    print(
        "PASS: KAYGORODOV_2612_38449 BASES=" + str(res_bases)
        + " MAGMA_MAX_RANK=" + str(max(res_magmas))
        + " DIM_GAP=" + str(res_geom)
        + " MUTATIONS=" + str(killed) + "_KILLED"
    )
    return 0


EXPECT_MAGMA = (3, 4, 4, 2, 4, 2, 4, 4, 4, 4, 3, 4, 3, 4, 4, 3)

if __name__ == "__main__":
    sys.exit(main())
