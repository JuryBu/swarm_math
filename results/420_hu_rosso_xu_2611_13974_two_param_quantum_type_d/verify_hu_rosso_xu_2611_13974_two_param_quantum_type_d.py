from __future__ import annotations

import ast
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile


def ck(test, name):
    if not test:
        raise ValueError(name)


def zeros(h, w):
    return [[0 for _ in range(w)] for _ in range(h)]


def tr(m):
    return [list(v) for v in zip(*m)]


def neg(m):
    return [[-x for x in row] for row in m]


def add(a, b, sign):
    return [[x + sign * y for x, y in zip(u, v)] for u, v in zip(a, b)]


def join(a, b):
    return [x + y for x, y in zip(a, b)]


def act(m, x):
    return [sum(a * b for a, b in zip(u, x)) for u in m]


def euler(n):
    a = zeros(n, n)
    for i in range(n):
        a[i][i] = 1
    for i in range(n - 2):
        a[i][i + 1] = -1
    a[n - 3][n - 1] = -1
    a[n - 2][n - 1] = -1
    a[n - 1][n - 2] = 1
    return a


def printed(i, j, n):
    # Independent row/column lookup of the monomials in Definition 6.2.
    if i == j:
        return (1, -1)
    if (i, j) == (n - 2, n - 1):
        return (-1, -1)
    if (i, j) == (n - 1, n - 2):
        return (1, 1)
    if (j == i + 1 and j < n - 1) or (i, j) == (n - 3, n - 1):
        return (-1, 0)
    if (i == j + 1 and i < n - 1) or (i, j) == (n - 1, n - 3):
        return (0, 1)
    return (0, 0)


def smith(m):
    a = [r[:] for r in m]
    h, w = len(a), len(a[0])
    for k in range(min(h, w)):
        nz = [(abs(a[i][j]), i, j) for i in range(k, h) for j in range(k, w) if a[i][j]]
        if not nz:
            break
        _, i, j = min(nz)
        a[k], a[i] = a[i], a[k]
        for row in a:
            row[k], row[j] = row[j], row[k]
        while True:
            i = next((v for v in range(k + 1, h) if a[v][k]), None)
            if i is not None:
                t = a[i][k] // a[k][k]
                a[i] = [x - t * y for x, y in zip(a[i], a[k])]
                if a[i][k]:
                    a[i], a[k] = a[k], a[i]
                continue
            j = next((v for v in range(k + 1, w) if a[k][v]), None)
            if j is not None:
                t = a[k][j] // a[k][k]
                for row in a:
                    row[j] -= t * row[k]
                if a[k][j]:
                    for row in a:
                        row[j], row[k] = row[k], row[j]
                continue
            bad = next((i for i in range(k + 1, h) if any(a[i][j] % a[k][k] for j in range(k + 1, w))), None)
            if bad is None:
                break
            a[k] = [x + y for x, y in zip(a[k], a[bad])]
    diag = [abs(a[i][i]) for i in range(min(h, w)) if a[i][i]]
    ck(all(not a[i][j] for i in range(h) for j in range(w) if i != j), "smith-off-diag")
    ck(all(y % x == 0 for x, y in zip(diag, diag[1:])), "smith-divisibility")
    return diag


def det(m):
    if not m:
        return 1
    return sum((-1) ** j * x * det([r[:j] + r[j + 1:] for r in m[1:]]) for j, x in enumerate(m[0]) if x)


def rank(m):
    a = [r[:] for r in m]
    pivot = 0
    for j in range(len(m[0])):
        p = next((i for i in range(pivot, len(a)) if a[i][j]), None)
        if p is None:
            continue
        a[pivot], a[p] = a[p], a[pivot]
        for i in range(pivot + 1, len(a)):
            if a[i][j]:
                c, d = a[pivot][j], a[i][j]
                a[i] = [c * x - d * y for x, y in zip(a[i], a[pivot])]
                g = math.gcd(*a[i])
                if g:
                    a[i] = [x // g for x in a[i]]
        pivot += 1
    return pivot


def mul(x, y, twist):
    # Canonical monomial p^a X^b Y^c, XY=p YX; no numeric parameter evaluation.
    a, b, c = x
    d, e, f = y
    return (a + d - twist * c * e, b + e, c + f)


def plane():
    x, y = (0, 1, 0), (0, 0, 1)
    ck(mul(x, y, 1) == (0, 1, 1), "ordered tail")
    ck(mul(y, x, 1) == (-1, 1, 1), "reverse tail")
    ck(mul(x, y, 0) == mul(y, x, 0), "commuting specialization")
    m = list(itertools.product(range(2), repeat=3))
    for a, b, c in itertools.product(m, repeat=3):
        ck(mul(mul(a, b, 1), c, 1) == mul(a, mul(b, c, 1), 1), "associativity")


def dressing(c, d):
    # Columns w_i of adj(C)D give m=16 and C w_i=4D_i.
    n = len(c)
    adj = [[(-1) ** (i + j) * det([row[:i] + row[i + 1:] for k, row in enumerate(c) if k != j])
            for j in range(n)] for i in range(n)]
    ws = [act(adj, col) for col in tr(d)]
    hs = []
    for i, w in enumerate(ws):
        h = [2 * x for x in act(c, w)]
        ck(h == [8 * row[i] for row in d], "dressing exponent")
        hs.append(h)
    for i, j in itertools.product(range(n), repeat=2):
        hij, hji = hs[j][i], hs[i][j]
        ck(-hji == hij, "mixed EF phases")
        ck(2 * hij == 16 * d[i][j], "new toral action")
        for k in range(1 - c[i][j]):
            ck(16 * d[j][i] + hij - hji == 0, "positive Serre phase")
            ck(-16 * d[i][j] - hji + hij == 0, "negative Serre phase")
    for k in range(2 * n):
        u, v = ([int(i == k) for i in range(n)], [int(i + n == k) for i in range(n)])
        s = [x + y for x, y in zip(u, v)]
        t = [2 * x for x in act(tr(ws), s)]
        p, z = [x + y for x, y in zip(u, t)], [x - y for x, y in zip(v, t)]
        drift = [a - b - x + y for a, b, x, y in zip(p, z, u, v)]
        ck(act(c, drift) == [16 * row[k % n] for row in d], "torus action after shear")
        ck([x + y for x, y in zip(p, z)] == s, "torus inverse shear")
        ck([x - y for x, y in zip(p, t)] == u and [x + y for x, y in zip(z, t)] == v, "unimodular")


def check(n):
    a = euler(n)
    b = neg(tr(a))
    c = add(a, b, -1)
    d = add(a, b, 1)
    for i, j in itertools.product(range(n), repeat=2):
        ck((a[i][j], b[i][j]) == printed(i, j, n), "matrix from source")
    sr = join(a, neg(tr(a)))
    ss = join(b, neg(tr(b)))
    m = sr + ss
    one = join(c, neg(c))
    for j in range(2 * n):
        vec = [int(k == j) for k in range(2 * n)]
        for i in range(n):
            t = printed(i, j, n) if j < n else tuple(-v for v in printed(j - n, i, n))
            ck((act(sr, vec)[i], act(ss, vec)[i]) == t, "dual columns")
            ck(act(one, vec)[i] == t[0] - t[1], "one-parameter action")
    dressing(c, d)
    sd, sc, sm, so = map(smith, (d, c, m, one))
    odd = n % 2
    ck(det(c) == 4, "Cartan determinant")
    ck(det(d) == 4 * (1 - odd), "skew determinant")
    ck(sd == ([1] * (n - 1) if odd else [1] * (n - 2) + [2, 2]), "skew SNF")
    ck(sc == ([1] * (n - 1) + [4] if odd else [1] * (n - 2) + [2, 2]), "Cartan SNF")
    ck(so == sc, "one-parameter SNF")
    ck(len(sm) == rank(m) == 2 * n - odd, "two-parameter unit kernel")
    ck(rank(one) == n, "one-parameter unit kernel")
    for j in range(n):
        v = [int(i == j) for i in range(n)]
        ck(act(one, v + v) == [0] * n, "diagonal central")
    if odd:
        v = [2 * (1 - i % 2) for i in range(n - 2)] + [-1, 1]
        ck(act(m, v + v) == [0] * (2 * n) and math.gcd(*v) == 1, "odd primitive unit")
    ck(det([list(printed(0, 1, n)), list(printed(1, 0, n))]) == -1, "scalar rank two")
    ck(printed(n - 1, n - 2, n) == (1, 1), "tail XY")
    print("D%d  SNF(C)=%s  SNF(S)=%s  SNF(M)=%s  central=%d:%d  reduced-units=%d:%d" % (
        n, sc, sd, sm, odd, n, 2 * n - odd, n))


def verify():
    plane()
    ck(smith([[6, 0], [0, 10]]) == [2, 30], "smith mixing")
    ck(smith([[0, 0, 3], [4, 0, 0]]) == [1, 12], "smith rectangular")
    for n in range(4, 9):
        check(n)


# END PRODUCTION
def mutants():
    # All replacements are confined to actual executable production code.
    specs = [
        ("a[i][i] = 1", "a[i][i] = -1"),
        ("a[i][i + 1] = -1", "a[i][i + 1] = 0"),
        ("a[n - 3][n - 1] = -1", "a[n - 3][n - 1] = 0"),
        ("a[n - 2][n - 1] = -1", "a[n - 2][n - 1] = 0"),
        ("a[n - 1][n - 2] = 1", "a[n - 1][n - 2] = -1"),
        ("return (1, -1)", "return (1, 1)"),
        ("return (-1, -1)", "return (1, -1)"),
        ("return (1, 1)", "return (-1, 1)"),
        ("return (-1, 0)", "return (0, -1)"),
        ("return (0, 1)", "return (1, 0)"),
        ("return (0, 0)", "return (1, 0)"),
        ("b = neg(tr(a))", "b = tr(a)"),
        ("c = add(a, b, -1)", "c = add(a, b, 1)"),
        ("d = add(a, b, 1)", "d = add(a, b, -1)"),
        ("sr = join(a, neg(tr(a)))", "sr = join(a, tr(a))"),
        ("ss = join(b, neg(tr(b)))", "ss = join(b, tr(b))"),
        ("one = join(c, neg(c))", "one = join(c, c)"),
        ("m = sr + ss", "m = sr + sr"),
        ("twist * c * e", "twist * b * f"),
        ("b + e, c + f", "b - e, c + f"),
        ("b + e, c + f", "b + e, c - f"),
        ("a + d - twist", "a - d - twist"),
        ("+ [-1, 1]", "+ [1, 1]"),
        ("2 * (1 - i % 2)", "1 * (1 - i % 2)"),
        ("return pivot", "return pivot + 1"),
        ("h = [2 * x for x in act(c, w)]", "h = [x for x in act(c, w)]"),

        ("p, z = [x + y", "p, z = [x - y"),
        ("t = [2 * x for x in act(tr(ws), s)]", "t = [x for x in act(tr(ws), s)]"),
        ("ck(2 * hij == 16 * d[i][j]", "ck(2 * hij == 15 * d[i][j]"),
        ("return diag", "return diag[::-1]"),
        ("for j, x in enumerate(m[0]) if x)", "for j, x in enumerate(m[0]) if x > 0)"),
        ("return [list(v) for v in zip(*m)]", "return [list(v) for v in m]"),
    ]
    path = pathlib.Path(__file__)
    head, tail = path.read_text(encoding="ascii").split("# END PRODUCTION", 1)
    with tempfile.TemporaryDirectory() as t:
        for i, (old, new) in enumerate(specs):
            ck(head.count(old) == 1, "unique mutation %d" % i)
            p = pathlib.Path(t, "m%02d.py" % i)
            p.write_bytes((head.replace(old, new, 1) + "# END PRODUCTION" + tail).encode("ascii"))
            for opt in ([], ["-O"]):
                r = subprocess.run([sys.executable, "-B", "-S"] + opt + [str(p)], capture_output=True, timeout=90)
                ck(r.returncode != 0 and b"ValueError" in r.stderr, "survivor or invalid failure %d" % i)
    print("Physical source mutants: %d/%d rejected by production tests in BOTH modes." % (len(specs), len(specs)))


def main():
    for s in (sys.stdout, sys.stderr):
        s.reconfigure(encoding="utf-8", newline="\n")
    data = pathlib.Path(__file__).read_bytes()
    ck(data.endswith(b"\n") and b"\r" not in data and data.isascii(), "ASCII/LF")
    nodes = list(ast.walk(ast.parse(data)))
    ck(not any(isinstance(x, (ast.Div, ast.Assert)) for x in nodes), "syntax")
    ck(not any(isinstance(x, ast.Constant) and isinstance(x.value, float) for x in nodes), "no floats")
    ck(max(map(len, data.splitlines())) <= 115, "line width")
    verify()
    if sys.argv[1:] == ["--mutate"]:
        mutants()


if __name__ == "__main__":
    main()
