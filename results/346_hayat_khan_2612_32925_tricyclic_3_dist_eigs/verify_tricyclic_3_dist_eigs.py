"""Exact verifier for Hayat and Murad ul Islam Khan Problem 5.1 (arXiv:2612.32925v1).
Python 3.9+ stdlib only. Zero floats, zero bare assert, pure ASCII, LF.
Verifies Theorem A (even and odd detour), Theorem B (clean windows and negative
controls), Section 5.2 explicit witnesses, Section 5.3 g=6 determinant 4,
Section 5.4 all 48 (40 capped) unit-eccentricity cut-cycle graphs via exact
Faddeev-LeVerrier characteristic polynomials, mod-65521 one-sided controls,
K4 and K2,4 exact polynomials, small Theta4 counts, and 10 physical mutants.
"""
from collections import Counter, deque
from fractions import Fraction
from itertools import combinations_with_replacement
from math import isqrt
import os
import subprocess
import sys
import tempfile

P = 65521


def need(ok, label):
    if not ok:
        raise ValueError(label)


def idiv(a, b):
    return divmod(a, b)[0]


def mv(A, x):
    return [sum(a * b for a, b in zip(row, x)) for row in A]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def unit(n, *terms):
    x = [0] * n
    for i, c in terms:
        x[i] += c
    return x


def bfs(n, edges):
    adj = [[] for _ in range(n)]
    for i, j in edges:
        need(i != j and j not in adj[i], "not simple")
        adj[i].append(j)
        adj[j].append(i)
    D = []
    for i in range(n):
        d = [-1] * n
        d[i] = 0
        q = deque([i])
        while q:
            u = q.popleft()
            for v in adj[u]:
                if d[v] < 0:
                    d[v] = d[u] + 1
                    q.append(v)
        need(min(d) >= 0, "not connected")
        D.append(d)
    return D


def paths(lens, endpoint_leaf=False, midleaf=None):
    edges = []
    lis = []
    n = 2
    for l in lens:
        p = [0, *range(n, n + l - 1), 1]
        n += l - 1
        edges.extend(zip(p, p[1:]))
        lis.append(p)
    if endpoint_leaf:
        edges.append((0, n))
        n += 1
    if midleaf is not None:
        edges.append((lis[midleaf[0]][midleaf[1]], n))
        n += 1
    return bfs(n, edges), lis


def qdiv(a, b):
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def poly(A):
    n = len(A)
    I = [[int(i == j) for j in range(n)] for i in range(n)]
    B = I
    f = [1]
    for k in range(1, n + 1):
        C = list(map(list, zip(*(mv(A, c) for c in zip(*B)))))
        c, r = divmod(-sum(C[i][i] for i in range(n)), k)
        need(not r, "Newton division")
        f.append(c)
        B = C
        for i in range(n):
            B[i][i] += c
    need(not any(map(any, B)), "Cayley-Hamilton")
    a = list(map(Fraction, f))
    b = list(map(Fraction, [f[i] * (n - i) for i in range(n)]))
    while b:
        while len(a) >= len(b):
            x = qdiv(a[0], b[0])
            for j, y in enumerate(b):
                a[j] -= x * y
            while a and a[0] == 0:
                a.pop(0)
        a, b = b, a
    return f, n - len(a) + 1


def cycle_leaf(g, r, rem=None):
    es = [(i, (i + 1) % g) for i in range(g)] + [(r, g)]
    n = g + 1
    if rem is not None:
        k = 3 if rem == "P3" else 4
        es.extend((0, n + i) for i in range(k))
        es.extend([(n, n + 1), (n + 1, n + 2) if k == 3 else (n + 2, n + 3)])
        n += k
    return bfs(n, es)


def rank(cols, p=None):
    a = [[x % p if p else Fraction(x) for x in row] for row in zip(*cols)]
    i = 0
    for j in range(len(cols)):
        v = next((k for k in range(i, len(a)) if a[k][j]), None)
        if v is None:
            continue
        a[i], a[v] = a[v], a[i]
        c = a[i][j]
        u = pow(c, -1, p) if p else qdiv(Fraction(1), c)
        for k in range(i + 1, len(a)):
            s = a[k][j] * u
            for h in range(j, len(cols)):
                a[k][h] -= s * a[i][h]
                if p:
                    a[k][h] %= p
        i += 1
        if i == len(a):
            break
    return i


def kcols(D, v, k):
    cols = [v]
    for _ in range(1, k):
        cols.append(mv(D, cols[-1]))
    return cols


def check_theorem_a():
    hit = Counter()
    edge = set()
    for l in range(5, 21):
        for d in range(1, l):
            if l - d < 4 or l + d < 9:
                continue
            D, ps = paths((l, d), True)
            p = ps[0]
            h = unit(len(D), (p[0], 1), (p[1], -2), (p[2], 1))
            Dh = mv(D, h)
            q = idiv(l + d, 2)
            odd = (l + d) % 2
            ex = [(p[1], 2), (p[q + 1], -1 if odd else -2)]
            if odd:
                ex.append((p[q + 2], -1))
            need(Dh == unit(len(D), *ex), "A: Dh parity")
            D2 = mv(D, Dh)
            lo, hi = (7 - 2 * q, 2 * q - 5) if odd else (8 - 2 * q, 2 * q - 4)
            need(
                q + 1 + odd <= l - 1 and D2[p[3]] == lo < 0 < hi == D2[p[q]],
                "A: index sign",
            )
            hit[odd] += 1
            if d <= 3 and d not in edge:
                edge.add(d)
                need(l == (8, 7, 7)[d - 1], "A: threshold")
    need((hit[0], hit[1]) == (69, 63), "A: hit counts")
    print("THEOREM_A_EVEN_ODD", hit[0], hit[1])


def check_theorem_b():
    kinds = set()
    bounds = set()
    windows = 0
    for l in range(7, 14):
        for s in range(4):
            d = l - s
            D, ps = paths((l, d, l + 1), True)
            p = ps[0]
            n = len(D)
            for j in range(2, l - 1):
                if s and any(
                    abs(2 * j - l - (D[u][1] - D[u][0])) < 5 for u in (0, 1)
                ):
                    continue
                windows += 1
                w = unit(n, *zip(p[j - 2:j + 3], (1, -4, 6, -4, 1)))
                Dw = mv(D, w)
                D2 = mv(D, Dw)
                need(
                    [Dw[k] for k in p] == unit(l + 1, (j - 1, 2), (j, -4), (j + 1, 2))
                    and not Dw[-1],
                    "B main and leaf",
                )
                for Y in ps[1:]:
                    m = len(Y) - 1
                    q2 = m + D[p[j]][Y[-1]] - D[p[j]][Y[0]]
                    need(4 <= q2 <= 2 * m - 4, "B q0 boundary")
                    kinds.add(q2 % 2)
                    if q2 == 4 or q2 == 2 * m - 4:
                        bounds.add(q2 == 4)
                    profile = [sum(D[v][y] * Dw[y] for y in Y[1:-1]) for v in p]
                    vals = (1, 2, 1) if q2 % 2 else (0, 4, 0)
                    need(
                        profile == unit(l + 1, *zip(range(j - 1, j + 2), vals)),
                        "B center contributions",
                    )
                need(
                    any(abs(k - j) >= 3 for k in range(1, l))
                    and D2[p[j - 2]] == 0
                    and D2[p[j - 1]] >= 0
                    and all(not D2[p[k]] for k in range(l + 1) if abs(k - j) >= 2),
                    "B row contradiction",
                )
    D, ps = paths((8, 8, 9), midleaf=(1, 4))
    w = unit(len(D), *zip(ps[0][2:7], (1, -4, 6, -4, 1)))
    r = D[ps[1][4]][1] - D[ps[1][4]][0]
    need(abs(8 - 8 - r) < 5 and mv(D, w)[-1] != 0, "leaf-support negative control")
    D, ps = paths((9, 6))
    w = unit(len(D), *zip(ps[0][0:5], (1, -4, 6, -4, 1)))
    need(
        [mv(D, w)[v] for v in ps[0]] != unit(10, (1, 2), (2, -4), (3, 2)),
        "wrap negative control",
    )
    need(kinds == bounds == {0, 1} and windows == 126, "B edge cases")
    print("THEOREM_B_CLEAN_WINDOWS", windows)


def check_section5():
    valid = 0
    kase = Counter()
    distros = {}
    for g in range(3, 33):
        for r in range(1, idiv(g, 2) + 1):
            A = cycle_leaf(g, r)
            n = len(A)
            delta = A[0]
            if 2 * r == g:
                continue
            h0 = unit(n, (g, 1), (r, -1), (0, 1), (1, -1))
            h1 = unit(n, (g - 1, 1), (1, -1))
            c = min(r + 1, g - r - 1) - (r - 1)
            for h, ex in [
                (h0, (g, idiv(g * g, 4) + idiv(g, 2))),
                (h1, (c, (r + 1) * c)),
            ]:
                need(sum(h) == dot(h, delta) == 0 and c > 0, "S5 moments")
                Ah = mv(A, h)
                need((sum(Ah), dot(Ah, delta)) == ex, "S5 weights")
            valid += 1
    A = cycle_leaf(6, 1)
    U = ([1] * 7, A[0])
    H = ([1, -2, 1, 0, 0, 0, 0], [0, -1, 0, 0, 0, 1, 0])
    need([[dot(u, h) for h in H] for u in U] == [[0, 0], [0, 0]], "six U")
    M = [[dot(u, mv(A, h)) for h in H] for u in U]
    need(
        M == [[2, 2], [2, 4]] and M[0][0] * M[1][1] - M[1][0] * M[0][1] == 4,
        "six determinant",
    )
    for typ in ("P3", "2K2"):
        table = []
        for g in range(3, 11):
            for r in range(1, idiv(g, 2) + 1):
                cp, deg = poly(cycle_leaf(g, r, typ))
                need(deg >= 4, "radius-one hit")
                table.append((g, r, deg))
                kase["broad"] += 1
                if g != 9:
                    kase["cap"] += 1
        distros[typ] = [z[2] for z in table]
    need(valid == 240 and kase["broad"] == 48 and kase["cap"] == 40, "S5 counts")
    print("SECTION5_WITNESSES", valid, "G6_DET", 4, "BROAD_CAP", kase["broad"], kase["cap"])
    for typ in ("P3", "2K2"):
        print("DEGREE", typ, *distros[typ])


def check_controls():
    need(all(P % k for k in range(2, isqrt(P) + 1)), "prime P")
    zero = tuple(
        tuple(P * (1 + i) * int(i == j) for j in range(5)) for i in range(5)
    )
    cols = kcols(zero, [1] * 5, 5)
    need(rank(cols, P) == 1 and rank(cols) == 5, "mod-rank drop inconclusive")
    Dk4 = bfs(4, [(i, j) for i in range(4) for j in range(i + 1, 4)])
    cp4, deg4 = poly(Dk4)
    need(deg4 == 2 and cp4 == [1, 0, -6, -8, -3], "K4 exact polynomial")
    D, _ = paths((2, 2, 2, 2))
    cp, deg = poly(D)
    expected = [1]
    for a in [[1, 2]] * 4 + [[1, -8, 4]]:
        b = [0] * (len(expected) + len(a) - 1)
        for i, x in enumerate(expected):
            for j, y in enumerate(a):
                b[i + j] += x * y
        expected = b
    need(deg == 3 and cp == expected and rank(kcols(D, [1] * 6, 5), P) < 5, "K24 poly")
    testD, _ = paths((2, 3, 4, 5))
    c = kcols(testD, unit(len(testD), (0, 1)), 5)
    need(rank(c, P) == rank(c) == 5, "positive mod-5 certificate")
    lens = [
        v for v in combinations_with_replacement(range(1, 5), 4) if v.count(1) <= 1
    ]
    need(
        (
            len(lens),
            sum(2 + sum(idiv(l, 2) for l in set(v)) for v in lens),
            sum(sum(v) - 1 for v in lens),
        )
        == (25, 114, 255),
        "small theta orbit figures",
    )
    print("CONTROLS_OK_K4_K24_MOD65521_THETA_25_114_255")


MUTANTS = [
    ("a-drop-odd-term", "ex.append((p[q + 2], -1))", "pass"),
    ("a-bad-threshold", "need(l == (8, 7, 7)[d - 1],", "need(l == (7, 7, 7)[d - 1],"),
    ("b-wrong-half-vals", "vals = (1, 2, 1) if q2 % 2 else (0, 4, 0)", "vals = (0, 4, 0)"),
    ("b-flip-leaf-ctrl", "and mv(D, w)[-1] != 0,", "and mv(D, w)[-1] == 0,"),
    ("s5-old-bad-h0", "h0 = unit(n, (g, 1), (r, -1), (0, 1), (1, -1))", "h0 = unit(n, (0, 1), (1, -1))"),
    ("s5-old-bad-h1", "h1 = unit(n, (g - 1, 1), (1, -1))", "h1 = unit(n, (0, 1), (r, -(r + 1)), (g, r))"),
    ("s5-wrong-cap-42", 'kase["cap"] == 40', 'kase["cap"] == 42'),
    ("s5-bad-g6-det", "M[0][0] * M[1][1] - M[1][0] * M[0][1] == 4", "M[0][0] * M[1][1] - M[1][0] * M[0][1] == 2"),
    ("mod-accept-drop", "need(rank(cols, P) == 1 and rank(cols) == 5,", "need(rank(cols, P) == rank(cols),"),
    ("k24-wrong-root-count", "need(deg == 3 and cp == expected", "need(deg == 4 and cp == expected"),
]


def run_mutants():
    src = open(__file__, "r", encoding="ascii").read()
    sep = chr(10) + "MUTANTS = ["
    head, tail = src.split(sep, 1)
    killed = 0
    for name, old, new in MUTANTS:
        need(head.count(old) == 1, ("mutant anchor not unique", name))
        patched = head.replace(old, new, 1) + sep + tail
        fd, path = tempfile.mkstemp(prefix="tricyclic_mut_", suffix=".py")
        os.close(fd)
        try:
            with open(path, "w", encoding="ascii", newline=chr(10)) as fh:
                fh.write(patched)
            flags = ["-B", "-S", "-O"] if not __debug__ else ["-B", "-S"]
            proc = subprocess.run(
                [sys.executable] + flags + [path, "--probe"],
                capture_output=True,
                timeout=30,
            )
            need(proc.returncode != 0, ("mutant survived", name))
            killed += 1
        finally:
            if os.path.exists(path):
                os.remove(path)
    print("PHYSICAL_MUTANTS_KILLED", killed, "OF", len(MUTANTS))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    check_theorem_a()
    check_theorem_b()
    check_section5()
    check_controls()
    if "--probe" not in sys.argv[1:]:
        run_mutants()
        print("PASS: HAYAT_KHAN_PROBLEM_5_1_CORE_VERIFIED")


if __name__ == "__main__":
    main()
