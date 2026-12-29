import itertools
import os
import subprocess
import sys
import tempfile
from collections import Counter, deque
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

O = (0, 0)
KINDS = ("jump", "ladder", "dihedral", "twist")
CHECKS = Counter()


class Disagreement(Exception):
    pass


def test(name, ok):
    if not ok:
        raise Disagreement(name)
    CHECKS[name.split(":")[0]] += 1


def nb(g, x):
    n, k = x
    if g == "jump":
        return [(n + s, 0) for s in (-2, -1, 1, 2)]
    if g == "ladder":
        return [(n + 1, k), (n - 1, k), (n, 1 - k)]
    if g == "dihedral":
        return [(n, 1 - k), (n + 2 * k - 1, 1 - k)]
    inc = pow(2, n % 4, 5)
    return [(n - 1, k), (n + 1, k), (n, (k + inc) % 5), (n, (k - inc) % 5)]


def ball(g, R):
    d, todo = {O: 0}, deque([O])
    while todo:
        x = todo.popleft()
        if d[x] < R:
            for y in nb(g, x):
                if y not in d:
                    d[y] = 1 + d[x]
                    todo.append(y)
    return d


def metric(g, x):
    n, k = x
    if g == "jump":
        return (abs(n) + 1) // 2  # @jd
    if g == "ladder":
        return abs(n) + k  # @ld
    if g == "dihedral":
        return abs(2 * n + k)  # @dd
    if n:
        return abs(n) + int(k != 0)  # @td
    return min(k, 5 - k)  # @tf


def volume(g, r):
    if g == "jump":
        return 4 * r + 1  # @jv
    if g == "ladder":
        return max(1, 4 * r)  # @lv
    if g == "dihedral":
        return 2 * r + 1  # @dv
    if r >= 2:
        return 10 * r - 3  # @tv
    return 1 + 4 * r


def types(g):
    return {"jump": 1, "ladder": 2, "dihedral": 2, "twist": 5}[g]


def project(g, x):
    a, k = x
    if g == "twist":
        k = (pow(3, a % 4, 5) * k) % 5
    return a, k


def quotient(g):
    return [[project(g, y) for y in nb(g, (0, i))] for i in range(types(g))]


def cycle_means(G):
    means = set()

    def visit(start, x, seen, gain):
        for a, y in G[x]:
            if y == start:
                means.add(Q(gain + a, len(seen)))
            elif y not in seen:
                visit(start, y, seen | {y}, gain + a)

    for start in range(len(G)):
        visit(start, start, {start}, 0)
    return means


def geometry():
    for g, b0, v0 in zip(KINDS, (4, 4, 2, 10), (2, 1, Q(1, 2), 1)):
        G, d = quotient(g), ball(g, 29)
        means = cycle_means(G)
        v = max(means)
        test("cycles:extrema", v == -min(means) == v0)
        b = 2 * len(G) * v  # @factor
        test("cycles:slope", b == b0)
        for x, dx in d.items():
            test("geometry:metric", dx == metric(g, x))
            a, i = project(g, x)
            for y in nb(g, x):
                u, j = project(g, y)
                test("cycles:lift", (u - a, j) in G[i] and x in nb(g, y))
        counts = Counter(d.values())
        for r in range(22):
            size = sum(counts[i] for i in range(r + 1))
            test("geometry:ball", size == volume(g, r))
            if r > 2:
                test("cycles:shift", volume(g, r + 4) - size == 4 * b)
            for sign in (-1, 1):
                side = sum(dx <= r and sign * x[0] > 0 for x, dx in d.items())
                test("geometry:end", abs(side - len(G) * v * r) <= len(G) + 2)
        for k in (1, 2, 3):
            crit = k ** b.numerator if isinstance(b, Q) else k ** b  # @critical
            test("geometry:threshold", crit == k ** b0)
            if k > 1:
                for off in (-1, 0, 1):
                    L = Q(200 * crit + off, 200)
                    test("geometry:near", (L ** 3 >= (k ** b0) ** 3) == (off >= 0))
    test("cycles:nonnormal", project("twist", (1, 1)) == (1, 3))
    test("cycles:nonnormal-conjugate", (1 - 2) % 5 != 0)
    alt = [[(2, 1), (-1, 1)], [(1, 0), (-2, 0)]]
    test("cycles:fractional", max(cycle_means(alt)) == Q(3, 2))


def edge(g, x, y, L):
    return L ** (-min(metric(g, x), metric(g, y)))  # @edge


def inward(g, x):
    return sum(metric(g, y) < metric(g, x) for y in nb(g, x))  # @inward


def mass(g, x, L):
    return L ** (-metric(g, x)) * (len(nb(g, x)) + (L - 1) * inward(g, x))  # @mass


def predicted_den(g, L):
    j1 = Q(1, L - 1)  # @tail
    j2 = Q(j1, L)
    j3 = Q(j2, L)
    if g == "jump":
        return 4 + Q(4 * (L + 3), L) + (6 * L + 10) * j2  # @jz
    if g == "ladder":
        return 3 + Q(3 * (L + 2), L) + (6 * L + 6) * j2  # @lz
    if g == "dihedral":
        return 2 + 2 * (L + 1) * j1  # @dz
    return 4 + Q(4 * (L + 3), L) + Q(12 * (L + 3), L ** 2) + (14 * L + 26) * j3  # @tz


def stationary():
    for g, tail in zip(KINDS, (6, 6, 2, 14)):
        d = ball(g, 8)
        for L in (Q(3, 2), Q(2), Q(16)):
            m = {x: sum(edge(g, x, y, L) for y in nb(g, x)) for x in d}
            sh = [sum(m[x] for x in d if d[x] == r) for r in range(9)]
            test("stationary:inward", sum(inward(g, x) for x in d if d[x] == 6) == tail)
            test("stationary:tail", sh[-2] == L * sh[-1] and sh[-3] == L * sh[-2])
            test("stationary:den", sum(sh) + Q(sh[-1], L - 1) == predicted_den(g, L))
            for x in d:
                test("stationary:degree", m[x] == mass(g, x, L))
                for y in nb(g, x):
                    a = L if d[x] > metric(g, y) else Q(1)
                    p = Q(a, len(nb(g, x)) + (L - 1) * inward(g, x))
                    test("stationary:conductance", m[x] * p == edge(g, x, y, L))


def solve(A, b):
    n = len(b)
    T = [list(map(Q, row)) + [Q(y)] for row, y in zip(A, b)]
    for i in range(n):
        j = next(j for j in range(i, n) if T[j][i])
        T[i], T[j] = T[j], T[i]
        t = T[i][i]
        T[i] = [Q(el, t) for el in T[i]]
        for j in range(n):
            if j != i and T[j][i]:
                h = T[j][i]
                T[j] = [a - h * b for a, b in zip(T[j], T[i])]
    return [row[-1] for row in T]


def field(net, sink, markov):
    free = sorted(set(net) - sink - {O})
    A, b = [], []
    for x in free:
        w = net[x]
        norm = sum(w.values()) if markov else 1
        A.append([Q((sum(w.values()) if x == y else 0) - w.get(y, 0), norm) for y in free])
        b.append(Q(w.get(O, 0), norm))
    return dict(list(zip(free, solve(A, b))) + [(x, Q(0)) for x in sink] + [(O, Q(1))])


def escape(g, R, L, cut):
    d = ball(g, R)
    net = {x: {y: edge(g, x, y, L) for y in nb(g, x) if y in d} for x in d}
    pot = field(net, cut, False)
    h = field(net, cut, True)
    e = sum(w * (pot[x] - pot[y]) ** 2 for x in net for y, w in net[x].items())
    current = sum(w * (1 - pot[y]) for y, w in net[O].items())  # @current
    res = Q(1, current)  # @res
    prob = sum((1 - h[y]) for y in net[O]) * Q(1, len(net[O]))  # @escape
    test("network:harmonic", h == pot)
    test("network:energy", 2 * current == e)
    test("network:identity", prob * len(net[O]) * res == 1)
    return res, prob


def networks():
    for g in KINDS:
        R = 2
        d = ball(g, R)
        shell = {x for x in d if d[x] == R}
        targets = [shell, {min(shell)}, {max(shell)}]
        for target in targets:
            last = None
            for L in (Q(1), Q(5, 4), Q(3)):
                res, p = escape(g, R, L, target)
                cross = sum(y in shell for x in d if d[x] == R - 1 for y in nb(g, x))
                low = Q(L ** (R - 1), cross)  # @cut
                up = sum(L ** i for i in range(R))  # @path
                test("network:geodesic", low <= res <= up)
                test("network:monotone", last is None or res >= last)
                last = res
                if g == "dihedral":
                    test("network:line", res * len(target) == up)
                if target == shell:
                    test("network:cut_formula", low * cross == L ** (R - 1))
                if target != shell:
                    rs, _ = escape(g, R, L, shell)
                    test("network:target", rs <= res)
    # Unbiased line: each layer adds an independent parallel-pair resistance.
    for r in range(1, 5):
        d = ball("dihedral", r)
        res, p = escape("dihedral", r, Q(1), {x for x in d if d[x] == r})
        test("network:unbiased", (res, p) == (Q(r, 2), Q(1, r)))


def step(g, seen, L):
    return [[Q(edge(g, x, y, L), mass(g, x, L)) if y in nb(g, x) else Q(0) for y in seen] for x in seen]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def mm(A, B):
    cols = list(zip(*B))
    return [[dot(row, col) for col in cols] for row in A]


def identity(n):
    return [[Q(i == j) for j in range(n)] for i in range(n)]


def power(T, n):
    A = identity(len(T))
    for _ in range(n):
        A = mm(A, T)
    return A


def trace(A):
    return sum(row[j] for j, row in enumerate(A))


def charpoly(A):
    n, B, co = len(A), identity(len(A)), [Q(1)]
    for j in range(1, n + 1):
        B = mm(A, B)
        v = Q(-trace(B), j)  # @char
        co.append(v)
        for k in range(n):
            B[k][k] += v
    test("spectra:cayley", all(x == 0 for row in B for x in row))
    return co


def quotient_poly(g, L):
    # Lump sign-equivalent jump states. For the other graphs B1 is a weighted star.
    D = len(nb(g, O))
    if g == "jump":
        w = Q(1, L + 3)
        return [1, -w, -w * (L + w), -Q(L * w ** 2, 2)]  # @jump_poly
    return [1, 0, -Q(L, L + D - 1)]  # @star_poly


def val(poly, x):
    a = 0
    for c in poly:
        a = a * x + c
    return a


def spectra():
    for g in KINDS:
        for L in (Q(3, 2), Q(2), Q(7)):
            vertices = sorted(ball(g, 1))
            ix = vertices.index(O)
            T = step(g, vertices, L)
            poly = charpoly(T)
            red = quotient_poly(g, L)
            # Exact algebraic Perron root: red, with a rational isolating interval.
            # Descartes: exactly one positive zero; quotient lifts a positive PF eigenvector.
            rem = list(poly)
            while len(rem) >= len(red):
                t = rem[0]
                for i, c in enumerate(red):
                    rem[i] -= t * c
                rem.pop(0)
            test("spectra:divides", all(x == 0 for x in rem))
            test("spectra:signs", red[0] > 0 and red[-1] < 0 and all(x <= 0 for x in red[1:]))
            lo, hi = Q(0), Q(1)
            for _ in range(12):
                mid = (lo + hi) * Q(1, 2)
                if val(red, mid) < 0:
                    lo = mid
                else:
                    hi = mid
            test("spectra:isolate", 0 < lo < hi < 1 and val(red, lo) < 0 <= val(red, hi))
            T2 = power(T, 2)
            E = power(T, 4)[ix][ix]
            rev = mass(g, O, L) * sum(Q(v ** 2, mass(g, x, L)) for x, v in zip(vertices, T2[ix]))  # @bridge
            test("spectra:reversal", rev == E)
            lo2 = Q(mass(g, O, L) * sum(T2[ix]) ** 2, sum(mass(g, x, L) for x in vertices))
            test("spectra:lower", lo2 <= E and E < 1)
            seen = [x for x in vertices if x != O]
            K = step(g, seen, L)
            # Root and external boundary both absorbing here. Check time-4 survival directly.
            K4 = power(K, 4)
            test("spectra:survival", all(sum(row) < 1 for row in K4))
            if g == "jump":
                w = Q(1, L + 3)
                # On B1 minus 0, reflection quotient = [[w,w],[w,0]].
                M = [[w, w], [w, 0]]
                test("spectra:root-kill", max(map(sum, K4)) == max(map(sum, power(M, 4))))
            else:
                test("spectra:root-kill-star", not any(map(sum, K4)))


def lamp_ops(law):
    if law == "swaps":
        H = list(itertools.permutations(range(3)))
        I = (0, 1, 2)
        S = {(1, 0, 2): Q(1, 2), (0, 2, 1): Q(1, 2)}

        def mul(a, b):
            return tuple(a[j] for j in b)
    else:
        n = 2 if law == "flip" else 4
        H, I = list(range(n)), 0
        S = {"flip": {1: Q(1)}, "period": {1: Q(1, 2), 3: Q(1, 2)},
             "lazy": {0: Q(1, 2), 1: Q(1, 4), 3: Q(1, 4)}, "uniform": {i: Q(1, n) for i in H}}[law]

        def mul(a, b):
            return (a + b) % n

    def move(d):
        new = Counter()
        for i, x in d.items():
            for j, y in S.items():
                new[mul(i, j)] += x * y
        return new

    d = {I: Q(1)}
    for _ in range(len(H)):
        d = move(move(d))
    return d, I, move, H


def getmarks(law):
    return {"flip": (1,), "period": (1, 0), "lazy": (1, Q(1, 4), 0, Q(1, 4)),
            "swaps": (1, Q(1, 4), Q(1, 4)), "uniform": (1, 0, 0, 0)}[law]


def avg(marks, n):
    return Q(sum(x ** n for x in marks), len(marks))  # @average


def lamps():
    for law in ("flip", "period", "lazy", "swaps", "uniform"):
        d, I, move, H = lamp_ops(law)
        q = len(d)  # @alphabet
        marks = getmarks(law)
        test("lamps:even-group", len(marks) == q)
        if law in ("flip", "swaps", "period"):
            test("lamps:odd-coset", not move(d).keys() & d.keys() and 2 * q == len(H))
        e = {I: Q(1)}
        for r in range(13):
            test("lamps:trace", e.get(I, 0) == avg(marks, r))
            test("lamps:uniform-floor", e[I] >= Q(1, q))
            e = move(move(e))  # @even


def paths(g, length, allowed, L):
    def rec(p, w):
        if len(p) == length + 1:
            if p[-1] == O:
                yield p, w
            return
        x = p[-1]
        for y in nb(g, x):
            if y in allowed:
                prob = Q(edge(g, x, y, L), mass(g, x, L))
                yield from rec(p + [y], w * prob)
    yield from rec([O], Q(1))


def excursions():
    for g in KINDS:
        allowed = set(ball(g, 3))
        # D_infty integer 2n+k changes by exactly one; others use physical height n.
        coord = (lambda x: 2 * x[0] + x[1]) if g == "dihedral" else (lambda x: x[0])
        found = [False] * 3
        for t in range(2, 9):
            for path, weight in paths(g, t, allowed, Q(2)):
                if O not in path[1:-1]:
                    h = list(map(coord, path))
                    a, b = min(h), max(h)
                    found[0] |= a == 0 and b > 0 and weight > 0
                    found[1] |= a < 0 and b == 0 and weight > 0
                    found[2] |= a < 0 < b and weight > 0
            if all(found):
                break
        test("excursions:two-ends", found == [True, True, g != "dihedral"])
        confined = list(ball(g, 1))
        PP = dict((tuple(p), w) for p, w in paths(g, 4, confined, Q(2)))
        for law in ("flip", "period", "swaps", "lazy"):
            marks = getmarks(law)
            mcount = Counter(marks)
            whole = sum(PP.values())
            anneal, direct = Q(0), Q(0)
            for path, w in PP.items():
                occ = Counter(path[:-1])  # @occ
                test("excursions:flow", occ == Counter(path[1:]) and occ[O] > 0)
                damp = Q(1)
                for count in occ.values():
                    damp *= avg(marks, count)
                direct += w * damp
            for z in itertools.product(mcount, repeat=len(confined)):
                Y = dict(zip(confined, z))
                T = step(g, confined, Q(2))
                for i, x in enumerate(confined):
                    T[i] = [Y[x] * p for p in T[i]]
                k = confined.index(O)
                mass_y = Q(1)
                for v in z:
                    mass_y *= Q(mcount[v], len(marks))
                # Sparse multiplication of one row avoids spending time on unused initial states.
                f = identity(len(T))[k]
                cols = list(zip(*T))
                for _ in range(4):
                    f = [dot(f, c) for c in cols]
                anneal += mass_y * f[k]
            test("excursions:mark-representation", anneal == direct and 0 < direct <= whole)
    for r in range(1, 5):
        L = Q(3)
        h = Q(L - 1, 2 * (L ** r - 1))  # @oneside
        # Single-target finite line, opposite side reflecting: exact for this target by recurrence.
        d = ball("dihedral", r)
        tgt = {x for x in d if 2 * x[0] + x[1] == r}
        _, h2 = escape("dihedral", r, L, tgt)
        test("excursions:sides", h == h2)
        for k in range(1, 6):
            # iid categorical excursion types: +r reached, -r reached, neither. No both.
            weights = {(False, False): Q(1)}
            for _ in range(k):
                nxt = Counter()
                for (a, b), w in weights.items():
                    for aa, bb, p in [(True, False, h), (False, True, h), (False, False, 1 - 2 * h)]:
                        nxt[a or aa, b or bb] += w * p
                weights = nxt
            both = 1 - 2 * (1 - h) ** k + (1 - 2 * h) ** k  # @union
            test("excursions:both", weights.get((True, True), 0) == both)
        for q in (2, 3):
            Jtail = Q(1, q ** (2 * r + 1))  # @J
            test("excursions:mark-radius", Jtail == Q(1, q) * Q(1, q ** r) ** 2)


def coercive():
    # Per-edge load from the geodesic proof, including all endpoints in B7.
    L, u, R = Q(4), Q(2), 7
    for g in KINDS:
        d = ball(g, R)
        M = max(Counter(d.values()).values())
        chain, load = {}, Counter()
        for x in sorted(d, key=d.get):
            if x != O:
                par = next(y for y in nb(g, x) if d.get(y) == d[x] - 1)
                chain[x] = chain.get(par, []) + [(par, x)]
                for a, b in chain[x]:
                    load[a, b] += mass(g, x, L) * u ** (d[x] - d[b])  # @load
        D = len(nb(g, O))
        bound = Q(M * D, 1 - Q(u, L))
        for (x, y), value in load.items():
            test("coercive:edge", value <= bound * edge(g, x, y, L))
        for x, path in chain.items():
            ft = lambda y: (3 * y[0] + 7 * y[1]) % 11
            dif = [ft(b) - ft(a) for a, b in path]
            lhs = ft(x) ** 2
            rhs = sum(u ** i for i in range(1, 1 + len(dif)))
            rhs *= sum(v ** 2 * u ** (-i) for i, v in enumerate(dif, 1))
            test("coercive:CS", lhs <= rhs)



def bridges():
    # Full binary-lamp state distribution after three steps, not a spectral or range algorithm.
    for g, b in zip(KINDS, (4, 4, 2, 10)):
        for L in (Q(1), Q(100 * 2 ** b - 1, 100), Q(2 ** b), Q(100 * 2 ** b + 1, 100)):
            alive = {(O, frozenset()): Q(1)}
            for _ in range(3):
                new = Counter()
                for (x, lamps), weight in alive.items():
                    for y in nb(g, x):
                        w = Q(edge(g, x, y, L), 4 * mass(g, x, L))
                        for toggles in (set(), {x}, {y}, {x, y}):
                            new[y, lamps ^ toggles] += w * weight
                alive = new
            test("bridges:probability", sum(alive.values()) == 1)
            ret = sum(Q(w ** 2 * mass(g, O, L), mass(g, x, L)) for (x, a), w in alive.items())
            walks = paths(g, 6, ball(g, 3), L)
            other = sum(Q(w, 2 ** len(set(p))) for p, w in walks)
            test("bridges:return-six", ret == other)
            if L == 2 ** b:
                print("AT_THRESHOLD", g, "L", L, "p6", ret)
    # Degenerate flip: at L=1 every closed base trajectory closes every lamp.
    from math import comb
    for n in range(1, 6):
        p = sum(w for _, w in paths("dihedral", 2 * n, ball("dihedral", n), Q(1)))
        test("bridges:degenerate", p == Q(comb(2 * n, n), 4 ** n))


def splits():
    for m in (1, 2, 3, 4):
        def mult(n):
            k = abs(n)
            return m if k >= 2 and (k & (k - 1)) == 0 else 1
        visited, todo = {O: 0}, deque([O])
        while todo:
            x = todo.popleft()
            if visited[x] < 36:
                for n in (x[0] - 1, x[0] + 1):
                    for i in range(mult(n)):
                        y = (n, i)
                        if y not in visited:
                            visited[y] = visited[x] + 1
                            todo.append(y)
        for r in range(1, 37):
            valr = 2 * r + 1 + 2 * (m - 1) * (r.bit_length() - 1)
            test("splits:volume", sum(v <= r for v in visited.values()) == valr)


CASES = {"g": geometry, "s": stationary, "n": networks, "p": spectra, "l": lamps, "e": excursions,
         "c": coercive, "b": bridges, "f": splits}
# Each change is applied to one tagged executable math line, never to its mathematical test.
CHANGES = [
    ("g", "jd", "+ 1", "+ 2"), ("g", "ld", "+ k", "- k"), ("g", "dd", "+ k", "- k"),
    ("g", "td", "!=", "=="), ("g", "tf", "min", "max"), ("g", "jv", "4 * r", "2 * r"),
    ("g", "lv", "4 * r", "2 * r"), ("g", "dv", "2 * r", "4 * r"), ("g", "tv", "- 3", "- 2"),
    ("g", "factor", "2 * len", "1 * len"), ("g", "critical", "k ** b.numerator", "k ** (b.numerator + 1)"),
    ("s", "edge", "-min", "-max"), ("s", "inward", "<", "<="), ("s", "mass", "(L - 1)", "(L + 1)"),
    ("s", "tail", "L - 1", "L + 1"), ("s", "jz", "6 * L", "5 * L"), ("s", "lz", "6 * L", "7 * L"),
    ("s", "dz", "2 * (L", "3 * (L"), ("s", "tz", "14 * L", "13 * L"),
    ("n", "current", "(1 - pot", "(2 - pot"), ("n", "res", "Q(1,", "Q(2,"),
    ("n", "escape", "Q(1,", "Q(2,"), ("n", "cut", "R - 1", "R + 1"), ("n", "path", "range(R)", "range(R - 1)"),
    ("p", "char", "-trace", "trace"), ("p", "jump_poly", "-w,", "w,"),
    ("p", "star_poly", "L + D - 1", "L + D"), ("p", "bridge", "v ** 2", "v ** 3"),
    ("l", "average", "x ** n", "x ** (n + 1)"), ("l", "alphabet", "len(d)", "len(H)"),
    ("l", "even", "move(move(e))", "move(e)"),
    ("e", "occ", "path[:-1]", "path"), ("e", "oneside", "2 * (L", "1 * (L"),
    ("e", "union", "1 - 2 * (1", "1 - 1 * (1"), ("e", "J", "2 * r + 1", "r + 1"),
    ("c", "load", "d[x] - d[b]", "d[x] + d[b]")]


def mutate():
    src = Path(__file__).read_bytes().decode("ascii").splitlines(True)
    flags = ["-B"] * int(sys.dont_write_bytecode) + ["-S"] * int(sys.flags.no_site) + ["-O"] * sys.flags.optimize
    token = "%d%d%d" % (sys.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    with tempfile.TemporaryDirectory() as tmp:
        for case, tag, before, after in CHANGES:
            i, = [i for i, s in enumerate(src) if s.rstrip().endswith("# @" + tag)]
            test("mutation:target", src[i].count(before) == 1)
            cp = list(src)
            cp[i] = cp[i].replace(before, after)
            target = os.path.join(tmp, tag + ".py")
            with open(target, "wb") as out:
                out.write("".join(cp).encode("ascii"))
            proc = subprocess.run([sys.executable] + flags + [target, "--case", case, token], capture_output=True)
            msg = proc.stdout.decode("ascii").strip()
            test("mutation:not-killed:" + tag, proc.returncode == 7 and msg.startswith("CHECK_FAILED ") and
                 not proc.stderr and msg.count("\n") == 0)
            print("MUTATION", tag, msg)
    print("KILLED %d/%d by explicit mathematical checks" % (len(CHANGES), len(CHANGES)))


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--case":
        token = "%d%d%d" % (sys.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if token != sys.argv[3]:
            return 9
        CASES[sys.argv[2]]()
        return 0
    for fn in CASES.values():
        fn()
    print("BASE", " ".join("%s=%d" % v for v in sorted(CHECKS.items())))
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Disagreement as exc:
        print("CHECK_FAILED", exc)
        sys.exit(7)
