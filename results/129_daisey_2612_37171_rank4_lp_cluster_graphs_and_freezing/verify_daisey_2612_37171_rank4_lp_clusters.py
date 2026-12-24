from collections import Counter, deque
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import gcd
from operator import truediv
import os
import pathlib
import subprocess
import sys
import tempfile

R = range(4)
O = (0, 0, 0, 0)


def ck(v, msg):
    if not v:
        raise ValueError(msg)


def fm(d):
    return tuple(sorted((e, c) for e, c in d.items() if c))


def mono(e, c=1):
    return ((e, c),)


ONE = mono(O)
VAR = tuple(mono(tuple(int(i == j) for j in R)) for i in R)


def add(p, q):
    d = dict(p)
    for e, c in q:
        d[e] = d.get(e, 0) + c
    return fm(d)


def times(p, k):
    return tuple((e, c * k) for e, c in p if c * k)


def mult(p, q):
    if p == ONE:
        return q
    if q == ONE:
        return p
    d = {}
    for (e, c), (f, b) in product(p, q):
        g = tuple(x + y for x, y in zip(e, f))
        d[g] = d.get(g, 0) + c * b
    return fm(d)


def power(p, n):
    ck(n >= 0, "negative polynomial power")
    if n == 1:
        return p
    r = ONE
    for unused in range(n):
        r = mult(r, p)
    return r


def shift(p, s):
    return tuple((tuple(x + y for x, y in zip(e, s)), c) for e, c in p)


def lo(p):
    return tuple(min(e[i] for e, c in p) for i in R)


def neg(s):
    return tuple(-x for x in s)


def pol(p):
    return shift(p, neg(lo(p)))


def ratio(a, b):
    if isinstance(a, int) and isinstance(b, int):
        q, r = divmod(a, b)
        if not r:
            return q
    return truediv(Fraction(a), Fraction(b))


def prim(p):
    nums = 0
    dens = 1
    for e, c in p:
        nums = gcd(nums, c.numerator)
        dens = divmod(dens * c.denominator, gcd(dens, c.denominator))[0]
    k = ratio(nums if p[-1][1] > 0 else -nums, dens)
    if k == 1:
        return p, 1
    return tuple((e, int(ratio(c, k))) for e, c in p), k


@lru_cache(None)
def quotient(a, b):
    if b == ONE:
        return a
    if a == b:
        return ONE
    pa, pb = lo(a), lo(b)
    a, b = pol(a), pol(b)
    s = tuple(x - y for x, y in zip(pa, pb))
    if any(max(e[j] for e, c in a) < max(e[j] for e, c in b) for j in R):
        return None
    d = {}
    g, c = b[-1]
    while a:
        f, k = a[-1]
        u = tuple(x - y for x, y in zip(f, g))
        if min(u) < 0:
            return None
        t = ratio(k, c)
        d[u] = t
        a = add(a, times(shift(b, u), -t))
    return shift(fm(d), s)


def drop(e, i):
    return tuple(0 if j == i else e[j] for j in R)


def layers(p, i):
    ds = {}
    for e, c in p:
        ds.setdefault(e[i], {})[drop(e, i)] = c
    return {k: fm(v) for k, v in ds.items()}


def symbols(p):
    return tuple(i for i in R if any(e[i] for e, c in p))


def project(e, ids):
    return tuple(e[i] if i in ids else 0 for i in R)


def exact(a, b):
    q = quotient(a, b)
    ck(q is not None and min(lo(q)) >= 0, "inexact ordinary division")
    return q


def trimmed(v):
    while v and not v[-1]:
        v.pop()
    return v


def modclear(a, b):
    common = set(symbols(a)) & set(symbols(b))
    for i in common:
        da = max(e[i] for e, c in a)
        db = max(e[i] for e, c in b)
        coprime = False
        for t in (2, 5, 13):
            def spec(p, degree):
                v = [0] * (degree + 1)
                for e, c in p:
                    coeff = (c.numerator * pow(c.denominator, -1, 101)) % 101
                    for j in R:
                        if i != j:
                            coeff = coeff * pow(t + 3 * j, e[j], 101) % 101
                    v[e[i]] = (v[e[i]] + coeff) % 101
                return trimmed(v)

            if any(c.denominator % 101 == 0 for e, c in a + b):
                continue
            x, y = spec(a, da), spec(b, db)
            if len(x) != da + 1 or len(y) != db + 1:
                continue
            while y:
                inv = pow(y[-1], -1, 101)
                while len(x) >= len(y):
                    k = len(x) - len(y)
                    z = x[-1] * inv
                    for j, u in enumerate(y):
                        x[k + j] = (x[k + j] - z * u) % 101
                    trimmed(x)
                x, y = y, x
            if len(x) == 1:
                coprime = True
                break
        if not coprime:
            return False
    return True


@lru_cache(None)
def pgcd(a, b):
    if not b:
        return prim(a)[0]
    if not a:
        return prim(b)[0]
    ids = symbols(a) + symbols(b)
    if not ids:
        return ONE
    if a == b:
        return prim(a)[0]
    if modclear(a, b):
        return ONE
    i = max(ids)

    def content(p):
        g = ()
        for v in layers(p, i).values():
            g = pgcd(g, v)
            if g == ONE:
                break
        return g

    ca, cb = content(a), content(b)
    cg = pgcd(ca, cb)
    a, b = exact(a, ca), exact(b, cb)
    while b:
        t = layers(b, i)
        n = max(t)
        while a and max(layers(a, i)) >= n:
            u = layers(a, i)
            m = max(u)
            e = tuple(m - n if j == i else 0 for j in R)
            a = add(mult(t[n], a), times(shift(mult(u[m], b), e), -1))
            if a:
                a = prim(exact(a, content(a)))[0]
        a, b = b, a
    return prim(mult(cg, exact(a, content(a))))[0]


@lru_cache(None)
def factors(p):
    p = prim(pol(p))[0]
    ids = symbols(p)
    if not ids:
        return ()
    if any(max(e[i] for e, c in p) > 1 for i in ids):
        for i in ids:
            d = layers(p, i)
            if set(d) == {0, 1}:
                g = pgcd(d[0], d[1])
                if g == ONE:
                    return (p,)
                return factors(g) + factors(exact(p, g))
        if len(ids) == 1:
            i = ids[0]
            d = {k: v[0][1] for k, v in layers(p, i).items()}
            n = max(d)
            for a in range(1, abs(d[0]) + 1):
                if d[0] % a:
                    continue
                for b in range(1, abs(d[n]) + 1):
                    if d[n] % b or gcd(a, b) != 1:
                        continue
                    for c in (a, -a):
                        if not sum(v * pow(c, k) * pow(b, n - k) for k, v in d.items()):
                            g = add(mono(O, -c), times(VAR[i], b))
                            return factors(g) + factors(exact(p, g))
            if n <= 3:
                return (p,)
        raise ValueError("no irreducibility certificate: " + repr(p))
    for m in range(1, len(ids)):
        for a in combinations(ids, m):
            if ids[0] not in a:
                continue
            av = {}
            bv = {}
            h = p[0][0]
            for e, c in p:
                u, v = project(e, a), project(e, set(ids) - set(a))
                if v == project(h, set(ids) - set(a)):
                    av[u] = c
                if u == project(h, a):
                    bv[v] = c
            l, r = fm(av), fm(bv)
            if mult(l, r) == times(p, p[0][1]):
                return factors(l) + factors(r)
    return (p,)


def val(b, f):
    n = 0
    while True:
        t = quotient(b, f)
        if t is None:
            return n
        b = t
        n += 1


def hat(fs, i):
    e = []
    for j in R:
        if i == j:
            e.append(0)
        else:
            e.append(-min(k + val(b, fs[j]) for k, b in layers(fs[i], j).items()))
    return shift(fs[i], tuple(e))


def evaluate(p, xs):
    l = tuple(min(0, k) for k in lo(p))
    a = ()
    for e, c in p:
        t = mono(O, c)
        for k, b, f in zip(e, l, xs):
            t = mult(t, power(f, k - b))
        a = add(a, t)
    b = ONE
    for f, k in zip(xs, l):
        b = mult(b, power(f, -k))
    q = quotient(a, b)
    ck(q is not None, "Laurent failure")
    return q


def canon(xs, fs):
    perm = sorted(R, key=xs.__getitem__)
    return (tuple(xs[i] for i in perm),
            tuple(tuple(sorted((tuple(e[j] for j in perm), v) for e, v in fs[i])) for i in perm))


def mutate(xs, fs, i):
    h = hat(fs, i)
    new, k = prim(evaluate(shift(h, neg(VAR[i][0][0])), xs))
    yy, gg = list(xs), list(fs)
    yy[i] = new
    for j in R:
        if j == i or i not in symbols(fs[j]):
            continue
        ck(min(e[j] for e, c in h) == 0, "zero specialisation")
        z = tuple((e, c) for e, c in h if not e[j])
        p = ()
        for a, b in layers(fs[j], i).items():
            q = times(mult(b, power(z, a)), ratio(1, pow(k, a)) if k != 1 else 1)
            s = tuple(-a if t == i else 0 for t in R)
            p = add(p, shift(q, s))
        while True:
            g = pgcd(pol(p), pol(z))
            if g == ONE:
                break
            p = quotient(p, g)
        gg[j] = prim(pol(p))[0]
    return canon(yy, gg)


def init(kind, cs):
    fs = []
    for i in R:
        if kind == "cycle":
            ids = [(i + 1) % 4]
        elif kind == "mixed":
            ids = [3 if i < 3 else 2]
        else:
            ids = [j for j in R if j != i]
        f = mono(O, cs[i])
        for j in ids:
            f = add(f, VAR[j])
        fs.append(f)
    return canon(VAR, fs)


def conn(vertices, edges):
    seen = {next(iter(vertices))}
    todo = list(seen)
    while todo:
        i = todo.pop()
        for j in edges[i]:
            if j in vertices and j not in seen:
                seen.add(j)
                todo.append(j)
    return seen == vertices


def wake(xs, fs, i):
    movable = [j for j in R if j != i]
    constants = [j for j in movable if set(symbols(fs[j])) <= {i}]
    if len(constants) == 3 and len(set(fs[j] for j in constants)) == 1:
        return "U001"
    if len(constants) == 3 and len(set(fs[j] for j in constants)) == 2:
        return "U002"
    if len(constants) == 1:
        a, b = [j for j in movable if j not in constants]
        if (len({drop(e, i) for e, c in fs[a]}) == len({drop(e, i) for e, c in fs[b]}) == 2
                and (a not in symbols(fs[b]) or b not in symbols(fs[a]))):
            return "U002" if fs[a] == fs[b] else "U003"
    return None


def graph(kind, cs):
    x0, f0 = init(kind, cs)
    seeds = {x0: f0}
    todo = deque([x0])
    edges = {}
    kinds = {}
    while todo:
        x = todo.popleft()
        f = seeds[x]
        ck(len(set(x)) == 4, "collapsed cluster")
        edges[x] = []
        for i in R:
            ck(i not in symbols(f[i]) and lo(f[i]) == O and factors(f[i]) == (f[i],), "LP1 or LP2")
            w = wake(x, f, i)
            if w:
                kinds.setdefault(x[i], set()).add(w)
            y, g = mutate(x, f, i)
            if y in seeds:
                ck(seeds[y] == g, "cluster rigidity")
            else:
                seeds[y] = g
                todo.append(y)
            edges[x].append(y)
        ck(len(seeds) < 100, "not closed in range")
    clusters = list(seeds)
    num = {x: i for i, x in enumerate(clusters)}
    adj = [tuple(num[y] for y in edges[x]) for x in clusters]
    incidence = {}
    for i, x in enumerate(clusters):
        for k in (1, 2, 3):
            for sub in combinations(x, k):
                incidence.setdefault(sub, set()).add(i)
        for j, y in enumerate(edges[x]):
            fresh = list(set(y) - set(x))
            ck(len(fresh) == 1 and edges[y][y.index(fresh[0])] == x, "edge involution")
    dist = Counter()
    for sub, s in incidence.items():
        ck(conn(s, adj), "disconnected variable fibre")
        degrees = [sum(j in s for j in adj[i]) for i in s]
        ck(set(degrees) == {4 - len(sub)}, "residue degree")
        if len(sub) == 2:
            dist[len(s)] += 1
    counts = tuple(sum(len(sub) == k for sub in incidence) for k in (3, 2, 1))
    wakes = Counter()
    for x, w in kinds.items():
        ck(len(w) == 1, "ambiguous frozen type")
        kind0 = next(iter(w))
        s = incidence[(x,)]
        ck(len(s) == {"U001": 4, "U002": 6, "U003": 8}[kind0], "frozen link size")
        wakes[kind0] += 1
    return ((len(clusters),) + counts, tuple(dist[k] for k in (3, 4, 5, 6, 8)), tuple(sorted(wakes.items())), adj, clusters)


def graphiso(g, h):
    a, cl1 = g[-2:]
    b, cl2 = h[-2:]
    x0, f = init("complete", (2, 3, 5, 7))
    y0, f = init("complete", (1, 2, 3, 4))
    ident = dict(zip(VAR, VAR))
    todo = deque([(cl1.index(x0), cl2.index(y0))])
    mapped = {}
    while todo:
        u, v = todo.popleft()
        if u in mapped:
            ck(mapped[u] == v, "cluster mapping")
            continue
        mapped[u] = v
        for i, x in enumerate(cl1[u]):
            j = cl2[v].index(ident[x])
            p, q = a[u][i], b[v][j]
            nx = next(iter(set(cl1[p]) - set(cl1[u])))
            ny = next(iter(set(cl2[q]) - set(cl2[v])))
            if nx in ident:
                ck(ident[nx] == ny, "variable mapping")
            ident[nx] = ny
            todo.append((p, q))
    ck(len(set(ident.values())) == len(ident) == 19 and len(set(mapped.values())) == len(mapped) == 65,
       "isomorphism")


def lp():
    cases = [
        ("cycle", (1, 1, 1, 1), (19, 38, 28, 9), (4, 18, 6, 0, 0)),
        ("complete", (1, 1, 1, 1), (17, 34, 26, 9), (16, 0, 6, 4, 0)),
        ("mixed", (1, 1, 2, 1), (15, 30, 23, 8), (5, 15, 3, 0, 0)),
        ("complete", (2, 3, 5, 7), (65, 130, 84, 19), None),
        ("complete", (1, 2, 3, 4), (65, 130, 84, 19), None),
    ]
    last = []
    sizes = []
    for kind, c, f, dist in cases:
        r = graph(kind, c)
        sizes.append(r[0][0])
        ck(r[0] == f and (dist is None or dist == r[1]), "f-vector or ridges")
        expected = {"cycle": (("U001", 1), ("U003", 4)), "mixed": (("U002", 5),)}
        if kind in expected:
            ck(r[2] == expected[kind], "frozen types")
        elif dist is not None:
            ck(r[2] == (("U001", 4),), "complete frozen types")
        if kind == "mixed":
            a = r[-2]
            layers0 = ((0, 3, 4), (1, 6, 7), (5, 11, 12), (8, 13, 14), (2, 9, 10))
            for i, row in enumerate(layers0):
                for j, v in enumerate(row):
                    nbr = {row[(j + 1) % 3], row[(j - 1) % 3], layers0[(i + 1) % 5][j], layers0[(i - 1) % 5][j]}
                    ck(set(a[v]) == nbr, "product graph")
        if dist is None:
            last.append(r)
    graphiso(*last)
    return sizes


NEGATIVE = (
    ("tuple(int(i == j) for j in R)", "tuple(int(i != j) for j in R)"),
    ("if c))", "if c > 0))"),
    ("d.get(e, 0) + c", "d.get(e, 0) - c"),
    ("(e, c * k) for e, c in p", "(e, c + k) for e, c in p"),
    ("d.get(g, 0) + c * b", "d.get(g, 0) + c + b"),
    ("for unused in range(n):", "for unused in range(n - 1):"),
    ("tuple(-x for x in s)", "tuple(x for x in s)"),
    ("min(e[i] for e, c in p)", "max(e[i] for e, c in p)"),
    ("shift(p, neg(lo(p)))", "shift(p, lo(p))"),
    ("q, r = divmod(a, b)", "q, r = divmod(b, a)"),
    ("nums = gcd(nums, c.numerator)", "nums = 1"),
    ("if p[-1][1] > 0 else -nums", "if p[-1][1] < 0 else -nums"),
    ("s = tuple(x - y for x, y in zip(pa, pb))", "s = tuple(y - x for x, y in zip(pa, pb))"),
    ("if min(u) < 0:", "if min(u) <= 0:"),
    ("0 if j == i else e[j]", "0 if j != i else e[j]"),
    ("ds.setdefault(e[i], {})", "ds.setdefault(0, {})"),
    ("if any(e[i] for e, c in p)", "if all(e[i] for e, c in p)"),
    ("if i in ids else 0", "if i not in ids else 0"),
    ("return factors(l) + factors(r)", "return (p,)"),
    ("if modclear(a, b):", "if a != b:"),
    ("return n" + chr(10) + "        b = t", "return n + 1" + chr(10) + "        b = t"),
    ("k + val(b, fs[j])", "k + 0 * val(b, fs[j])"),
    ("l = tuple(min(0, k) for k in lo(p))", "l = tuple(max(0, k) for k in lo(p))"),
    ('if kind == "cycle":', 'if kind == "never":'),
    ("3 if i < 3 else 2", "2 if i < 3 else 3"),
    ("range(1, len(ids))", "range(1, 1)"),
    ("set(symbols(fs[j])) <= {i}", "set(symbols(fs[j])) == set()"),
    ("len(constants) == 3 and len(set(fs[j] for j in constants)) == 2",
     "len(constants) == 3 and len(set(fs[j] for j in constants)) == 8"),
    ("if j in vertices and j not in seen:", "if j not in vertices and j not in seen:"),
)


def probe():
    a, b, c, d = VAR
    v = mono((1, 0, 0, 0))
    ck(a == v, "var")
    ck(fm({O: -1, (1, 0, 0, 0): 0}) == ((O, -1),), "signed")
    p = add(ONE, a)
    q = add(ONE, b)
    ck(dict(add(a, a)) == {(1, 0, 0, 0): 2} and times(a, 3) == mono((1, 0, 0, 0), 3), "linear")
    pq = mult(p, q)
    ck(len(pq) == 4 and all(t == 1 for e, t in pq), "product")
    ck(dict(power(p, 2)) == {O: 1, (1, 0, 0, 0): 2, (2, 0, 0, 0): 1}, "power")
    h = shift(p, (1, 0, 0, 0))
    ck(lo(h) == (1, 0, 0, 0) and neg((1, 0, 0, 0)) == (-1, 0, 0, 0) and pol(h) == p, "shift")
    ck(ratio(6, 2) == 3 and ratio(2, 6) == Fraction(1, 3) and prim(times(p, -6)) == (p, -6), "coefficient")
    ck(quotient(mult(h, q), p) == shift(q, (1, 0, 0, 0)), "quotient")
    ck(drop((1, 2, 3, 4), 2) == (1, 2, 0, 4) and layers(p, 0) == {0: ONE, 1: ONE}, "layer")
    ck(symbols(pq) == (0, 1) and project((1, 2, 3, 4), (0, 2)) == (1, 0, 3, 0), "support")
    ck(set(factors(pq)) == {p, q} and pgcd(mult(p, p), pq) == p, "factors")
    ck(val(mult(p, p), p) == 2, "multiplicity")
    q0 = add(ONE, c)
    ck(hat((q0, q0, add(a, d), add(b, c)), 0) == shift(q0, (0, -1, 0, 0)), "hat")
    ck(evaluate(shift(p, (0, -1, 0, 0)), (a, b, c, d)) == shift(p, (0, -1, 0, 0)), "ambient")
    cc = init("cycle", (1, 1, 1, 1))
    ck(cc == canon(VAR, (q, add(ONE, c), add(ONE, d), p)), "cycle init")
    mx = init("mixed", (1, 1, 2, 1))
    ck(mx == canon(VAR, (add(ONE, d), add(ONE, d), add(mono(O, 2), d), add(ONE, c))), "mixed init")
    ck(wake(*mx, mx[0].index(d)) == "U002", "freeze")
    ck(conn({0, 1}, [(1,), (0,)]), "connected")


def controls():
    me = pathlib.Path(__file__).read_bytes()
    ck(all(n < 128 and n not in (47, 92) for n in me), "byte profile")
    src = me.decode("ascii")
    cut = chr(10) + "NEGATIVE ="
    pre, sep, post = src.partition(cut)
    ck(sep, "mutation section")
    probe()
    with tempfile.TemporaryDirectory() as td:
        for k, (old, new) in enumerate(NEGATIVE):
            ck(pre.count(old) == 1, "mutation site " + str(k))
            p = pathlib.Path(td).joinpath("m" + str(k) + ".py")
            p.write_bytes((pre.replace(old, new) + sep + post).encode("ascii"))
            cli = [sys.executable, "-B", "-S"]
            if not __debug__:
                cli.append("-O")
            cli.extend([str(p), "probe"])
            r = subprocess.run(cli, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                               env=dict(os.environ, PYTHONUTF8="0"), timeout=15)
            ck(r.returncode == 17 and r.stdout == b"" and r.stderr == b"SEMANTIC" + bytes([10]),
               "survival " + str(k) + " " + str(r.returncode))
    return len(NEGATIVE)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if sys.argv[1:] == ["probe"]:
        try:
            probe()
        except (ValueError, ZeroDivisionError, IndexError, KeyError, TypeError):
            print("SEMANTIC", file=sys.stderr)
            sys.exit(17)
        return
    killed = controls()
    sizes = lp()
    print("PASS: DAISEY_2612_37171 SIZES=" + str(sizes) +
          " MIXED_C3xC5_OK ISO_65_OK MUTATIONS=" + str(killed) + "_KILLED")


if __name__ == "__main__":
    main()
