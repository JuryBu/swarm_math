"""Exact low-degree join-meet census; optional modes are described in the report."""
import ast
import hashlib
from functools import lru_cache
import itertools as it
import math
import os
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict, deque
from fractions import Fraction
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(p, label):
    if not p:
        raise ValueError(label)


def bits(m):
    return (i for i in range(m.bit_length()) if (m >> i) & 1)


def pop(m):
    return bin(m).count("1")


def forms(d):
    n = len(d)
    groups = defaultdict(list)
    ups = [sum(1 << j for j, h in enumerate(d) if (h >> i) & 1) for i in range(n)]
    for i in range(n):
        groups[pop(d[i]), pop(ups[i])].append(i)
    orders = []
    for k in sorted(groups):
        g = groups[k]
        if all(d[i] == d[g[0]] and ups[i] == ups[g[0]] for i in g):
            orders.append([tuple(g)])
        else:
            orders.append(it.permutations(g))
    best = None
    for c in it.product(*orders):
        p = sum(c, ())
        inv = {old: 1 << new for new, old in enumerate(p)}
        h = tuple(sum(inv[i] for i in bits(d[j])) for j in p)
        if best is None or h < best:
            best = h
    return best


def posets(prev):
    ans = set()
    for d in prev:
        n = len(d)
        for m in range(1 << n):
            if all(d[i] & m == d[i] for i in bits(m)):
                ans.add(forms(d + (m,)))
    return sorted(ans)


def lattice(d):
    n = len(d) + 2
    D = [1] + [1 | (s << 1) | (1 << (i + 1)) for i, s in enumerate(d)] + [(1 << n) - 1]
    U = [sum(1 << j for j in range(n) if (D[j] >> i) & 1) for i in range(n)]
    dd, uu = dict(zip(D, range(n))), dict(zip(U, range(n)))
    meet, join, g = {}, {}, []
    for a in range(n):
        for b in range(a, n):
            lo, hi = dd.get(D[a] & D[b]), uu.get(U[a] & U[b])
            if lo is None or hi is None:
                return None
            meet[a, b] = meet[b, a] = lo
            join[a, b] = join[b, a] = hi
            if a != lo and b != lo:
                g.append((a, b, lo, hi))
    pts = []
    for i, (a, z, lo, hi) in enumerate(g):
        for j in range(i):
            b, w, l, h = g[j]
            if (l, h) != (lo, hi):
                continue
            common = {a, z} & {b, w}
            if common:
                x, y = sorted(({a, z} | {b, w}) - common)
                if meet[x, y] in (x, y):
                    pts.append((i, j))
    modular = all(join[x, meet[y, z]] == meet[join[x, y], z] for x in range(n)
                  for z in range(n) if meet[x, z] == x for y in range(n))
    need(modular == (not pts), "modular law vs pentagons")
    return n, g, pts


def V(i):
    return 1 << (5 * i)


def pair(q):
    a, b, c, d = q
    return V(a) + V(b), V(c) + V(d)


def graph(g, factors, paths):
    boss, adj, cycles = {}, defaultdict(list), []
    count = 0

    def root(k):
        boss.setdefault(k, k)
        while k != boss[k]:
            boss[k] = boss[boss[k]]
            k = boss[k]
        return k

    for i, qq in enumerate(g):
        fst, snd = pair(qq)
        for t in factors:
            a, b = fst + t, snd + t
            ra, rb = root(a), root(b)
            if ra == rb:
                count += 1
                if paths:
                    pred, queue = {b: None}, deque([b])
                    while a not in pred:
                        k = queue.popleft()
                        for h, edge, sign in adj[k]:
                            if h not in pred:
                                pred[h] = k, edge, sign
                                queue.append(h)
                    row = {(i, t): 1}
                    k = a
                    while k != b:
                        k, edge, sign = pred[k]
                        row[edge] = sign
                    cycles.append(row)
            else:
                boss[ra] = rb
                if paths:
                    adj[a].append((b, (i, t), 1))
                    adj[b].append((a, (i, t), -1))
    return count, cycles


def eliminate(row, piv, save=False, prime=0):
    row = row.copy()
    while row:
        k = min(row)
        if k not in piv:
            if save:
                piv[k] = row
            return True
        s, t = piv[k][k], row[k]
        r = {i: v * s for i, v in row.items()}
        for i, v in piv[k].items():
            r[i] = r.get(i, 0) - t * v
        if prime:
            row = {i: v % prime for i, v in r.items() if v % prime}
        else:
            scale = math.gcd(*r.values()) or 1
            row = {i: v // scale for i, v in r.items() if v}
    return False


def betti(n, g, pts, prime=0):
    variables = [V(i) for i in range(n)]
    quadr = [a + b for a, b in it.combinations_with_replacement(variables, 2)]
    b3, cycles = graph(g, variables, True)
    z4 = graph(g, quadr, False)[0]
    piv = {}
    for row in cycles:
        for x in variables:
            eliminate({(i, m + x): v for (i, m), v in row.items()}, piv, True, prime)
    b4 = z4 - len(piv)
    surviving = 0
    for i, j in pts:
        a, b = pair(g[j])
        c, d = pair(g[i])
        row = {(i, a): 1, (i, b): -1, (j, c): -1, (j, d): 1}
        surviving += eliminate(row, piv, False, prime)
    return b3, b4, surviving


def scan(limit, listing=False):
    prev = [()]
    for k in range(1, limit - 1):
        prev = posets(prev)
        if k < 3:
            continue
        spec = Counter()
        alive = Counter()
        num = 0
        for d in prev:
            l = lattice(d)
            if l is None:
                continue
            num += 1
            if not l[2]:
                continue
            b3, b4, survive = betti(*l)
            spec[b3, b4] += 1
            alive[bool(survive), survive == len(l[2])] += 1
            if listing:
                print("ROW", k + 2, ",".join(map(str, d)), len(l[1]), b3, b4, survive, len(l[2]))
        print("CENSUS", k + 2, len(prev), num, sum(spec.values()), min(b for a, b in spec),
              max(b for a, b in spec), sum(b * v for (a, b), v in spec.items()), sorted(alive.items()), flush=True)


def bridge(n, g):
    X = [V(i) for i in range(n)]
    C = graph(g, X, True)[1]
    live = set().union(*(r.keys() for r in C))
    labels = defaultdict(set)
    for i, (a, b, c, d) in enumerate(g):
        labels[a, b].add(i)
        labels[c, d].add(i)
    best = (0, 0, 0)
    for (a, b), support in labels.items():
        P = {i for i in range(len(g)) if (i, X[a]) not in live and (i, X[b]) not in live}
        lower = len(P) - int(support <= P)
        if lower > best[0]:
            best = lower, a, b
    return best


def projection(n, g):
    X = [V(i) for i in range(n)]
    cycles = graph(g, X, True)[1]
    best = (0, 0, 0)
    for k, (a, b, c, d) in enumerate(g):
        piv = {}
        for v in (X[a], X[b]):
            for row in cycles:
                r = {i: y for (i, w), y in row.items() if w == v}
                need(k not in r, "repeated incomparable vertex leaf")
                eliminate(r, piv, True)
        lower = len(g) - 1 - len(piv)
        if lower > best[0]:
            best = lower, a, b
    return best


def unitrank(rr):
    # A unit pivot is an invertible elementary integral elimination, over every field.
    A = [r.copy() for r in rr if r]
    rank = 0
    while A:
        A.sort(key=len, reverse=True)
        found = None
        for j in reversed(range(len(A))):
            for k, v in A[j].items():
                if abs(v) == 1:
                    found = j, k
                    break
            if found is not None:
                break
        need(found is not None, "unit-only rank did not close")
        j, k = found
        p = A.pop(j)
        for r in A:
            if k in r:
                s = r[k] * p[k]
                for i, y in p.items():
                    t = r.get(i, 0) - s * y
                    if t:
                        r[i] = t
                    elif i in r:
                        del r[i]
        A = [r for r in A if r]
        rank += 1
    return rank


def polygon(k):
    return (0,) * k + tuple((1 << i) | (1 << ((i + 1) % k)) for i in range(k))


def independent(n, g, cap):
    # Monomials packed as integers, but only binary elimination; integer cycles are universal bases.
    X = [V(i) for i in range(n)]
    previous = []
    answer = []
    for deg in range(3, cap + 1):
        mons = tuple(sum(t) for t in it.combinations_with_replacement(X, deg - 2))
        number = {m: i for i, m in enumerate(mons)}
        z, cycles = graph(g, mons, deg < cap)
        piv = {}
        for C in previous:
            for x in X:
                r = sum(1 << (i * len(mons) + number[t + x]) for i, t in C)
                while r:
                    h = r.bit_length() - 1
                    if h not in piv:
                        piv[h] = r
                        break
                    r ^= piv[h]
        answer.append((deg, z, len(piv), z - len(piv)))
        previous = cycles
    return answer


def full(n, g, audit=False):
    # All input polynomials are homogeneous. Smaller packed integer wins in grevlex.
    guard = 16 * sum(V(i) for i in range(n))

    @lru_cache(None)
    def degree(m):
        return sum((m >> (5 * i)) & 31 for i in range(n))

    def div(m, h):
        return (m + guard - h) & guard == guard

    @lru_cache(None)
    def lcm(a, b):
        return sum(max((a >> (i * 5)) & 31, (b >> (i * 5)) & 31) * V(i) for i in range(n))

    B = [tuple(sorted(pair(q))) for q in g]

    def nf(m):
        while True:
            for h, t in B:
                if div(m, h):
                    m += t - h
                    break
            else:
                return m

    i = 0
    while i < len(B):
        a, b = B[i]
        for c, e in B[:i]:
            u = lcm(a, c)
            need(degree(u) <= 15, "packed exponent range")
            if u == a + c:
                continue
            x, y = nf(u - a + b), nf(u - c + e)
            if x != y:
                B.append(tuple(sorted((x, y))))
        i += 1
    small = []
    for i, (a, b) in enumerate(B):
        if not any(a != h and div(a, h) for h, t in B) and a not in [h for h, t in small]:
            small.append((a, nf(b)))
    B = sorted(small, key=lambda t: (degree(t[0]), t[0]))
    heads = [(0, a) for a, b in B]
    B1 = [{(0, a): 1, (0, b): -1} for a, b in B]

    def update(out, term, cnt):
        z = out.get(term, 0) + cnt
        if z:
            out[term] = z
        elif term in out:
            del out[term]

    def syz(columns, lt, weights, order, need_vectors):
        groups = defaultdict(list)
        for j, (p, t) in enumerate(lt):
            groups[p].append(j)
        out, heads2, const, weights2 = [], [], [], []
        for p, js in groups.items():
            for pos, j in enumerate(js):
                h = lt[j][1]
                cand = {}
                for k in js[:pos]:
                    u = lcm(h, lt[k][1])
                    need(degree(u) + weights[p] <= 15, "critical degree range")
                    cand.setdefault(u - h, k)
                mins = []
                for t in sorted(cand, key=lambda m: (degree(m), m)):
                    if not any(div(t, s) for s in mins):
                        mins.append(t)
                for t in mins:
                    k = cand[t]
                    v = h + t - lt[k][1]
                    row, image = {(j, t): 1, (k, v): -1}, {}
                    for f, shift, sign in ((j, t, 1), (k, v, -1)):
                        for (p0, m), y in columns[f].items():
                            update(image, (p0, m + shift), sign * y)
                    while image:
                        p0, m = max(image, key=order)
                        y = image[p0, m]
                        for l in groups[p0]:
                            z = lt[l][1]
                            if div(m, z):
                                w = m - z
                                update(row, (l, w), -y)
                                for (p1, g1), c in columns[l].items():
                                    update(image, (p1, w + g1), -y * c)
                                break
                        else:
                            raise ValueError("nonzero Schreyer remainder")
                    const.append({idx: c for (idx, m), c in row.items() if not m})
                    weights2.append(weights[p] + degree(h + t))
                    heads2.append((j, t))
                    if need_vectors:
                        out.append(row)
        return out, heads2, const, weights2

    def ord0(key):
        return -key[1]

    def ord1(key):
        j, m = key
        return -(m + heads[j][1]), j

    B2, H2, C2, W2 = syz(B1, heads, [0], ord0, True)
    W1 = [degree(a) for a, b in B]
    _, _, C3, W3 = syz(B2, H2, W1, ord1, False)
    ranks2, ranks3 = defaultdict(dict), defaultdict(dict)
    for rows, shifts, piv in ((C2, W2, ranks2), (C3, W3, ranks3)):
        for r, deg in zip(rows, shifts):
            eliminate(r, piv[deg], True)
    if audit:
        trace = []
        for j in sorted(set(W1 + W2 + W3)):
            r = unitrank([a for a, t in zip(C2, W2) if t == j])
            s = unitrank([a for a, t in zip(C3, W3) if t == j])
            need(r == len(ranks2[j]) and s == len(ranks3[j]), "field-independent ranks")
            trace.append((j, W1.count(j), W2.count(j), W3.count(j), r, s, W2.count(j) - r - s))
        return trace
    return {k: v for k, c in sorted(Counter(W2).items())
            if (v := c - len(ranks2[k]) - len(ranks3[k]))}


TRACE = [(2, 35, 0, 0, 0, 0, 0), (3, 11, 160, 0, 11, 0, 149), (4, 0, 96, 356, 0, 96, 0),
         (5, 0, 40, 397, 0, 40, 0), (6, 0, 0, 200, 0, 0, 0), (7, 0, 0, 6, 0, 0, 0)]
DEGREES = [(3, 149, 0, 149), (4, 1528, 1528, 0), (5, 8625, 8625, 0)]
CASES = [
    ((0, 0, 2), 2, 1, (0, 1, 1), {4: 1}),
    ((0, 0, 0), 3, 0, (0, 3, 0), {4: 3}),
    ((0, 0, 0, 3, 5, 6), 9, 0, (16, 0, 0), {3: 16}),
    ((0, 0, 0, 2, 5, 14), 9, 7, (12, 7, 6), {3: 12, 4: 7}),
    ((0, 0, 0, 4, 7, 23, 23), 9, 2, (7, 24, 2), {3: 7, 4: 24, 5: 1}),
    ((0, 1, 0, 7, 0, 17, 51, 20), 16, 4, (40, 5, 4), {3: 40, 4: 5}),
]


def signature():
    need(forms((0, 0, 2, 1)) == (0, 0, 1, 2), "canonical tie order")
    p = [()]
    for c in (1, 2, 5, 16):
        p = posets(p)
        need(len(p) == c, "poset census")
    need(sum(lattice(d) is not None for d in p) == 15, "lattice census")
    for d, size, pent, lo, table in CASES:
        n, g, P = lattice(d)
        need(len(g) == size and len(P) == pent, "generators and pentagons")
        need(betti(n, g, P) == lo, "matrix degrees")
        need(full(n, g) == table, "all degrees")
    for prime in (2, 3, 5):
        p = {}
        for r in ({0: 1, 1: 1}, {0: 1, 1: 1 + prime}):
            eliminate(r, p, True, prime)
        need(len(p) == 1, "finite field pivot")
    p = {}
    for r in ({0: 1, 1: 1}, {0: 1, 1: 4}):
        eliminate(r, p, True)
    need(len(p) == 2, "rational pivot")
    test = (0, 0, 0, 0, 6, 10, 12)
    n, g, P = lattice(test)
    need(bridge(n, g)[0] == 0 and projection(n, g)[0] == 1, "limits of one coordinate")
    n, g, P = lattice(polygon(5))
    need((n, len(g), len(P)) == (12, 35, 40), "polygon incidence")
    need((1, 4, 0, 11) in g and (4, 6, 0, 11) in g, "named pentagon witness")
    need(full(n, g, True) == TRACE, "universal Schreyer table")
    need(independent(n, g, 3) == DEGREES[:1], "binary base case")
    n0, g0, _ = lattice((0, 0, 2))
    need(independent(n0, g0, 4) == [(3, 0, 0, 0), (4, 1, 0, 1)], "binary quartic")
    print("SMALL_OK,UNIT_RANK_OK,PENTAGON_35_149")


def main(args):
    if args == ["--unit"]:
        signature()
        return
    if args == ["--mutate"]:
        mutations()
        return
    if args and args[0] == "--census":
        scan(int(args[1]), "--rows" in args)
        return
    if args and args[0] == "--tables":
        prev = [()]
        for k in range(1, int(args[1]) - 1):
            prev = posets(prev)
            if k < 3:
                continue
            for d in prev:
                L = lattice(d)
                if L is not None and L[2]:
                    T = full(*L[:2])
                    print(k + 2, ":".join(map(str, d)), *(T.get(j, 0) for j in (3, 4, 5)),
                          ";".join("%d:%d" % a for a in sorted(T.items())), sep=",")
        return
    need(not args, "unknown option")
    signature()
    n, g, p = lattice(polygon(5))
    need(independent(n, g, 5) == DEGREES, "independent cycle ranks")
    print("d,F1,F2,F3,rank_d2,rank_d3,beta2_quotient")
    for r in TRACE:
        print(*r, sep=",")
    print("d,kernel,lower,betti_mod_2")
    for r in DEGREES:
        print(*r, sep=",")
    print("ALL_FIELDS: 0 <- I <- S(-2)^35 <- S(-3)^149 (presentation).")


MUT = [
    ("return bin(m).count(\"1\")",
     "return bin(m).count(\"0\")"),
    ("if best is None or h < best:",
     "if best is None:"),
    ("for m in range(1 << n):",
     "for m in range(1, 1 << n):"),
    ("if all(d[i] & m == d[i] for i in bits(m)):",
     "if not any(d[i] & m == d[i] for i in bits(m)):"),
    ("n = len(d) + 2",
     "n = len(d) + 3"),
    ("if a != lo and b != lo:",
     "if a == lo or b == lo:"),
    ("g.append((a, b, lo, hi))",
     "g.append((a, b, lo, lo))"),
    ("if (l, h) != (lo, hi):",
     "if (l, h) == (lo, hi):"),
    ("if meet[x, y] in (x, y):",
     "if meet[x, y] not in (x, y):"),
    ("pts.append((i, j))",
     "pts.extend(((i, j), (i, j)))"),
    ("return V(a) + V(b), V(c) + V(d)",
     "return V(a) + V(c), V(b) + V(d)"),
    ("a, b = fst + t, snd + t",
     "a, b = fst + t, snd"),
    ("count += 1",
     "count += 2"),
    ("row = {(i, t): 1}",
     "row = {(i, t): -1}"),
    ("row[edge] = sign",
     "row[edge] = -sign"),
    ("adj[a].append((b, (i, t), 1))",
     "adj[a].append((b, (i, t), -1))"),
    ("adj[b].append((a, (i, t), -1))",
     "adj[b].append((a, (i, t), 1))"),
    ("return count, cycles",
     "return len(cycles), cycles"),
    ("piv[k] = row",
     "piv[k] = {k: row[k]}"),
    ("row = {i: v % prime for i, v in r.items() if v % prime}",
     "row = {i: v for i, v in r.items() if v}"),
    ("variables = [V(i) for i in range(n)]",
     "variables = [V(i) for i in range(n - 1)]"),
    ("b4 = z4 - len(piv)",
     "b4 = z4 + len(piv)"),
    ("return b3, b4, surviving",
     "return b3, b4, len(pts)"),
    ("lower = len(g) - 1 - len(piv)",
     "lower = len(g) - len(piv)"),
    ("rank += 1",
     "rank += 2"),
    ("return (0,) * k + tuple((1 << i) | (1 << ((i + 1) % k)) for i in range(k))",
     "return (0,) * k + tuple(1 << i for i in range(k))"),
    ("answer.append((deg, z, len(piv), z - len(piv)))",
     "answer.append((deg, z + 1, len(piv), z - len(piv)))"),
    ("return sum((m >> (5 * i)) & 31 for i in range(n))",
     "return 1 + sum((m >> (5 * i)) & 31 for i in range(n))"),
    ("if x != y:",
     "if x == y and x != y:"),
    ("if k not in piv:",
     "if k not in piv and not save:"),
    ("mins.append(t)",
     "mins.extend((t, t))"),
    ("weights2.append(weights[p] + degree(h + t))",
     "weights2.append(degree(t))"),
    ("const.append({idx: c for (idx, m), c in row.items() if not m})",
     "const.append({idx: c for (idx, m), c in row.items() if m})"),
    ("W1 = [degree(a) for a, b in B]",
     "W1 = [0 for a, b in B]"),
    ("eliminate(r, piv[deg], True)",
     "eliminate(r, piv[deg], False)"),
    ("if (v := c - len(ranks2[k]) - len(ranks3[k]))}",
     "if (v := c + len(ranks2[k]) - len(ranks3[k]))}"),
    ("boss[ra] = rb",
     "boss[ra] = ra"),
    ("b3, cycles = graph(g, variables, True)",
     "b3, cycles = graph(g, variables, False)"),
    ("z4 = graph(g, quadr, False)[0]",
     "z4 = graph(g, variables, False)[0]"),
    ("return trace",
     "return trace[1:]"),
    ("return rank",
     "return rank + 1"),
    ("return answer",
     "return answer[::-1]"),
    ("if need_vectors:",
     "if not need_vectors:"),
]

def mutations():
    source = Path(__file__).read_bytes()
    need(source.isascii() and b"\r" not in source, "7-bit LF")
    lines = source.decode("ascii").splitlines()
    need(max(map(len, lines)) <= 115, "source width")
    tree = ast.parse(source)
    need(not any(isinstance(x, (ast.Div, ast.Assert)) for x in ast.walk(tree)), "AST")
    need(not any(isinstance(x, ast.Constant) and isinstance(x.value, float) for x in ast.walk(tree)), "float")
    need(len({a for a, b in MUT}) >= 40, "distinct faults")
    with tempfile.TemporaryDirectory() as tmp:
        for index, (old, new) in enumerate(MUT):
            ids = [i for i, l in enumerate(lines) if l.strip() == old]
            need(len(ids) == 1, "one source location: " + old)
            i = ids[0]
            variant = list(lines)
            variant[i] = lines[i][:len(lines[i]) - len(lines[i].lstrip())] + new
            body = ("\n".join(variant) + "\n").encode("ascii")
            compile(body, "<mutant>", "exec")
            path = Path(tmp).joinpath("fault_%03d.py" % index)
            path.write_bytes(body)
            receipts = []
            for flags in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + flags + [str(path), "--unit"]
                r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=15)
                need(r.returncode == 1 and not r.stderr and r.stdout.startswith(b"REJECT "), "survived " + old)
                receipts.append(r.stdout)
            need(receipts[0] == receipts[1], "dual mutant receipts")
            print("KILLED", index + 1, hashlib.sha256(body).hexdigest()[:16], receipts[0].decode().strip())
    print("PHYSICAL_ONE_LINE_DUAL_MODE", len(MUT))


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except Exception as exc:
        print("REJECT", type(exc).__name__, str(exc))
        sys.exit(1)
