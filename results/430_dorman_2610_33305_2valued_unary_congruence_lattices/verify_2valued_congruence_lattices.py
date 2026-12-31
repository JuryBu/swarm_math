from __future__ import annotations
from itertools import permutations, product, combinations
import ast
from pathlib import Path
import sys
import subprocess
import tempfile


def require(value, message):
    if not value:
        raise ValueError("FAIL: " + message)


def bits(m):
    while m:
        b = m & -m
        yield b.bit_length() - 1
        m ^= b


def size(m):
    return bin(m).count("1")


def canon(D):
    n = len(D)
    colors = [0] * n
    for _ in range(n):
        keys = [
            (
                colors[x],
                tuple(sorted(colors[y] for y in bits(D[x]))),
                tuple(sorted(colors[y] for y in range(n) if D[y] >> x & 1)),
            )
            for x in range(n)
        ]
        t = {k: i for i, k in enumerate(sorted(set(keys)))}
        new = [t[k] for k in keys]
        if new == colors:
            break
        colors = new
    groups = [tuple(i for i in range(n) if colors[i] == c) for c in sorted(set(colors))]
    choices = []
    for g in groups:
        if len({(D[x] ^ (1 << x), tuple(y for y in range(n) if y != x and D[y] >> x & 1)) for x in g}) == 1:
            choices.append([g])
        else:
            choices.append(permutations(g))

    def inner(g):
        order = sum(g, ())
        d = {x: 1 << i for i, x in enumerate(order)}
        return tuple(sum(d[y] for y in bits(D[x])) for x in order)

    return min(inner(g) for g in product(*choices))


def ordlat(C):
    n = len(C)
    o = sorted(range(n), key=lambda i: (size(C[i]), i))
    ix = {x: i for i, x in enumerate(o)}
    return tuple(sum(1 << ix[j] for j in bits(C[i])) for i in o)


def generate(level):
    nxt = {}
    for D in level:
        n = len(D)
        old = D[:-1]
        for low in range(1, 1 << (n - 1), 2):
            if any(D[i] & ~low for i in bits(low)):
                continue
            if any((D[i] & low) not in old for i in range(n - 1)):
                continue
            E = old + (low | (1 << (n - 1)), (1 << (n + 1)) - 1)
            k = canon(E)
            nxt[k] = ordlat(k)
    return list(nxt.values())


def lookup_mask(pos, val, label):
    require(val in pos, label)
    return pos[val]


class Lat:
    def __init__(self, D):
        self.D = D
        self.n = n = len(D)
        self.R = range(n)
        self.U = [sum(1 << y for y in self.R if D[y] >> x & 1) for x in self.R]
        d_pos = {v: i for i, v in enumerate(D)}
        u_pos = {v: i for i, v in enumerate(self.U)}
        self.M = [[lookup_mask(d_pos, a & b, "meet table not closed") for b in D] for a in D]
        self.J = [[lookup_mask(u_pos, a & b, "join table not closed") for b in self.U] for a in self.U]

    def dist(self):
        M, J = self.M, self.J
        return all(M[x][J[y][z]] == J[M[x][y]][M[x][z]] for x in self.R for y in self.R for z in range(y))

    def gaps(self):
        n = self.n
        R = self.R
        D = self.D
        U = self.U
        m = [n - 1]
        j = [0]
        for i in R:
            m += [self.M[i][x] for x in m]
            j += [self.J[i][x] for x in j]
        bad = [0] * n
        for x, y in set(zip(m, reversed(j))):
            for p in bits(((1 << n) - 1) ^ U[x]):
                bad[p] |= ((1 << n) - 1) ^ D[y]
        return [(p, q) for p in R for q in bits(U[p] & ~bad[p]) if p != q]

    def congr(self):
        n = self.n
        R = self.R

        def part(edges, initial=()):
            P = list(initial or R)
            S = list(edges)
            while S:
                a, b = S.pop()
                a = P[a]
                b = P[b]
                if a == b:
                    continue
                a, b = min(a, b), max(a, b)
                P = [a if x == b else x for x in P]
                for T in (self.M, self.J):
                    S.extend((x, y) for x, y in zip(T[a], T[b]) if P[x] != P[y])
            return tuple(P)

        cov = [(x, y) for x in R for y in bits(self.U[x]) if size(self.U[x] & self.D[y]) == 2]
        pcs = {part([ab]) for ab in cov}
        seen = {tuple(R)}
        for pc in pcs:
            pairs = [(i, v) for i, v in enumerate(pc) if i != v]
            seen.update(part(pairs, i) for i in list(seen))
        return sorted(seen)

    def quo(self, P):
        r = sorted(set(P))
        return ordlat(tuple(sum(1 << j for j, y in enumerate(r) if P[self.M[x][y]] == y) for x in r))


def classify(D):
    l = Lat(D)
    n = l.n
    if l.dist():
        return []
    C = l.congr()
    N = [p for p in C if len(set(p)) >= 5 and len(set(p)) < n and not Lat(l.quo(p)).dist()]
    if len(N) < 2:
        return []
    G = l.gaps()
    for x, y in G:
        S = l.U[x] & l.D[y]
        s = size(S)
        if s not in [2, 4, 5, 8, 10]:
            return []
    res = []
    for a, b in combinations(N, 2):
        if len(set(zip(a, b))) != n:
            continue
        dual = []
        for x, y in G:
            if a[x] == a[y] or b[x] == b[y]:
                continue
            v = list(bits(l.U[x] & l.D[y]))
            sa = set(a[i] for i in v)
            sb = set(b[i] for i in v)
            if len(sa) * len(sb) != len(v):
                break
            dual.append((x, y))
        else:
            if dual:
                res.append((a, b, dual))
    return res


def topfib(l, p):
    roots = sorted(set(p))
    s = set(roots)
    for z in roots:
        U = {p[x] for x in l.R if p[l.M[x][z]] == z}
        if len(U) == len(roots):
            continue
        if all((p[l.J[x][y]] in U) == (x in U or y in U) for x in roots for y in roots):
            s &= U
    return s


def partitions(n):
    def grow(t):
        if len(t) == n:
            yield t
            return
        for i in range(max(t, default=-1) + 2):
            yield from grow(t + (i,))

    return list(grow(()))


def norm(t):
    d = {}
    return tuple(d.setdefault(x, len(d)) for x in t)


def mask(t):
    return sum(1 << i for i, (x, y) in enumerate(combinations(range(len(t)), 2)) if t[x] == t[y])


def diamond():
    return [(0, 1, 2), (0, 0, 1), (0, 1, 0), (0, 1, 1), (0, 0, 0)]


I = ((0, 0), (0, 1), (0, 2), (0, 3), (0, 4), (1, 1), (2, 2), (1, 4), (2, 4), (3, 4), (4, 4))


def rel(x, y):
    return all(a == 0 or b == 4 or a == b for a, b in zip(x, y))


def ideal():
    return Lat(tuple(sum(1 << i for i, x in enumerate(I) if rel(x, y)) for y in I))


def glued(x, y, q=0, r=0):
    t = [("a", z) for z in x]
    for i, z in enumerate(y):
        if i != r:
            t.append(("a", x[q]) if z == y[r] else ("b", z))
    return norm(t)


def space(n):
    parts = partitions(n)
    ms = [mask(t) for t in parts]
    return parts, ms


def galois(n, S):
    P, K = space(n)
    M = set(map(mask, S))
    good = []
    covered = set()
    F = []
    for ker in P:
        if max(ker) != 1:
            continue
        require(all(v in (0, 1) for v in ker), "non-binary kernel in galois")
        sm = mask(ker)
        for i, (x, y) in enumerate(combinations(range(n), 2)):
            if any(r & ~sm and not (r >> i & 1) for r in M):
                continue
            good.append((sm, i))
            exc = {r for r in K if r & ~sm and not (r >> i & 1)}
            if exc - covered:
                F.append(tuple((x, y)[v] for v in ker))
                covered |= exc
    return {k for k in K if k not in covered}, F, len(good)


def check5():
    P, K = space(5)
    T = mask((0, 0, 0, 1, 2))
    D = diamond()
    lo = [mask(v + (3, 4)) for v in D]
    hi = [mask((v[0], v[0], v[0], v[1], v[2])) for v in D]
    l = ideal()
    total = 0
    closed = 0
    only1 = 0
    only2 = 0
    both12 = 0
    for a in permutations(lo[1:4]):
        for b in permutations(hi[1:4]):
            G = [0, *a, T, None, None, *b, hi[-1]]
            for u, v in product(K, repeat=2):
                if u & G[4] != G[1] or v & G[4] != G[2]:
                    continue
                G[5:7] = [u, v]
                if len(set(G)) != len(G):
                    continue
                if not all(G[l.M[i][j]] == G[i] & G[j] for i in l.R for j in range(i)):
                    continue
                if not all(
                    all((G[i] | G[j]) & ~k or not (G[l.J[i][j]] & ~k) for k in K)
                    for i in l.R
                    for j in range(i)
                ):
                    continue
                total += 1
                H, F, k = galois(5, [P[K.index(m)] for m in G])
                closed += H == set(G)
                # Count ambient intervals [01,14] (idx 1..7) and [02,24] (idx 2..8)
                v1 = any(not (G[1] & ~m) and not (m & ~G[7]) and m not in G for m in K)
                v2 = any(not (G[2] & ~m) and not (m & ~G[8]) and m not in G for m in K)
                if v1 and v2:
                    both12 += 1
                elif v1:
                    only1 += 1
                elif v2:
                    only2 += 1
    return total, closed, only1, only2, both12


def frontier(d):
    l = Lat(d)
    out = []
    for a, b, g in classify(d):
        sa = topfib(l, a)
        sb = topfib(l, b)
        rem = [(x, y) for x, y in g if a[y] in sa and b[y] in sb]
        if rem:
            out.append((a, b, rem))
    return out


def wedge_tests():
    D = diamond()
    pent = [(0, 1, 2, 3), (0, 1, 2, 2), (0, 0, 1, 1), (0, 1, 0, 1), (0, 0, 0, 0)]
    c1 = [(0,)]
    c2 = [(0, 1), (0, 0)]
    c3 = [(0, 1, 2), (0, 0, 1), (0, 0, 0)]
    for P, root, want in [(c1, 0, 5), (c2, 0, 10), (c3, 0, 15), (D, 0, 25), (pent, 2, 25)]:
        image = [glued(x, y, root, 2) for x in P for y in pent]
        H, ops, count = galois(len(image[0]), image)
        require(H == set(map(mask, image)) and len(image) == want, "product")
    square = [glued(x, y) for x in D for y in D]
    H, ops, count = galois(5, square)
    require(len(H) == 52 and len(set(map(mask, square))) == 25, "diamond product obstruction")
    pf = Lat((1, 3, 7, 9, 31))
    require(pf.gaps() == [(1, 2)], "pentagon gap")
    require(
        set(i for i in range(4) if pent[1][i] == pent[1][2])
        == set(i for i in range(4) if pent[2][i] == pent[2][2]),
        "unmoved pivot",
    )


def nonrectangle():
    d = [(a, b) for a in range(5) for b in range(5) if rel((a,), (b,))]
    mat = tuple(sum(1 << k for k, x in enumerate(d) if rel(x, y)) for y in d)
    lattice = Lat(mat)
    require(len(d) == 12 and (0, 11) in lattice.gaps(), "subdirect alone is insufficient")
    require({r[0] for r in d} == set(range(5)) == {r[1] for r in d}, "subdirect onto")
    require(12 not in {2**a * 5**b for a in range(4) for b in range(2)}, "Bell products")


def exercise():
    D = diamond()
    l = ideal()
    P, K = space(6)
    require(len(P) == 203 and len(set(K)) == 203, "Bell six")
    forced = set(l.gaps())
    require({(0, 4), (4, 10)} <= forced and len(forced) == 20, "median diamonds")
    S = [norm(D[x] + tuple(i + 5 for i in D[y])) for x, y in I] + [(0,) * 6]
    M = list(map(mask, S))
    require(len(set(M)) == 12 and all(G in K for G in M), "twelve distinct partitions")
    for i in l.R:
        for j in l.R:
            require(M[l.M[i][j]] == M[i] & M[j], "meet table")
            ups = [k for k in K if not ((M[i] | M[j]) & ~k)]
            require(all(not (M[l.J[i][j]] & ~k) for k in ups) and M[l.J[i][j]] in ups, "join table")
    H, F, count = galois(6, S)
    expected = (
        (0, 0, 0, 1, 1, 1),
        (0, 0, 0, 2, 2, 2),
        (0, 0, 0, 3, 3, 3),
        (0, 0, 0, 4, 4, 4),
        (0, 0, 0, 5, 5, 5),
        (3, 3, 5, 3, 3, 3),
        (3, 4, 3, 3, 3, 3),
    )
    require(tuple(F) == expected and H == set(M) and count == 19, "six-point Galois witness")
    F = expected
    require(all(len(set(f)) == 2 for f in F), "not rank two")
    con = {
        mask(v)
        for v in P
        if all(all(v[i] != v[j] or v[f[i]] == v[f[j]] for i, j in combinations(range(6), 2)) for f in F)
    }
    require(con == H, "literal unary congruences")
    require(check5() == (96, 0, 24, 24, 48), "unrestricted obstruction after pinning five points")
    d = (1, 3, 5, 9, 25, 47, 111, 175, 319, 1023)
    exc = frontier(d)
    require(len(exc) == 1 and exc[0][2] == [(3, 8)], "exceptional simultaneous gap")
    a, b, rr = exc[0]
    l = Lat(d)
    require(l.quo(a) == (1, 3, 5, 9, 31) and l.quo(b) == (1, 3, 5, 9, 31), "both quotients M3")
    require(a[3] == a[0] and a[8] not in [a[0], a[-1]], "first gap below atom")
    ra = {v: i for i, v in enumerate(sorted(set(a)))}
    rb = {v: i for i, v in enumerate(sorted(set(b)))}
    witness = [glued(D[ra[x]], D[rb[y]], 2, 0) for x, y in zip(a, b)]
    require(galois(5, witness)[0] == set(map(mask, witness)), "exceptional wedge certificate")
    wedge_tests()


def exhaustive():
    level = [(1, 3)]
    expected = [
        (1, 0, 0, 0),
        (1, 0, 0, 0),
        (2, 0, 0, 0),
        (5, 0, 0, 0),
        (15, 0, 0, 0),
        (53, 1, 1, 0),
        (222, 3, 8, 0),
        (1078, 11, 53, 0),
        (5994, 41, 345, 1),
    ]
    for n, want in enumerate(expected, 2):
        tally = [len(level), 0, 0, 0]
        for d in level:
            cases = classify(d)
            tally[1] += bool(cases)
            tally[2] += len(cases)
            if cases:
                exc = frontier(d)
                tally[3] += len(exc)
                if exc:
                    require(d == (1, 3, 5, 9, 25, 47, 111, 175, 319, 1023), "unidentified exception")
        require(tuple(tally) == want, "enumeration " + str(n))
        print("order", n, "types / candidates / splits / residual", *tally)
        if n < 10:
            level = generate(level)


def hull_edges(n, generators, seed):
    pairs = list(combinations(range(n), 2))
    answer = {seed}
    while True:
        old = set(answer)
        for e, f in generators:
            if e in answer:
                answer.add(f)
        for a, b, c in combinations(range(n), 3):
            tri = {pairs.index((a, b)), pairs.index((a, c)), pairs.index((b, c))}
            if len(tri & answer) >= 2:
                answer |= tri
        if answer == old:
            return answer


def check_dual_profile(n, K, pairs, rows, chosen):
    rules = [(e, p) for k, p in chosen for e in range(len(pairs)) if not (1 << e) & k]
    cg = [hull_edges(n, rules, e) for e in range(len(pairs))]
    horn = {
        i
        for i, (k, p) in enumerate(rows)
        if all(p in cg[e] for e in range(len(pairs)) if not (1 << e) & k)
    }
    model = [r for r in K if all(not r & ~k or r & (1 << p) for k, p in chosen)]
    direct = {i for i, (k, p) in enumerate(rows) if all(not r & ~k or r & (1 << p) for r in model)}
    require(horn == direct, "operation-side saturation")


def dual_test():
    n = 3
    P, K = space(n)
    pairs = list(combinations(range(n), 2))
    rows = [(mask(v), p) for v in P if max(v) == 1 for p in range(len(pairs))]
    for selection in range(1 << len(rows)):
        chosen = [r for i, r in enumerate(rows) if (1 << i) & selection]
        check_dual_profile(n, K, pairs, rows, chosen)

    n4 = 4
    P4, K4 = space(n4)
    pairs4 = list(combinations(range(n4), 2))
    rows4 = [(mask(v), p) for v in P4 if max(v) == 1 for p in range(len(pairs4))]
    require(len(rows4) == 42, "four-point profile count")
    # Deterministic 4-point test bank: empty, full, all 42 singletons, 50 deterministic multi-rule families
    bank = [[], list(rows4)] + [[r] for r in rows4]
    state = 20261033305
    for size_k in range(2, 12):
        for _ in range(5):
            idxs = set()
            while len(idxs) < size_k:
                state = (state * 1103515245 + 12345) & 0x7FFFFFFF
                idxs.add(state % len(rows4))
            bank.append([rows4[i] for i in sorted(idxs)])
    require(len(bank) == 94, "four-point deterministic bank size")
    for chosen in bank:
        check_dual_profile(n4, K4, pairs4, rows4, chosen)


def controls():
    nonrectangle()
    exercise()
    dual_test()
    level = [(1, 3)]
    for count in [1, 1, 2, 5, 15, 53]:
        require(len(level) == count, "coatom augmentation")
        level = generate(level)
    q = Lat((1, 3, 7, 9, 31))
    require(topfib(q, tuple(q.R)) == {4}, "bounded prime filters")
    true = set()
    for part in partitions(q.n):
        if all(
            part[x] != part[y] or all(part[T[x][z]] == part[T[y][z]] for T in (q.M, q.J) for z in q.R)
            for x in q.R
            for y in range(x)
        ):
            true.add(norm(part))
    require({norm(p) for p in q.congr()} == true, "brute congruences")


MUTATIONS = (
    ("range(1, 1 << (n - 1), 2)", "range(3, 1 << (n - 1), 2)"),
    ("if any(D[i] & ~low", "if not any(D[i] & ~low"),
    ("if any((D[i] & low) not in old", "if any((D[i] & low) in old"),
    ("lookup_mask(d_pos, a & b,", "lookup_mask(d_pos, a | b,"),
    ("lookup_mask(u_pos, a & b,", "lookup_mask(u_pos, a | b,"),
    ("zip(m, reversed(j))", "zip(m, j)"),
    ("^ U[x]", "^ D[x]"),
    ("^ D[y]", "^ U[y]"),
    ("== 2]\n        pcs", "== 3]\n        pcs"),
    ("for T in (self.M, self.J):", "for T in (self.M,):"),
    ("len(set(zip(a, b))) != n", "len(set(zip(a, b))) == n"),
    ("len(sa) * len(sb) != len(v)", "len(sa) * len(sb) == len(v)"),
    ("s &= U", "s |= U"),
    ("range(max(t, default=-1) + 2)", "range(max(t, default=-1) + 1)"),
    ("if t[x] == t[y]", "if t[x] != t[y]"),
    ("a == 0 or b == 4", "a == 4 or b == 0"),
    ("if z == y[r] else", "if z != y[r] else"),
    ("if max(ker) != 1", "if max(ker) == 1"),
    ("if exc - covered:", "if exc & covered:"),
    ("not (r >> i & 1) for r in M", "(r >> i & 1) for r in M"),
    ("permutations(hi[1:4])", "permutations(hi[1:3])"),
    ("u & G[4] != G[1]", "u & G[4] != G[2]"),
    ("closed += H == set(G)", "closed += H != set(G)"),
    ("if e in answer:", "if e not in answer:"),
    ("len(tri & answer) >= 2", "len(tri & answer) >= 3"),
)


def source_checks(s):
    require(s.startswith("from __future__ import annotations\n"), "header")
    require(
        s.isascii() and "\r" not in s and max(map(len, s.splitlines())) <= 115, "physical source hygiene"
    )
    for node in ast.walk(ast.parse(s)):
        require(not isinstance(node, (ast.Assert, ast.Div)), "forbidden syntax")
        require(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "float literal")
        require(
            not (isinstance(node, ast.Attribute) and node.attr in {"bit_" + "count", "__debug__"}), "new API"
        )
    ast.parse(s, feature_version=9)


def mutations(s):
    head, mark, tail = s.partition("\nMUTATIONS =")
    require(bool(mark), "mutation marker")
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(MUTATIONS):
            require(head.count(old) == 1, "mutation anchor " + str(i + 1))
            path = Path(tmp).joinpath("m" + str(i) + ".py")
            path.write_bytes((head.replace(old, new) + mark + tail).encode("ascii"))
            cp = subprocess.run(
                [sys.executable, *flags, str(path), "--controls"], capture_output=True, timeout=45
            )
            require(cp.returncode != 0, "surviving mutation " + str(i + 1))
            require(b"ValueError: FAIL:" in cp.stderr, "non-named failure on mutation " + str(i + 1))
            for raw in (b"SyntaxError", b"IndexError", b"NameError", b"TypeError", b"KeyError"):
                require(raw not in cp.stderr, "raw crash on mutation " + str(i + 1))
    print("Physical semantic mutations killed (named FAIL, 0 raw):", len(MUTATIONS), "survivors: 0")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    controls()
    if sys.argv[1:] != ["--controls"]:
        require(not sys.argv[1:], "unknown argument")
        s = Path(__file__).read_bytes().decode("ascii")
        source_checks(s)
        exhaustive()
        print(
            "I11: 96 normalized five-point bounded embeddings, 0 closed "
            "(24/24/48 square split); I11+1: 12 on 6 pts"
        )
        print(
            "Products C1/C2/C3/M3/N5 x N5: 5/10/15/25/25 exact; "
            "Horn: all 512 on 3 pts + 94 deterministic on 4 pts"
        )
        mutations(s)
