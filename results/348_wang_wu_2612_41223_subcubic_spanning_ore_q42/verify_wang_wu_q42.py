"""Exact verifier for Wang and Wu Question 4.2 (arXiv:2612.41223v1).
Python 3.9+ stdlib only. Zero floats, zero bare assert, pure ASCII, LF.
Verifies all 33,866 labeled graphs on n=2..6 (435 Ore graphs, 12,987 pairs,
53,766 nonspanning admissible trees, 65,346 fixed-edge tests with 3,240
failures all at n=6), 7 positive surgeries, 1,600 surgery sweeps, D=14
independent witness, 19 built-in negative controls, and 10 physical mutants.
"""
from collections import Counter, defaultdict
from itertools import combinations
from math import comb
import json
import os
import subprocess
import sys
import tempfile


class AuditFailure(ValueError):
    pass


def need(condition, label):
    if not condition:
        raise AuditFailure(str(label))


def idiv(a, b):
    return divmod(a, b)[0]


def pc(v):
    return bin(v).count("1")


def pair(i, j):
    need(i != j, ("loop", i))
    return tuple(sorted((i, j)))


def es(*edges):
    return {pair(i, j) for i, j in edges}


def complete(vs):
    return set(combinations(sorted(vs), 2))


def nei(E, v):
    return {b if a == v else a for a, b in E if v in (a, b)}


def ore_set(V, E, threshold=None):
    threshold = len(V) + 1 if threshold is None else threshold
    ds = {v: len(nei(E, v)) for v in V}
    return all(ds[a] + ds[b] >= threshold for a, b in complete(V) - E)


def rooted(V, T, v):
    need(v in V, "bad root")
    par = {v: None}
    stack = [v]
    while stack:
        a = stack.pop()
        for b in nei(T, a):
            if b not in par:
                par[b] = a
                stack.append(b)
    need(set(par) == V, "disconnected")
    return par


def valid(V, G, S, U, T):
    need(U <= V and len(U) >= 2 and (V - S) <= U, "vertex domain")
    need(bool(S) and S <= V and len(S) % 2 == 0, "S")
    need(T <= G and T <= complete(U), "illegal edge")
    need(len(T) == len(U) - 1, "edge count")
    rooted(U, T, min(U))
    for v in U:
        need(len(nei(T, v)) in ((1, 3) if v in S else (2,)), ("degree", v))


def move(V, G, S, oldV, T, newV, cut, add, diff):
    valid(V, G, S, oldV, T)
    cut0, add0 = es(*cut), es(*add)
    need(len(cut0) == len(cut) and len(add0) == len(add), "aliased edge")
    need(cut0 <= T and not (T & add0), "nonfresh exchange")
    T2 = (T - cut0) | add0
    valid(V, G, S, newV, T2)
    need(len(T ^ T2) == diff, "symmetric difference")
    return T2


class Census:
    def __init__(self, n):
        self.n = n
        self.full = (1 << n) - 1
        self.edges = list(combinations(range(n), 2))
        self.cap = 1 << len(self.edges)
        self.bit = {e: 1 << i for i, e in enumerate(self.edges)}
        self.inc = [sum(b for e, b in self.bit.items() if i in e) for i in range(n)]
        self.pop = [pc(g) for g in range(max(self.cap, 1 << n))]
        self.deg = [[self.pop[g & m] for m in self.inc] for g in range(self.cap)]
        self.tree = []
        self.all_spanning = []
        byvertices = Counter()
        for t in range(1, self.cap):
            d = self.deg[t]
            u = sum(1 << i for i in range(n) if d[i])
            if self.pop[t] != self.pop[u] - 1:
                continue
            seen = u & -u
            while True:
                reached = seen
                for (a, b), eb in self.bit.items():
                    if (eb & t) and (seen & ((1 << a) | (1 << b))):
                        reached |= (1 << a) | (1 << b)
                if reached == seen:
                    break
                seen = reached
            if seen != u:
                continue
            byvertices[u] += 1
            w = sum(1 << i for i in range(n) if d[i] == 2)
            odd = sum(1 << i for i in range(n) if d[i] % 2)
            if u == self.full:
                self.all_spanning.append((t, odd))
            if max(d) <= 3 and (n - self.pop[u]) % 2 == 0:
                need(
                    self.pop[self.full ^ w] % 2 == 0 and (u & (self.full ^ w)) == odd,
                    "tree parity mask",
                )
                self.tree.append((t, u, w))
        for u in range(1, self.full + 1):
            k = self.pop[u]
            if k >= 2:
                need(byvertices[u] == pow(k, k - 2), ("Cayley", n, u))

    def mask(self, E):
        return sum(self.bit[e] for e in E)

    def ore(self, g):
        d = self.deg[g]
        return all(
            (g & b) or d[a] + d[v] >= self.n + 1
            for (a, v), b in self.bit.items()
        )

    def run(self):
        n, f, p = self.n, self.full, self.pop
        rec = Counter(
            dict(
                graphs=self.cap, ore=0, GS=0, spanning=0, partial=0,
                edgeR=0, independentR=0, fixed_test=0, fixed_fail=0,
            )
        )
        hist = {k: Counter() for k in ("edge_best", "independent_best", "fixed_best")}
        witness = None
        first_fail_types = Counter()
        for g in range(self.cap):
            if not self.ore(g):
                continue
            rec["ore"] += 1
            all_t = [(t, u, w) for t, u, w in self.tree if not (t & ~g)]
            byuw, bykw = defaultdict(list), defaultdict(list)
            for t, u, w in all_t:
                byuw[u, w].append(t)
                bykw[p[u], w].append(t)
            for s in range(1, f + 1):
                if p[s] % 2 == 0:
                    rec["GS"] += 1
                    need(bool(byuw[f, f ^ s]), ("no spanning", n, g, s))
            rec["spanning"] += sum(u == f for t, u, w in all_t)
            for t, u, w in all_t:
                if u == f:
                    continue
                rec["partial"] += 1
                r = f ^ u
                pairs = [
                    (i, j) for i, j in self.edges
                    if ((1 << i) & r) and ((1 << j) & r)
                ]
                inside = [(i, j) for i, j in pairs if g & self.bit[i, j]]
                if inside:
                    rec["edgeR"] += 1
                    optimum = self.cap
                    for i, j in pairs:
                        ts = byuw[u | (1 << i) | (1 << j), w]
                        val = min((p[t ^ h] for h in ts), default=self.cap)
                        optimum = min(optimum, val)
                        if (i, j) in inside:
                            rec["fixed_test"] += 1
                            if val == self.cap:
                                rec["fixed_fail"] += 1
                                first_fail_types[(p[u], p[r], p[f ^ w])] += 1
                            else:
                                hist["fixed_best"][val] += 1
                    need(optimum <= 8, ("no existential extension", n, g, t, w))
                    hist["edge_best"][optimum] += 1
                else:
                    rec["independentR"] += 1
                    optimum = min(
                        (p[t ^ h] for h in bykw[p[u] + 2, w]), default=self.cap
                    )
                    need(optimum <= 14, ("no size extension", n, g, t, w))
                    hist["independent_best"][optimum] += 1
                if (
                    n == 6
                    and g == self.cap - 1 - self.mask(es((0, 2), (1, 3)))
                    and t == self.bit[0, 1]
                ):
                    target, alt = 15, (u | 48)
                    witness = {
                        "fixed_support_trees": len(byuw[target, w]),
                        "alternative_distance": min(p[t ^ h] for h in byuw[alt, w]),
                    }
        ways = [1]
        for k in range(1, n + 1):
            x = ways[-1]
            if n >= 5 and k >= 2:
                x += (k - 1) * ways[k - 2]
            if n >= 6 and k >= 3:
                x += 3 * comb(k - 1, 2) * ways[k - 3]
            ways.append(x)
        need(
            ways[n] == rec["ore"] and rec["GS"] == rec["ore"] * ((1 << (n - 1)) - 1),
            "independent graph and GS denominator",
        )
        need(rec["partial"] == rec["edgeR"] + rec["independentR"], "branch census")
        need(rec["fixed_fail"] == 0 if n < 6 else rec["fixed_fail"] > 0, "minimal order")
        if n == 6:
            need(
                witness == {"fixed_support_trees": 0, "alternative_distance": 2},
                ("labeled witness", witness),
            )
        return dict(
            n=n, counts=rec, histogram=hist, designated=witness,
            fixed_failure_classes=[[list(k), v] for k, v in sorted(first_fail_types.items())],
        )

    def sharp_oracles(self):
        n = self.n
        if n < 4:
            return 0
        v = set(range(n))
        join = complete(v) - es(*[(2, j) for j in range(3, n)])
        need(ore_set(v, join, n) and not ore_set(v, join), "join threshold")
        gj = self.mask(join)
        need(
            not any((t & ~gj) == 0 and odd == 3 for t, odd in self.all_spanning),
            "join parity obstruction",
        )
        checks = 1
        if n % 2 == 0:
            m = idiv(n, 2)
            A = (1 << m) - 1
            graph = {(a, b) for a in range(m) for b in range(m, n)}
            need(ore_set(v, graph, n) and not ore_set(v, graph), "bipartite threshold")
            g = self.mask(graph)
            realizable = {o for t, o in self.all_spanning if not (t & ~g)}
            need(bool(realizable), "connected bipartite graph")
            for s in range(2, n, 2):
                bad = [
                    u for u in range(self.full + 1)
                    if self.pop[u] == s and self.pop[u & A] % 2 == 0
                ]
                need(bool(bad) and realizable.isdisjoint(bad), ("parity sharpness", n, s))
                checks += len(bad)
        return checks


def branch_checks():
    V, U = set(range(12)), set(range(10))
    z, y = 10, 11
    T = es((0, 1), (1, 2), (2, 3), (0, 4), (0, 5), (1, 6), (2, 7), (3, 8), (3, 9))
    S = set(V)
    ans = []
    defs = []
    statistics = Counter()

    def example(case, b1, b2, Z, Y, extra=None):
        Z, Y = set(Z), set(Y)
        G = complete(U) | es((z, y)) | es(*[(z, v) for v in Z], *[(y, v) for v in Y])
        need(ore_set(V, G), ("non-Ore sample", case))
        valid(V, G, S, U, T)
        u1, = nei(T, b1)
        L = {v for v in U if len(nei(T, v)) == 1}
        C = {v for v in U if len(nei(T, v)) == 3}
        C0 = C - (Z | Y)
        need({b1, b2} <= (L & Z) and b1 != b2 and not ((Z & Y) & L), "leaf premises")
        for B in (Z, Y):
            need(len(B & L) - len(B & C) >= 2, "balance example")
        P1 = rooted(U - {b1}, T - es((b1, u1)), u1)
        P2 = rooted(U, T, b2)
        ChZ = {q for q, p in P1.items() if p in Z - {b1}}
        ChY = {q for q, p in P2.items() if p in Y}
        if case != "step1":
            need(
                not (T & (complete(Z) | complete(Y))) and u1 not in Z and b2 not in Y,
                "independence",
            )
            need(
                len(ChZ) == len(Z) - len(Z & L) + len(Z & C)
                and len(ChY) == len(Y) - len(Y & L) + len(Y & C),
                "child counts",
            )
        if case == "step1":
            p, q = extra
            need((pair(p, q) in T) and {p, q} <= Z, "subdivision witness")
            cut, add, d = [(p, q)], [(p, z), (q, z), (z, y)], 4
        elif case == "step3":
            p, q = extra
            need(P1[q] == p and q in ChZ and pair(u1, q) in G, "first-root witness")
            cut, add, d = [(b1, u1), (p, q)], [(b1, z), (z, p), (z, y), (u1, q)], 6
        elif case == "step4":
            p, q = extra
            need(not (nei(G, u1) & ChZ), "earlier step3 possible")
            need(P2[q] == p and q in ChY and pair(b2, q) in G, "second-root witness")
            cut, add, d = [(p, q)], [(b2, q), (p, y), (b2, z)], 4
        else:
            need(
                not ((nei(G, u1) & ChZ) or (nei(G, b2) & ChY)),
                "earlier root exchange possible",
            )
            Bz, By = len(Z & L) - len(Z & C), len(Y & L) - len(Y & C)
            M1 = (U - {b1, u1}) - (nei(G, u1) | ChZ)
            M2 = (U - {b2}) - (nei(G, b2) | ChY)
            need(
                len(M1) <= Bz + 1 + len(nei(G, u1) - U) - 2 - 2
                and len(M2) <= By + 1 - 2 - 1,
                "M upper bounds (4.1,4.2)",
            )
            c, w1, w2 = extra
            need(c in C0 and P2[w1] == c and w1 not in ChY, "step5 orientation")
            if case == "A":
                need(c == u1 and w1 != b1, "A")
                cut = [(b1, u1), (u1, w1)]
                add, d = [(b1, z), (z, b2), (z, y), (b2, w1)], 6
            else:
                need(
                    c != u1 and P2[w2] == c and w1 != w2 and P1[w2] == c,
                    "B parent at both roots",
                )

                def subtree(w):
                    found, queue = {w}, [w]
                    while queue:
                        v = queue.pop()
                        for q, p in P2.items():
                            if p == v:
                                queue.append(q)
                                found.add(q)
                    return found

                A1, A2 = subtree(w1) - {b1}, subtree(w2) - {b1}
                need(u1 not in A2 and w2 not in ChZ, "u1 strictly outside second")
                cls = "B_alias" if u1 == w1 else ("B_below" if u1 in A1 else "B_root")
                need(case == cls, "wrong location label")
                cut = [(b1, u1), (c, w1), (c, w2)]
                add, d = [(b1, z), (z, b2), (z, y), (b2, w1), (u1, w2)], 8
                F = T - es(*cut)

                def component(v):
                    reached, todo = {v}, [v]
                    while todo:
                        a = todo.pop()
                        for b in nei(F, a) - reached:
                            reached.add(b)
                            todo.append(b)
                    return reached

                need(
                    component(w1) == A1
                    and component(w2) == A2
                    and component(b2) == U - ({b1} | A1 | A2),
                    "deleted components",
                )
                F |= es((b2, w1))
                need(u1 in component(b2) and w2 not in component(b2), "first reconn")
                F |= es((u1, w2))
                need(component(b2) == U - {b1}, "second reconn")
        T2 = move(V, G, S, U, T, V, cut, add, d)
        if case == "A" or case.startswith("B_"):
            need(
                len(nei(T2, c)) == 1
                and len(nei(T2, b2)) == 3
                and len(nei(T2, z)) == 3
                and len(nei(T2, y)) == len(nei(T2, b1)) == 1
                and all(len(nei(T2, v)) == len(nei(T, v)) for v in U - {c, b2}),
                "local degree vector",
            )
        if case not in ("A", "step1", "step3", "step4"):
            for omit in ((add[-2],), (add[-1],), (add[-2], add[-1])):
                H = G - es(*omit)
                M2h = (U - {b2}) - (nei(H, b2) | ChY)
                M1h = (U - {b1, u1}) - (nei(H, u1) | ChZ)
                need(
                    (w1 in M2h) == (add[-2] in omit)
                    and (w2 in M1h) == (add[-1] in omit),
                    "missing chord membership",
                )
                statistics["missing-chord alternatives"] += 1
        ans.append([case, d])
        defs.append((V, G, S, U, T, V, cut, add, d))

    example("step1", 8, 4, {4, 7, 8, 2}, {5, 6, 9}, (2, 7))
    example("step3", 8, 4, {4, 7, 8, 1}, {5, 6, 9}, (1, 0))
    example("step4", 8, 4, {4, 7, 8}, {5, 6, 9, 2}, (2, 3))
    example("A", 8, 4, {4, 7, 8}, {5, 6, 9}, (3, 9, None))
    example("B_root", 6, 4, {4, 6, 8}, {5, 7, 9}, (2, 3, 7))
    example("B_below", 8, 4, {4, 7, 8}, {5, 6, 9}, (0, 1, 5))
    example("B_alias", 8, 4, {4, 7, 8}, {5, 6, 9}, (2, 3, 7))
    return ans, defs, statistics


def sweep_surgery():
    base = es((0, 1), (1, 2), (2, 3), (0, 4), (0, 5), (1, 6), (2, 7), (3, 8), (3, 9))
    trees = [base] + [(base - {(a, b)}) | es((a, 10), (10, b)) for a, b in sorted(base)]
    out = Counter()
    for T in trees:
        U = {v for e in T for v in e}
        z, y = len(U), len(U) + 1
        V = U | {z, y}
        L = {v for v in U if len(nei(T, v)) == 1}
        C = {v for v in U if len(nei(T, v)) == 3}
        S = L | C | {z, y}
        for b1 in sorted(L):
            for b2 in sorted(L - {b1}):
                Z = {b1, b2, min(L - {b1, b2})}
                Y = L - Z
                G = complete(U) | es((z, y), *[(z, v) for v in Z], *[(y, v) for v in Y])
                need(ore_set(V, G), "sweep Ore")
                u1, = nei(T, b1)
                p2 = rooted(U, T, b2)
                p1 = rooted(U - {b1}, T - es((b1, u1)), u1)
                for c in C:
                    ch = sorted(w for w, p in p2.items() if p == c)
                    need(len(ch) == 2, "two branches")
                    if c == u1:
                        w, = set(ch) - {b1}
                        move(
                            V, G, S, U, T, V,
                            [(b1, u1), (c, w)],
                            [(b1, z), (z, b2), (z, y), (b2, w)],
                            6,
                        )
                        out["A"] += 1
                        continue
                    count = 0
                    for w1, w2 in (ch, ch[::-1]):
                        if p1[w2] != c:
                            continue
                        count += 1
                        ds = {u1}
                        v = u1
                        while p2[v] is not None:
                            v = p2[v]
                            ds.add(v)
                        need(w2 not in ds, "ancestry agreement")
                        cls = "B_equal" if w1 == u1 else ("B_below" if w1 in ds else "B_root")
                        new = move(
                            V, G, S, U, T, V,
                            [(b1, u1), (c, w1), (c, w2)],
                            [(b1, z), (z, b2), (z, y), (b2, w1), (u1, w2)],
                            8,
                        )
                        need(
                            all(len(nei(new, v)) == len(nei(T, v)) for v in U - {c, b2}),
                            "old degrees",
                        )
                        out[cls] += 1
                        if u1 not in S:
                            out["B_with_degree2_u1"] += 1
                    need(count in (1, 2), "no legal labeling")
    return out


def independent_fourteen(T):
    U, V = set(range(10)), set(range(12))
    c, d, z, y, a = 0, 2, 10, 11, 8
    B = U - {c, d, a}
    G = complete(U) | es(*[(v, x) for v in B for x in (z, y)])
    R = V - U
    C0 = {v for v in U if len(nei(T, v)) == 3 and not (nei(G, v) & R)}
    P = {v for v in C0 if all(nei(T, v) <= nei(G, x) for x in R)}
    need(
        ore_set(V, G) and (z, y) not in G and {c, d} <= P and not (T & complete(P)),
        "P independent in T",
    )
    need(len(nei(T, a)) == 1 and {c, d} <= nei(G, a) and not (R & nei(G, a)), "shared L0")
    cut = [e for e in sorted(T) if c in e or d in e]
    add = (
        [(z, v) for v in sorted(nei(T, c))]
        + [(y, v) for v in sorted(nei(T, d))]
        + [(a, c), (a, d)]
    )
    move(V, G, V, U, T, V, cut, add, 14)
    return 14


def negative_controls(defs):
    rejected = []

    def rejects(label, op):
        try:
            op()
        except AuditFailure:
            rejected.append(label)
        else:
            raise AuditFailure("surviving control: " + label)

    V, G, S, U, T, V2, cut, add, d = defs[-1]
    base = (V, G, S, U, T, V2)
    rejects("B alias drop u1-w2", lambda: move(*base, cut, add[:-1], d))
    rejects("B alias reuse first chord", lambda: move(*base, cut, add[:-1] + [add[-2]], d))
    rejects("B forget c-w2 cut", lambda: move(*base, cut[:-1], add, d))
    rejects("B chord absent in G", lambda: move(V, G - es(add[-1]), S, U, T, V2, cut, add, d))
    rejects("B claim D=6", lambda: move(*base, cut, add, 6))
    rejects("B replace chord by old tree edge", lambda: move(*base, cut, add[:-1] + [cut[-1]], d))
    V, G, S, U, T, V2, cut, add, d = defs[-2]
    rejects("B orient towards u1", lambda: move(V, G, S, U, T, V2, cut, add[:-2] + [(4, 5), (3, 1)], d))
    V, G, S, U, T, V2, cut, add, d = defs[3]
    rejects("A claim D=8 as exact", lambda: move(V, G, S, U, T, V2, cut, add, 8))
    rejects("A omit zy", lambda: move(V, G, S, U, T, V2, cut, add[:-2] + add[-1:], d))
    V, G, S, U, T, V2, cut, add, d = defs[2]
    rejects("step4 omit root edge", lambda: move(V, G, S, U, T, V2, cut, add[:-1], d))
    V, G, S, U, T, V2, cut, add, d = defs[1]
    rejects("step3 do not detach b1", lambda: move(V, G, S, U, T, V2, cut[1:], add, d))
    v6 = set(range(6))
    host = complete(v6) - es((0, 2), (1, 3))
    rejects("prescribed C4 path parity", lambda: valid(v6, host, v6, set(range(4)), es((0, 1), (1, 2), (2, 3))))
    rejects("silently use a missing edge", lambda: valid(v6, host, v6, set(range(4)), es((0, 1), (0, 2), (0, 3))))
    rejects("unbounded odd degree 5", lambda: valid(v6, complete(v6), v6, v6, es(*[(0, i) for i in range(1, 6)])))
    rejects("omit mandatory W", lambda: valid(v6, host, {0, 1, 2, 3}, {0, 1}, es((0, 1))))
    rejects("odd S", lambda: valid(v6, host, {0, 1, 2}, v6, es((0, 1))))
    rejects(
        "disconnected triangle plus isolated",
        lambda: valid(set(range(4)), complete(range(4)), set(range(4)), set(range(4)), es((0, 1), (0, 2), (1, 2))),
    )
    v4 = set(range(4))
    j = complete(v4) - es((2, 3))
    need(ore_set(v4, j, 4) and not ore_set(v4, j), "threshold mutant not separated")
    rejected.append("threshold n instead of n+1")
    adj = complete({2, 3, 4, 5}) | es((0, 1), (0, 2), (0, 3), (1, 4), (1, 5))
    need(ore_set(v6, adj) and len(nei(adj, 0)) + len(nei(adj, 1)) < 7, "adj mutant not separated")
    rejected.append("adjacent pairs also subject to Ore")
    return rejected


def run_core():
    rows = []
    for n in range(2, 7):
        c = Census(n)
        row = c.run()
        row["sharp_oracle_checks"] = c.sharp_oracles()
        rows.append(row)
    ans, defs, stat = branch_checks()
    stat.update(sweep_surgery())
    stat["independent_replace_and_reattach_distance"] = independent_fourteen(defs[0][4])
    neg = negative_controls(defs)
    need(len(set(neg)) == len(neg) == 19, "control coverage")
    print(
        json.dumps(
            dict(
                census=rows,
                positive_surgeries=ans,
                other_branch_checks=stat,
                controls_killed=neg,
                status="PASS",
            ),
            sort_keys=True,
            indent=2,
        )
    )


MUTANTS = [
    ("ore-lower-threshold", "d[a] + d[v] >= self.n + 1", "d[a] + d[v] >= self.n"),
    ("cayley-bad-exp", "byvertices[u] == pow(k, k - 2)", "byvertices[u] == pow(k, k - 1)"),
    ("edge-bound-too-tight", "need(optimum <= 8,", "need(optimum <= 2,"),
    ("min-order-n5", 'rec["fixed_fail"] == 0 if n < 6', 'rec["fixed_fail"] == 0 if n < 5'),
    ("witness-wrong-alt", '"alternative_distance": 2', '"alternative_distance": 4'),
    ("indep-wrong-d", "move(V, G, V, U, T, V, cut, add, 14)", "move(V, G, V, U, T, V, cut, add, 12)"),
    ("b-drop-second-chord",
     "add, d = [(b1, z), (z, b2), (z, y), (b2, w1), (u1, w2)], 8",
     "add, d = [(b1, z), (z, b2), (z, y), (b2, w1)], 8"),
    ("a-wrong-diff",
     "add, d = [(b1, z), (z, b2), (z, y), (b2, w1)], 6",
     "add, d = [(b1, z), (z, b2), (z, y), (b2, w1)], 8"),
    ("parity-wrong-mod", "self.pop[u & A] % 2 == 0", "self.pop[u & A] % 2 == 1"),
    ("control-count-off", "len(set(neg)) == len(neg) == 19", "len(set(neg)) == len(neg) == 20"),
]


def run_mutants():
    src = open(__file__, "r", encoding="ascii").read()
    sep = chr(10) + "MUTANTS = ["
    head, tail = src.split(sep, 1)
    killed = 0
    for name, old, new in MUTANTS:
        need(head.count(old) == 1, ("mutant anchor not unique", name))
        patched = head.replace(old, new, 1) + sep + tail
        fd, path = tempfile.mkstemp(prefix="wangwu_mut_", suffix=".py")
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
    run_core()
    if "--probe" not in sys.argv[1:]:
        run_mutants()
        print("PASS: WANG_WU_QUESTION_4_2_VERIFIED")


if __name__ == "__main__":
    main()
