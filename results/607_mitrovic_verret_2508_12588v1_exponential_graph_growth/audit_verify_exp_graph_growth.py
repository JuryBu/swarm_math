"""Independent finite certificates for the graph-growth referee report. No network or author code."""
import ast
import itertools as it
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from collections import deque
from fractions import Fraction as F

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Fault(Exception):
    pass


def check(ok, tag):
    if not ok:
        raise Fault(tag)


def ranks():
    witnesses = {}
    for b in range(2, 25):
        edges = [(i, j + b) for i in range(b) for j in range(b)]
        # change 0
        d = (b - 1) ** 2
        # change 1
        h = (b - 1) * (b - 2)
        for z in range(-1, 2 * b):
            verts = set(range(2 * b)) - {z}
            live = [(v, w) for v, w in edges if z not in (v, w)]
            seen = {min(verts)}
            while True:
                more = {x for e in live if seen.intersection(e) for x in e}
                if more <= seen:
                    break
                seen.update(more)
            # change 2
            rank = len(live) - len(verts) + 1
            witnesses[b, z] = rank
            check(seen == verts and rank == (d if z < 0 else h) and h < d, "cycle rank")
    cert = []
    for b in range(3, 13):
        # change 3
        d = (b - 1) * (b - 1)
        # change 4
        h = d - b + 1
        check((d, h) == (witnesses[b, -1], witnesses[b, 0]), "GS presentation ranks")
        # change 5
        t = F(2, d + h)
        check(F(1, d) < t < min(1, F(1, h)), "GS interval")
        # change 6
        margin = d * t - 1
        a, j = 1, 2
        while 4 * b * h * t ** (2 ** a) >= margin:
            a += 1
        while 4 * b * (h * t) ** j >= margin:
            j += 1
        # change 7
        powers = 2 * b * h
        # change 8
        brackets = 2 * b * h ** j
        # change 9
        weight = powers * t ** (2 ** a) + brackets * t ** j
        den = t.denominator
        num = t.numerator
        top = max(2 ** a, j)
        # change 10
        lhs = (2 * b * h) * num ** (2 ** a) * den ** (top - 2 ** a)
        lhs += (2 * b) * (h * num) ** j * den ** (top - j)
        check(weight * den ** top == lhs, "relator weights")
        check(0 < lhs < (d * num - den) * den ** (top - 1), "strict GS")
        cert.append((a, j))
    return cert


def comp(a, b):
    return tuple(a[x] for x in b)


def close(gs):
    e = tuple(range(len(gs[0])))
    seen = {e}
    todo = [e]
    for s in todo:
        for g in gs:
            u = comp(g, s)
            if u not in seen:
                seen.add(u)
                todo.append(u)
    return sorted(seen)


def cosets(which):
    t = (1, 0, 2, 3)
    u = (0, 1, 3, 2)
    # change 12
    r = (1, 2, 3, 0)
    # change 13
    c = (1, 2, 0, 3)
    # change 11
    v = comp(t, u)
    G = close([c, v] if which == 4 else [r, t])
    # change 14
    H = close({4: [v], 7: [t, u], 8: [r]}[which])
    sets = sorted({tuple(sorted(comp(g, h) for h in H)) for g in G})
    L = [tuple(sets.index(tuple(sorted(comp(g, h) for h in C))) for C in sets) for g in G]
    check(len(sets) == 6 and len(set(L)) == (12 if which == 4 else 24), "coset action")
    check(len({g[0] for g in L}) == 6, "coset transitivity")
    B = None
    for mask in range(1, 63, 2):
        T = frozenset(i for i in range(6) if mask & (1 << i))
        sysb = {frozenset(g[i] for i in T) for g in L}
        if any(T.intersection(S) and T != S for S in sysb):
            continue
        K = [g for g in L if all(frozenset(g[i] for i in S) == S for S in sysb)]
        stab = [g for g in K if all(g[i] == i for i in T)]
        check(not any(all(g[i] == i for i in range(6) if i not in T) for g in L[1:]),
              "no supported element")
        if len(T) == 2 and len(K) == 4 and len(stab) == 2:
            B = sorted(tuple(sorted(S)) for S in sysb)
    check(B is not None, "degree-six witness")
    order = tuple(x for S in B for x in S)
    return sorted(tuple(order.index(g[x]) for x in order) for g in L)


def odd_groups():
    for p in (5, 7, 11, 13):
        perms = set()
        for i, j, r in it.product(range(p), range(p), range(3)):
            # change 15
            shifts = (i, j, (-i - j) % p)
            g = tuple(((s + r) % 3) * p + (x + shifts[s]) % p for s in range(3) for x in range(p))
            perms.add(g)
        n = 3 * p
        kernel = [g for g in perms if all(x // p == y // p for x, y in enumerate(g))]
        fixed = [g for g in kernel if g[:p] == tuple(range(p))]
        shift = tuple((x + p) % n for x in range(n))
        check(all(comp(g, shift) in perms for g in perms), "cyclic semidirect action")
        check(len(perms) == 3 * p ** 2 and len({g[0] for g in perms}) == n, "odd transitivity")
        check((len(kernel), len(fixed)) == (p * p, p), "odd puncture")
        # change 16
        mind = min(sum(i != j for i, j in enumerate(g)) for g in perms if g != tuple(range(n)))
        # change 17
        maxb = max(x for x in range(1, n) if n % x == 0)
        check(mind == 2 * p and maxb == p and mind > maxb, "no supported odd element")


def basecover(b, m):
    # change 18
    dim = (b - 1) ** 2
    coeff = list(it.product(range(m), repeat=dim))
    ix = {v: i for i, v in enumerate(coeff)}
    s = len(coeff)
    adj = [set() for _ in range(2 * b * s)]
    for i, j, k in it.product(range(b), range(b), range(s)):
        vv = list(coeff[k])
        if i and j:
            # change 19
            t = (i - 1) * (b - 1) + (j - 1)
            # change 20
            vv[t] = (vv[t] + 1) % m
        # change 22
        a = i * s + k
        # change 21
        c = (b + j) * s + ix[tuple(vv)]
        adj[a].add(c)
        # change 23
        adj[c].add(a)
    return s, adj


def components(adj, deleted):
    remain = set(range(len(adj))) - deleted
    res = []
    while remain:
        start = min(remain)
        remain.remove(start)
        todo = [start]
        for x in todo:
            add = sorted(adj[x].intersection(remain))
            remain.difference_update(add)
            todo.extend(add)
        res.append(frozenset(todo))
    return res


def lift(adj, s, perm, src, dest):
    check(perm[src // s] == dest // s, "lift root")
    f = {src: dest}
    todo = [src]
    for x in todo:
        neigh = {y // s: y for y in adj[f[x]]}
        for y in adj[x]:
            z = neigh[perm[y // s]]
            if y in f:
                check(f[y] == z, "monodromy consistency")
            else:
                f[y] = z
                todo.append(y)
    ans = tuple(f[x] for x in range(len(adj)))
    check(len(set(ans)) == len(adj), "lift bijective")
    check(all({ans[y] for y in adj[x]} == adj[ans[x]] for x in f), "lift automorphism")
    return ans


def covers():
    stats = []
    for b, m in ((2, 2), (2, 3), (2, 5), (2, 7), (3, 2)):
        s, adj = basecover(b, m)
        check(len(components(adj, set())) == 1 and s == m ** ((b - 1) ** 2), "connected cover")
        for x, ns in enumerate(adj):
            target = range(b, 2 * b) if x // s < b else range(b)
            check(sorted(y // s for y in ns) == list(target), "local covering")
        for z in range(2 * b):
            # change 24
            C = components(adj, {i for i in range(len(adj)) if i // s == z})
            h = (b - 1) * (b - 2)
            check(len(C) == m ** (b - 1), "number of punctures")
            for T in C:
                check(all(sum(x // s == j for x in T) == m ** h for j in range(2 * b) if j != z),
                      "punctured sheet count")
        hits = 0
        for P, Q, flip in it.product(it.permutations(range(b)), it.permutations(range(b)), (0, 1)):
            perm = tuple((P[x] + b * flip) for x in range(b)) + tuple(Q[x] + b * (1 - flip) for x in range(b))
            lift(adj, s, perm, 0, perm[0] * s)
            hits += 1
        check(hits == 2 * math.factorial(b) ** 2, "base symmetries")
        deck = [lift(adj, s, tuple(range(2 * b)), 0, i) for i in range(s)]
        for x in range(len(adj)):
            check({g[x] for g in deck} == set(range((x // s) * s, (x // s + 1) * s)), "deck regularity")
        stats.append((b, m, s, len(C), hits))
    return stats
def inflated(which):
    L = cosets(which)
    b, k = 3, 2
    s, adj = basecover(b, 2)
    N = len(adj)
    # change 25
    Z = [{k * y + u for y in adj[x // k] for u in range(k)} for x in range(k * N)]
    # change 26
    lab = tuple((x // k // s % b) * k + x % k for x in range(k * N))
    check(all(sorted(lab[y] for y in ns) == list(range(6)) for ns in Z), "star labels")
    check(len(Z) == 2 * b * k * s and len(components(Z, set())) == 1, "inflation")
    center = k * b * s
    ix = [tuple(sorted(ns, key=lambda x: lab[x])) for ns in Z]
    e = tuple(range(k * b))
    allowed = set(L)

    def examine(f):
        check(len(set(f)) == len(Z) and len(f) == len(Z), "inflated bijection")
        at = []
        for x, ns in enumerate(Z):
            check({f[y] for y in ns} == Z[f[x]], "inflated edges")
            action = tuple(lab[f[y]] for y in ix[x])
            check(action in allowed, "local membership")
            at.append(action)
        return at

    gs, local = [], set()
    for a in L:
        for side in range(2):
            pp = tuple(a[(x % b) * k] // k + b * side if x // b == side else x for x in range(2 * b))
            root = (1 - side) * b * s
            h = lift(adj, s, pp, root, root)
            f = tuple(h[x // k] * k + (a[lab[x]] % k if x // k // s // b == side else x % k)
                      for x in range(len(Z)))
            at = examine(f)
            check(all(act == (a if x // k // s // b != side else e) for x, act in enumerate(at)),
                  "two shores")
            if f[center] == center:
                local.add(at[center])
            gs.append(f)
    check(local == allowed, "realized local action")
    # change 27
    flip = tuple((x + b) % (2 * b) for x in range(2 * b))
    h = lift(adj, s, flip, 0, b * s)
    flipz = tuple(h[x // k] * k + x % k for x in range(len(Z)))
    check(all(a == e for a in examine(flipz)), "shore swap")
    gs.append(flipz)
    for i in range(s):
        h = lift(adj, s, tuple(range(2 * b)), 0, i)
        # change 29
        g = tuple(h[x // k] * k + x % k for x in range(len(Z)))
        examine(g)
        gs.append(g)
    seen = {0}
    todo = [0]
    for x in todo:
        for f in gs:
            if f[x] not in seen:
                seen.add(f[x])
                todo.append(f[x])
    check(len(seen) == len(Z), "inflated transitivity")
    u = next(a for a in L if a != e and a[-k:] == e[-k:] and all(x // k == a[x] // k for x in e))
    # change 28
    delset = {v for v in range(N) if v // s == b - 1}
    cc = components(adj, delset)
    switches = []
    nulls = []
    for C in cc:
        f = tuple((x // k) * k + u[lab[x]] % k if x // k in C and x // k < b * s else x
                  for x in range(len(Z)))
        at = examine(f)
        check(all(action == (u if x // k in C and x // k >= b * s else e) for x, action in enumerate(at)),
              "puncture boundary")
        switches.append(f)
        # change 30
        w = tuple((1 if v // s == 0 else -1) if v in C and v // s < b - 1 else 0 for v in range(N))
        check(any(w) and all(sum(w[y] for y in ns) == 0 for ns in adj), "integer zero vector")
        nulls.append({i for i, z in enumerate(w) if z})
    check(all(not x.intersection(y) for x, y in it.combinations(nulls, 2)), "disjoint nulls")
    # change 31
    combos = close(switches)
    check(len(combos) == 2 ** len(cc) and all(g[center] == center for g in combos), "independent switches")
    return len(L), len(cc), len(combos), len(Z)


def valuation(n, p):
    s = 0
    while n and n % p == 0:
        n //= p
        s += 1
    return s


def legendre(q, p):
    acc = 0
    while q:
        q //= p
        # change 32
        acc += q
    return acc


def arithmetic():
    primes = [n for n in range(2, 52) if all(n % p for p in range(2, math.isqrt(n) + 1))]
    check(primes[:6] == [2, 3, 5, 7, 11, 13], "primes")
    for q in range(2, 51):
        fq = math.factorial(q)
        for D in (2, 3, 6, 12):
            smooth = 1
            for p in primes:
                v = legendre(q, p)
                check(v == valuation(fq, p) and (p - 1) * v <= q, "Legendre")
                if p <= D:
                    # change 33
                    smooth *= p ** v
            rough = fq
            for p in primes:
                if p <= D:
                    while rough % p == 0:
                        rough //= p
            check(rough * smooth == fq, "smooth part")
            n = rough * 6
            check((fq // smooth) <= n and n % rough == 0, "quotient rough divisibility")
    cnt = 0
    for n in range(2, 301):
        div = [i for i in range(1, n + 1) if n % i == 0]
        for a, b in it.combinations(div, 2):
            if b % a or not a ** 3 <= n ** 2 < b ** 3:
                continue
            # change 34
            q, d = n // b, b // a
            check(q * d * a == n, "middle layer")
            check((q * q * d) ** 3 <= n ** 4 and q ** 3 < n, "straddling exponent")
            for p in (3, 5, 7):
                if n % (p ** (d // p)):
                    continue
                ell = 0
                v = 1
                while v * p <= n:
                    v *= p
                    ell += 1
                check(d < p * (ell + 1) and valuation(math.factorial(d) // 2, p) >= d // p,
                      "alternating prime")
            cnt += 1
    nd = 0
    for m in range(3, 25):
        for j, r in it.product(range(1, m), range(1, 6)):
            # change 35
            d = math.comb(m, j) ** r
            if r == 1 and min(j, m - j) == 1:
                continue
            # change 36
            size = math.factorial(m) ** r * math.factorial(r)
            check((r < 2 or m * m <= d) and (r > 1 or m * (m - 1) <= 2 * d), "Maroti range")
            check(r <= d.bit_length() and size.bit_length() <= 4 * math.isqrt(d) * (d.bit_length() + 1) ** 2,
                  "Maroti wreath order")
            nd += 1
    return cnt, nd


def run():
    bounds = ranks()
    cs = covers()
    gr = [inflated(i) for i in (4, 7, 8)]
    odd_groups()
    n, m = arithmetic()
    print("GS (a,j), b=3..12:", bounds)
    print("covers (b,mod,s,components,lifts):", cs)
    print("6T4/7/8 (order,components,products,vertices):", gr)
    print("odd primes: 5,7,11,13; exact arithmetic layer pairs:", n, "; nonnatural product cases:", m)

EDITS = [
    (16, "", " + 1"),
    (19, "2", "1"),
    (29, " + 1", ""),
    (4, "(b - 1)", "b"),
    (12, "1", "2"),
    (6, "2", "1"),
    (15, "-", "+"),
    (9, "2 * ", ""),
    (24, "j", "(j - 1)"),
    (23, "(2 ** a)", "a"),
    (6, "(2 * b * h)", "b * h"),
    (12, "u", "t"),
    (8, "2, 3, 0", "0, 3, 2"),
    (8, "2, 0", "0, 2"),
    (24, ", u", ""),
    (20, "-", "+"),
    (8, "in", "ax"),
    (8, "ax", "in"),
    (18, "", " + 1"),
    (21, " + (j - 1)", ""),
    (17, "1", "m"),
    (18, "ix[tuple(vv)]", "k"),
    (9, " + k", ""),
    (11, "a", "c"),
    (21, "i for i in range(len(adj)) if i // s == ", ""),
    (12, "+ u for y in adj[x // k] for u in range(k)", "for y in adj[x // k]"),
    (34, "+ x % k ", ""),
    (13, "(x + b) % (2 * b) for x in ", ""),
    (44, " - 1", ""),
    (24, "+ x % k ", ""),
    (10, "(1 if v // s == 0 else -1)", "1"),
    (23, "", "[:1]"),
    (7, "q", "1"),
    (15, "v", "(v + 1)"),
    (12, "b", "a"),
    (19, " ** r", ""),
    (28, "r", "(r * 1000)"),
]


def mutate():
    source = Path(__file__).read_bytes().decode("ascii").splitlines(True)
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as td:
        path = Path(td).joinpath("case.py")
        for i, (offset, before, after) in enumerate(EDITS):
            marker = "# change " + str(i)
            k = next(z for z, l in enumerate(source) if l.strip() == marker) + 1
            pos = len(source[k]) - len(source[k].lstrip()) + offset
            old = source[k]
            check(old[pos:pos + len(before)] == before, "mutation anchor")
            lines = source[:]
            lines[k] = old[:pos] + after + old[pos + len(before):]
            check(lines[k] != old, "physical mutation")
            ast.parse("".join(lines))
            path.write_bytes("".join(lines).encode("ascii"))
            res = subprocess.run([sys.executable] + flags + [str(path)], capture_output=True, timeout=90)
            ok = res.returncode == 1 and res.stdout.startswith(b"FAIL: ") and not res.stderr
            check(ok, "mutant " + str(i) + " was not cleanly rejected")
    print(str(len(EDITS)) + " physical single-line mathematical mutants rejected; stderr empty")


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        elif len(sys.argv) == 1:
            run()
        else:
            raise Fault("unexpected arguments")
    except Fault as exc:
        print("FAIL:", exc)
        sys.exit(1)
