"""Independent exact audit. No author data, precomputed orbits or witness vectors."""
import ast
import itertools as it
import math
import subprocess
import sys
import tempfile
from pathlib import Path
from functools import lru_cache


class MathFailure(Exception):
    pass


def need(test, reason):
    if not test:
        raise MathFailure(reason)


def pop(x):
    return bin(x).count("1")


def subsets(a):
    z = a
    while z:
        yield z
        z = (z - 1) & a
    yield 0


def dyn(d, u):
    return (0 in d and all((u ^ a) in d for a in d)
            and all((a | b) in d for a in d for b in d if not (a & b)))


@lru_cache(None)
def splitpairs(u):
    return tuple((a, b, a | b) for a in range(1, u) for b in subsets(u ^ a) if a < b)


def systems(n):
    # Next-Closure: generators are non-endpoint complement pairs, in ascending order.
    u = (1 << n) - 1
    m = u >> 1
    def rep(a):
        return min(a, u ^ a)
    implications = set()
    for a, b, z in splitpairs(u):
        t = frozenset((rep(a), rep(b), rep(z)))
        if len(t) == 3 and 0 not in t:
            for j in t:
                i, k = sorted(t - {j})
                implications.add((i, k, j))
    links = [[] for _ in range(m + 1)]
    for i, k, j in implications:
        links[i].append((1 << k, 1 << j))
        links[k].append((1 << i, 1 << j))
    def add(x, h):
        pending = h
        x |= h
        while pending:
            b = pending & -pending
            pending ^= b
            for first, last in links[b.bit_length() - 1]:
                if x & first and not x & last:
                    pending |= last
                    x |= last
        return x
    x = 0
    while True:
        d = frozenset(a for a in range(u + 1) if rep(a) == 0 or x & (1 << rep(a)))
        need(dyn(d, u), "direct Dynkin check")
        yield d
        for j in range(m, 0, -1):
            h = 1 << j
            if x & h:
                continue
            prefix = x & (h - 1)
            # Prefix of a closed set need not be closed; all its consequences already lie in x.
            # Reclose prefix, then add j; reject any newly forced lower attribute.
            y = 0
            p = prefix
            while p:
                b = p & -p
                p ^= b
                y = add(y, b)
            y = add(y, h)
            if y & (h - 1) == prefix:
                x = y
                break
        else:
            return


def orbit(d, n):
    # Adjacent transpositions generate S_n, with no canonical-labelling library.
    seen = {d}
    stack = [d]
    while stack:
        t = stack.pop()
        for i in range(n - 1):
            h = 1 << i
            v = frozenset(a ^ (3*h if bool(a & h) != bool(a & (2*h)) else 0) for a in t)
            if v not in seen:
                seen.add(v)
                stack.append(v)
    return seen


def rules(d, u):
    for a, b, z in splitpairs(u):
        if a in d or b in d:
            l, h = 0, 0
        elif z in d:
            l, h = 1, 1
        else:
            l, h = 0, 1
        yield a, b, z, l, h


def solve(d, n):
    # Bound consistency on intervals; branch by disjoint singleton assignments.
    # Equality and both inequalities are included. No pruning based on global counts.
    u = (1 << n) - 1
    eq = tuple(rules(d, u))
    def search(lo, hi):
        while True:
            changed = False
            for a, b, z, l, h in eq:
                for i, x, y in ((z, lo[a]+lo[b]+l, hi[a]+hi[b]+h),
                                (a, lo[z]-hi[b]-h, hi[z]-lo[b]-l),
                                (b, lo[z]-hi[a]-h, hi[z]-lo[a]-l)):
                    if x > hi[i] or y < lo[i]:
                        return
                    if x > lo[i]:
                        lo[i] = x
                        changed = True
                    if y < hi[i]:
                        hi[i] = y
                        changed = True
            if not changed:
                break
        widths = [(b-a, i) for i, (a, b) in enumerate(zip(lo, hi)) if a < b]
        if not widths:
            yield tuple(lo)
            return
        _, i = min(widths)
        for x in range(lo[i], hi[i]+1):
            left, right = lo[:], hi[:]
            left[i] = right[i] = x
            yield from search(left, right)
    yield from search([0]*(u+1), [max(0, pop(a)-1) for a in range(u+1)])


def original(g, d):
    u = len(g) - 1
    if g[0] or any(g[a] for a in range(1, u + 1) if pop(a) == 1):
        return False
    for a in range(u + 1):
        if g[u] - g[a] - g[u ^ a] != int(a not in d):
            return False
        for b in subsets(u ^ a):
            c = u ^ a ^ b
            count = int(a in d) + int(b in d) + int(c in d)
            excess = g[u] - g[a] - g[b] - g[c]
            if excess not in ((1, 2), (1,), (), (0,))[count]:
                return False
    return True


def klein(deleted):
    lab = (1, 1, 2, 2, 3, 3)
    d = set()
    for a in range(64):
        v = 0
        for j, x in enumerate(lab):
            if a & (1 << j):
                v ^= x
        if v == 0:
            d.add(a)
    if deleted:
        d -= {21, 42}
    return frozenset(d)


def parity(d, n):
    # Bit zero is the constant; coefficient of g[A] is bit A+1.
    u = (1 << n) - 1
    piv = {}
    rows = [1 << (a+1) for a in range(u+1) if pop(a) <= 1]
    for a, b, z, l, h in rules(d, u):
        if l == h:
            rows.append((1 << (a+1)) ^ (1 << (b+1)) ^ (1 << (z+1)) ^ l)
    for v in rows:
        while v > 1:
            p = v.bit_length()
            if p not in piv:
                piv[p] = v
                break
            v ^= piv[p]
        if v == 1:
            return True
    return False


def lift(d, n):
    u = (1 << n) - 1
    ld = frozenset(a for a in range(u+1) if (a & 63) in d)
    blocks = [1 << i for i in range(6)]
    blocks[0] |= u ^ 63
    emb = [sum(v for i, v in enumerate(blocks) if a & (1 << i)) for a in range(64)]
    need(emb[0] == 0 and emb[-1] == u and len(set(emb)) == 64, "embedding endpoints")
    for a in range(64):
        need((emb[a] in ld) == (a in d) and emb[63 ^ a] == (u ^ emb[a]), "embedding flags")
        for b in subsets(63 ^ a):
            need(not (emb[a] & emb[b]) and emb[a | b] == (emb[a] | emb[b]), "Boolean section")
    need(dyn(ld, u), "lift Dynkin")
    return ld


def floors(n, bound):
    # Last residue is forced by the total; enumerates with labels, no symmetry.
    u = (1 << n) - 1
    first = {}
    for q in range(1, bound+1):
        for parts in it.product(range(q), repeat=n-1):
            v = parts + ((-sum(parts)) % q,)
            sums = [0]*(u+1)
            for a in range(1, u+1):
                bit = a & -a
                sums[a] = sums[a ^ bit]+v[bit.bit_length()-1]
            g = tuple(t // q for t in sums)
            if g not in first:
                first[g] = (q, v)
    return first


def row(x, n):
    return [(x >> j) & 1 for j in range(n)]


def classical(d, n):
    # Integer row/column Euclidean reduction to any diagonal, NOT the manuscript minor search.
    # Simultaneous unimodular column operations move outside rows into the same basis.
    a = [row(i, n) for i in sorted(d)]
    t = [row(i, n) for i in range(1 << n) if i not in d]
    h = 0
    while h < n:
        sel = [(abs(r[j]), i, j) for i, r in enumerate(a) if i >= h for j in range(h, n) if r[j]]
        if not sel:
            break
        _, i, j = min(sel)
        a[i], a[h] = a[h], a[i]
        for r in a + t:
            r[h], r[j] = r[j], r[h]
        # A nonzero remainder forces a strict descent at the next pivot selection.
        for i in range(h+1, len(a)):
            q = a[i][h] // a[h][h]
            a[i] = [x-q*y for x, y in zip(a[i], a[h])]
        for j in range(h+1, n):
            q = a[h][j] // a[h][h]
            for r in a + t:
                r[j] -= q*r[h]
        if all(r[h] == 0 for r in a[h+1:]) and not any(a[h][h+1:]):
            h += 1
    diag = [abs(a[i][i]) for i in range(h)]
    need(all(not x for i, r in enumerate(a) for j, x in enumerate(r) if i != j), "diagonal")
    q = math.lcm(1, *diag)
    fixed = [v[:h] for v in t if not any(v[h:])]
    for p in it.product(*(range(b) for b in diag)):
        w = [v*(q//b) for v, b in zip(p, diag)]
        if all(sum(x*y for x, y in zip(v, w)) % q for v in fixed):
            return True
    return False


def run(cert=False):
    counts = (1, 2, 5, 19, 137, 3708)
    orbits = (1, 2, 3, 7, 13, 63)
    caps = (1, 2, 3, 5, 9)
    fn = (1, 2, 6, 44, 1100)
    for n in range(1, 7):
        allsets = list(systems(n))
        todo = set(allsets)
        need(len(todo) == len(allsets) == counts[n-1], "enumeration " + str(n))
        num = 0
        bytype = [0, 0, 0]
        byorbit = [0, 0, 0]
        targets = set()
        if n < 6:
            algebraic = floors(n, caps[n-1])
        while todo:
            d = min(todo, key=lambda s: tuple(sorted(s)))
            orb = orbit(d, n)
            need(orb <= todo, "orbit partition")
            todo -= orb
            num += 1
            gen = solve(d, n)
            first = next(gen, None)
            cl = classical(d, n)
            bad = parity(d, n)
            need(not (bad and first is not None), "parity versus existence")
            if first is None:
                need(n == 6 and bad and not cl, "negative consistency")
                need(klein(False) in orb or klein(True) in orb, "negative identity")
                need(len(orb) == (15 if klein(False) in orb else 60), "negative multiplicity")
                idx = 2
            else:
                need(original(first, d), "original V axioms")
                idx = 0 if cl else 1
                if n < 6:
                    sol = list(it.chain([first], gen))
                    need(len(sol) == len(set(sol)), "enumeration duplicates")
                    need(all(original(g, d) and g in algebraic for g in sol), "exact classical witness")
                    targets.add((d, len(sol)*len(orb)))
            if cert and n == 6:
                ds = ",".join(str(x) for x in sorted(d))
                fs = "-" if first is None else ",".join(str(-x) for x in first)
                print("CERT", ds, len(orb), idx, fs)
            bytype[idx] += len(orb)
            byorbit[idx] += 1
        need(num == orbits[n-1], "orbit count")
        if n < 6:
            total = sum(w for d, w in targets)
            need(total == len(algebraic) == fn[n-1] and bytype[0] == counts[n-1], "small functions")
            print("n", n, "systems", len(allsets), "orbits", num, "functions", total, "qmax", caps[n-1])
        else:
            need(bytype == [2321, 1312, 75] and byorbit == [47, 14, 2], "trichotomy")
            print("n 6 systems", len(allsets), "orbits", num, "labelled", bytype, "unlabelled", byorbit)
    for n in (7, 8):
        for deleted in (False, True):
            need(parity(lift(klein(deleted), n), n), "lift parity inconsistency")
        print("n", n, "both lifts inconsistent modulo two")


MUTATIONS = [
    ("return bin(x).count(\"1\")",
     "return bin(x).count(\"0\")"),
    ("z = (z - 1) & a",
     "z = (z - 1) & (a >> 1)"),
    ("yield 0",
     "yield a"),
    ("(u ^ a) in d",
     "a in d"),
    ("if not (a & b)",
     "if (a & b)"),
    ("if a < b)",
     "if a > b)"),
    ("return min(a, u ^ a)",
     "return min(a, (u ^ a) >> 1)"),
    ("if len(t) == 3 and 0 not in t:",
     "if len(t) == 3 and 0 in t:"),
    ("links[k].append((1 << i, 1 << j))",
     "links[k].append((1 << i, 1 << k))"),
    ("if x & first and not x & last:",
     "if not x & first and not x & last:"),
    ("for j in range(m, 0, -1):",
     "for j in range(m-1, 0, -1):"),
    ("if y & (h - 1) == prefix:",
     "if (y & (h - 1)) != prefix:"),
    ("for i in range(n - 1):",
     "for i in range(n - 2):"),
    ("bool(a & (2*h))",
     "bool(a & h)"),
    ("if a in d or b in d:",
     "if a in d and b in d:"),
    ("l, h = 0, 0",
     "l, h = 0, 1"),
    ("l, h = 1, 1",
     "l, h = 0, 0"),
    ("l, h = 0, 1",
     "l, h = 1, 1"),
    ("hi[a]+hi[b]+h",
     "hi[a]+hi[b]+l"),
    ("hi[z]-lo[b]-l",
     "hi[z]-hi[b]-l"),
    ("hi[z]-lo[a]-l",
     "hi[z]-hi[a]-l"),
    ("lo[z]-hi[b]-h",
     "lo[z]-hi[b]-l"),
    ("range(lo[i], hi[i]+1)",
     "range(lo[i], hi[i])"),
    ("max(0, pop(a)-1)",
     "max(0, pop(a)-2)"),
    ("!= int(a not in d)",
     "!= int(a in d)"),
    ("c = u ^ a ^ b",
     "c = u ^ a"),
    ("excess = g[u] - g[a] - g[b] - g[c]",
     "excess = g[u] - g[a] - g[b] + g[c]"),
    ("((1, 2), (1,), (), (0,))[count]",
     "((1,), (1,), (), (0,))[count]"),
    ("lab = (1, 1, 2, 2, 3, 3)",
     "lab = (1, 1, 2, 3, 2, 3)"),
    ("d -= {21, 42}",
     "d -= {21, 41}"),
    ("if l == h:",
     "if l != h:"),
    (" ^ (1 << (z+1)) ^ l)",
     " ^ (1 << (z+1)))"),
    ("(a & 63) in d",
     "(a & 62) in d"),
    ("blocks[0] |= u ^ 63",
     "blocks[0] |= u ^ 61"),
    ("range(1, bound+1):",
     "range(1, bound):"),
    ("((-sum(parts)) % q,)",
     "((sum(parts)) % q,)"),
    ("t // q for t in sums",
     "(t+q-1) // q for t in sums"),
    ("[(x >> j) & 1 for j in range(n)]",
     "[(x >> (n-1-j)) & 0 for j in range(n)]"),
    ("fixed = [v[:h] for v in t if not any(v[h:])]",
     "fixed = [v[:h] for v in t]"),
    ("% q for v in fixed)",
     "% q == 0 for v in fixed)"),
]

def probes():
    u = 7
    universe = set(range(8))
    def reference(x):
        if 0 not in x or u not in x:
            return False
        for a in x:
            if u-a not in x:
                return False
            if any(a+b not in x for b in x if not a & b):
                return False
        return True
    expected = set()
    for mask in range(256):
        d = frozenset(a for a in universe if (mask >> a) & 1)
        z = reference(d)
        need(dyn(d, u) == z, "three point direct closure")
        if z:
            expected.add(d)
    for a in range(32):
        v = list(subsets(a))
        need(len(v) == len(set(v)) and set(v) == {b for b in range(32) if a | b == a}, "subsets")
        need(pop(a) == sum((a >> i) & 1 for i in range(5)), "cardinality")
    eq = {(a, b, a+b) for a in range(8) for b in range(a+1, 8) if a and not a & b}
    need(set(splitpairs(7)) == eq, "unordered disjoint pairs")
    need(set(systems(3)) == expected and len(list(systems(4))) == 19, "closed set traversal")
    for d in expected:
        o = orbit(d, 3)
        exp = set()
        for perm in it.permutations((1, 2, 4)):
            exp.add(frozenset(sum(t for j, t in enumerate(perm) if a & (1 << j)) for a in d))
        need(o == exp, "adjacent generators")
    d = klein(False)
    e = klein(True)
    pair = {3, 12, 48}
    trans = {a for a in range(64) if all(pop(a & b) == 1 for b in pair)}
    base = {a for a in range(64) if all((a & b) in (0, b) for b in pair)}
    need(d == base | trans and e == d - {21, 42}, "matched triples")
    need(all(parity(x, 6) and not classical(x, 6) for x in (d, e)), "two negative instances")
    for test in (e, d):
        for n in (7, 8):
            ld = lift(test, n)
            want = {a + 64*j for a in test for j in range(1 << (n-6))}
            need(ld == want and parity(ld, n), "inflated parity")
    for n in (1, 2, 3, 4):
        alg = floors(n, (1, 2, 3, 5)[n-1])
        ref = {}
        u = (1 << n)-1
        for g, (q, v) in alg.items():
            sums = [sum(w for j, w in enumerate(v) if a & (1 << j)) for a in range(u+1)]
            need(sum(v) % q == 0 and all(0 <= x < q for x in v), "normalized weights")
            need(g == tuple(s//q for s in sums), "floor representation")
            d = frozenset(a for a in range(u+1) if not sums[a] % q)
            ref.setdefault(d, set()).add(g)
            need(original(g, d), "direct axioms on rational witness")
        need(len(alg) == (1, 2, 6, 44)[n-1], "rational arrangement cells")
        for d in systems(n):
            sols = list(solve(d, n))
            need(len(sols) == len(set(sols)) and set(sols) == ref.get(d), "independent interval search")
            need(classical(d, n) and not parity(d, n), "small torus/linear systems")
            for a, b, z, l, h in rules(d, u):
                exp = (0, 0) if a in d or b in d else ((1, 1) if z in d else (0, 1))
                need((l, h) == exp and a+b == z, "defect bounds")
        # Both positive and negative tests of the acceptance predicate, including endpoints.
        full = frozenset(range(u+1))
        need(original((0,)*(u+1), full), "zero weight")
        for i in range(u+1):
            g = tuple(int(a == i) for a in range(u+1))
            need(not original(g, full), "corrupted zero weight")


def mutation_audit():
    path = Path(__file__)
    raw = path.read_bytes()
    source = raw.decode("ascii")
    need(not raw.startswith(b"#!") and b"\r" not in raw and raw.endswith(b"\n"), "source format")
    need(max(map(len, source.splitlines())) <= 115, "line width")
    tree = ast.parse(source)
    need(not any(isinstance(z, (ast.Div, ast.Assert)) for z in ast.walk(tree)), "source AST")
    body, sep, rest = source.partition("\nMUTATIONS = [")
    need(bool(sep), "mutation table separator")
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp, "physical.py")
        for number, (old, new) in enumerate(MUTATIONS, 1):
            need(body.count(old) == 1 and "\n" not in old+new, "unique physical site " + str(number))
            changed = body.replace(old, new)
            p.write_bytes((changed+sep+rest).encode("ascii"))
            flags = ["-O"] if sys.flags.optimize else []
            proc = subprocess.run([sys.executable, "-B", "-S"] + flags + [str(p), "--probe"],
                                  capture_output=True, timeout=45)
            need(proc.returncode == 43 and proc.stdout.startswith(b"MATH_FAILURE:") and not proc.stderr,
                 "mutation survived/non-mathematical crash " + str(number) + " " + str(proc.stderr[:200]))
    print("physical mutations killed", len(MUTATIONS), "by exact arithmetic or combinatorial checks")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] == ["--probe"]:
        probes()
        return
    need(sys.argv[1:] in ([], ["--certificates"]), "command")
    probes()
    run(bool(sys.argv[1:]))
    mutation_audit()


if __name__ == "__main__":
    try:
        main()
    except MathFailure as exc:
        print("MATH_FAILURE:", exc)
        sys.exit(43)

