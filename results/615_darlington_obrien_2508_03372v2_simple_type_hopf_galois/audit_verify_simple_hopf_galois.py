"""Independent finite-group checks; run with CPython 3.9+ -B -S, optionally -O or --mutate."""
import ast
import collections
import itertools
import os
import subprocess
import sys
import tempfile


def check(test, label):
    if not test:
        raise ValueError("AUDIT: " + label)


def comp(a, b):
    return tuple(a[i] for i in b)


def sign(p):
    return sum(x > y for i, x in enumerate(p) for y in p[i + 1:]) % 2


def gl():
    result = {}
    for a, b, c, d in itertools.product(range(7), repeat=4):
        det = (a * d - b * c) % 7
        if not det:
            continue
        p = []
        for x in range(8):
            top = a if x == 7 else a * x + b
            bot = c if x == 7 else c * x + d
            p.append(7 if bot % 7 == 0 else top * pow(bot, -1, 7) % 7)
        key = tuple(p)
        value = det not in (1, 2, 4)
        check(result.get(key, value) == value, "determinant mod squares")
        result[key] = value
    return result


def table(ps):
    ix = {p: i for i, p in enumerate(ps)}
    return [[ix[comp(a, b)] for b in ps] for a in ps]


def closure(t, gens):
    seen = {0}
    q = [0]
    for x in q:
        for g in gens:
            y = t[x][g]
            if y not in seen:
                seen.add(y)
                q.append(y)
    return frozenset(seen)


def generators(t, h):
    gs = []
    got = {0}
    for x in sorted(h):
        if x not in got:
            gs.append(x)
            got = closure(t, gs)
    return gs


class Group:
    def __init__(self, t):
        self.t = t
        self.all = frozenset(range(len(t)))
        self.inv = [r.index(0) for r in t]
        self.con = [[t[t[z][x]][self.inv[z]] for x in range(len(t))] for z in range(len(t))]

    def conj(self, h, z):
        return frozenset(self.con[z][x] for x in h)

    def lattice(self):
        # Extend one representative per conjugacy class by every generator modulo right cosets Hx.
        one = frozenset([0])
        self.gens = {one: ()}
        self.reps = []
        todo = [one]
        for h in todo:
            self.reps.append(h)
            rem = set(self.all - h)
            while rem:
                x = min(rem)
                rem.difference_update(self.t[y][x] for y in h)
                new = self.gens[h] + (x,)
                over = closure(self.t, new)
                if over not in self.gens:
                    todo.append(over)
                    for z in self.all:
                        c = self.conj(over, z)
                        if c not in self.gens:
                            self.gens[c] = tuple(self.con[z][v] for v in new)


class Quot:
    def __init__(self, g, a, u):
        self.rep = []
        self.q = {}
        for x in sorted(a):
            if x not in self.q:
                k = len(self.rep)
                self.rep.append(x)
                for y in u:
                    self.q[g.t[x][y]] = k
        self.t = [[self.q[g.t[x][y]] for y in self.rep] for x in self.rep]
        self.size = len(self.rep)
        self.orders = []
        for i in range(self.size):
            j, n = i, 1
            while j:
                j, n = self.t[j][i], n + 1
            self.orders.append(n)
        cnt = collections.Counter(self.orders)
        pref = sorted(range(1, self.size), key=lambda j: (cnt[self.orders[j]], -self.orders[j], j))
        gs = []
        known = {0}
        for i in pref:
            if i not in known:
                gs.append(i)
                known = closure(self.t, gs)
        if len(gs) > 2 and self.size >= 24:
            for i in pref:
                if len(closure(self.t, [gs[0], i])) == self.size:
                    gs = [gs[0], i]
                    break
        self.gs = gs


def isos(a, b, outer_a, outer_b):
    if sorted(a.orders) != sorted(b.orders):
        return
    targets = [[j for j in range(b.size) if b.orders[j] == a.orders[i]
                and outer_b[j] == outer_a[i]] for i in a.gs]
    # A Cayley spanning tree propagates all images; remaining edges certify relators.
    todo, seen, tree, rest = [0], {0}, [], []
    for i in todo:
        for v, g in enumerate(a.gs):
            k = a.t[i][g]
            if k not in seen:
                tree.append((i, v, k))
                seen.add(k)
                todo.append(k)
            else:
                rest.append((i, v, k))
    for choices in itertools.product(*targets):
        phi = [-1] * a.size
        phi[0] = 0
        used = {0}
        for i, v, k in tree:
            y = b.t[phi[i]][choices[v]]
            if y in used:
                break
            phi[k] = y
            used.add(y)
        else:
            if all(b.t[phi[i]][choices[v]] == phi[k] for i, v, k in rest):
                yield tuple(phi)


def orbit(gs, n):
    todo, seen = [0], {0}
    for i in todo:
        for p in gs:
            k = p[i]
            if k not in seen:
                todo.append(k)
                seen.add(k)
    return frozenset(seen)


def principal(gs, n, x):
    # Incremental congruence closure: only successful merges generate new generator images.
    parent = list(range(n))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    todo = [(0, x)]
    while todo:
        i, j = todo.pop()
        a, b = root(i), root(j)
        if a != b:
            parent[b] = a
            todo.extend((p[i], p[j]) for p in gs)
    return tuple(root(j) for j in range(n))


def preserves(p, cells):
    seen = {}
    for i, k in enumerate(cells):
        v = cells[p[i]]
        if seen.setdefault(k, v) != v:
            return False
    return True


def blocktest(gs, rg, n, stable):
    # Compare the actual right-action partition test to subgroup-image membership for each principal relation.
    check(len(orbit(gs, n)) == n, "candidate orbit")
    for x in range(1, n):
        cells = principal(gs, n, x)
        b = frozenset(i for i in range(n) if cells[i] == cells[0])
        possible = b in stable
        right = all(preserves(p, cells) for p in rg)
        check(possible == right, "image versus partition action")
        if not possible:
            return False
    return True

def run_simple(name, oc, expected):
    ps = sorted(oc)
    g = Group(table(ps))
    ts = [i for i, p in enumerate(ps) if not oc[p]]
    t = frozenset(ts)
    n = len(t)
    ix = {x: i for i, x in enumerate(ts)}
    g.lattice()
    gg = g.gens[t]
    base = [ix[z] for z in gg]
    one = frozenset([0])
    central = [i for i in g.all if all(g.con[i][x] == x for x in gg)]
    check(central == [0], "centralizer in X")

    def act(a, b):
        return bytes(ix[g.t[g.t[a][x]][g.inv[b]]] for x in ts)

    # Distinct faithful images and exact inverse using u=m(1), the second automorphism, and pair parity.
    hol = set()
    rg = [act(0, z) for z in gg]
    for a in g.all:
        for b in g.all:
            if (a in t) == (b in t):
                p = act(a, b)
                u = ts[p[0]]
                check(g.t[u][b] == a, "fibre inverse")
                check(all(ts[p[k]] == g.t[g.con[a][x]][u] for k, x in zip(base, gg)), "left coordinates")
                check(all(ts[p[k]] == g.t[u][g.con[b][x]] for k, x in zip(base, gg)), "right coordinates")
                hol.add(p)
    check(len(hol) == n * len(ps), "holomorph order")
    del hol
    qcache = {}
    scache = {}
    ncache = {}
    permcache = {}

    def quot(a, u):
        if (a, u) not in qcache:
            qcache[a, u] = Quot(g, a, u)
        return qcache[a, u]

    def normals(a):
        if a not in ncache:
            ncache[a] = [h for h in g.gens if h <= t and h <= a
                         and all(g.conj(h, z) == h for z in g.gens[a])]
        return ncache[a]

    def stable(a):
        if a not in scache:
            scache[a] = {frozenset(ix[x] for x in h) for h in g.gens if h <= t
                         and all(g.conj(h, z) == h for z in g.gens[a])}
        return scache[a]

    def perm(a, b):
        if (a, b) not in permcache:
            permcache[a, b] = act(a, b)
        return permcache[a, b]

    qt = quot(t, one)
    z = [False] * n
    na = sum(1 for _ in isos(qt, qt, z, z))
    check(na == len(ps), "Aut(T) via independent generator images")
    counts = [0] * 4
    for a in g.reps:
        norm = [z for z in g.all if g.conj(a, z) == a]
        wa = len(ps) // len(norm)
        gone = set()
        for b in g.gens:
            if b in gone or (a <= t) != (b <= t):
                continue
            overlap = a & b
            size = len(a) * len(b)
            if size != len(overlap) * (n if a <= t else 2 * n):
                continue
            orb = {g.conj(b, z) for z in norm}
            gone.update(orb)
            weight = wa * len(orb)
            for u in normals(a):
                k = len(a) // len(u)
                if size % (k * n):
                    continue
                qa = quot(a, u)
                for v in normals(b):
                    if len(v) * k != len(b):
                        continue
                    qb = quot(b, v)
                    oa = [x not in t for x in qa.rep]
                    ob = [x not in t for x in qb.rep]
                    for f in isos(qa, qb, oa, ob):
                        stab = sum(f[qa.q[x]] == qb.q[x] for x in overlap)
                        if size != n * k * stab:
                            continue
                        pairs = [(0, x) for x in g.gens[v]]
                        pairs += [(x, qb.rep[f[qa.q[x]]]) for x in g.gens[a]]
                        gs = [perm(x, y) for x, y in pairs]
                        sur = blocktest(gs, rg, n, stable(a))
                        ac = v == t
                        counts[2 * int(ac) + int(sur)] += weight
    summary = (len(ps), n * len(ps), len(g.gens), sum(counts), tuple(counts))
    check(summary == expected, name + " independent totals: " + str(summary))
    return name + " X,Hol,sub(X),trans,(neither,sur-only,AC-only,both)=" + str(summary)


def small(label, ps):
    ps = sorted(ps)
    g = Group(table(ps))
    g.lattice()
    n = len(ps)
    tg = g.gens[g.all]
    left = [tuple(g.t[z]) for z in tg]
    right = [tuple(g.t[x][g.inv[z]] for x in range(n)) for z in tg]
    trials = set()
    # M=L R(H); fixed partitions can be enumerated independently as left coset partitions of T.
    for h in g.gens:
        sg = g.gens[h]
        gs = left + [tuple(g.t[x][g.inv[z]] for x in range(n)) for z in sg]
        pg = {tuple(range(n))}
        frontier = list(pg)
        for x in frontier:
            for y in gs:
                m = comp(x, y)
                if m not in pg:
                    pg.add(m)
                    frontier.append(m)
        ac = all(p in pg for p in right)
        fixed = {b for b in g.gens if all(g.conj(b, z) == b for z in tg)}
        partitions = []
        for b in g.gens:
            cells = tuple(min(g.t[i][j] for j in b) for i in range(n))
            if all(preserves(p, cells) for p in gs):
                partitions.append((b, cells))
        for b, cells in partitions:
            check((b in fixed) == all(preserves(p, cells) for p in right), "small Lemma 1")
        bij = len(fixed) == len(partitions)
        check(bij == blocktest(gs, right, n, fixed), "small independent interval count")
        trials.add((ac, bij))
    if label == "C4":
        # In additive exponent coordinates a regular Klein four is generated by x+2 and 1-x.
        shift, refl = (2, 3, 0, 1), (1, 0, 3, 2)
        klein = {tuple(range(4)), shift, refl, comp(shift, refl)}
        cyclic = (3, 0, 1, 2)
        sub = {frozenset([0]), frozenset([0, 2]), frozenset(range(4))}
        check(len(orbit([shift, refl], 4)) == 4 and cyclic not in klein, "Klein regular non-AC")
        check(not blocktest([shift, refl], [cyclic], 4, sub), "Klein non-surjective")
        trials.add((False, False))
    check((True, True) in trials, "small positive")
    if label == "S3":
        check((False, True) in trials and (False, False) in trials, "simple hypothesis essential")
    return label + ":" + ",".join(str(int(a)) + str(int(b)) for a, b in sorted(trials))


def previous():
    s3 = list(itertools.permutations(range(3)))
    a4 = [p for p in itertools.permutations(range(4)) if not sign(p)]
    c4 = [tuple((i + k) % 4 for i in range(4)) for k in range(4)]
    d8 = c4 + [tuple((k - i) % 4 for i in range(4)) for k in range(4)]
    return "; ".join(small(s, p) for s, p in [("S3", s3), ("A4", a4), ("C4", c4), ("D8", d8)])

MUTATIONS = (
    ("tuple(a[i] for i in b)", "tuple(b[i] for i in a)"),
    ("sum(x > y for i", "sum(x < y for i"),
    ("(a * d - b * c) % 7", "(a * d + b * c) % 7"),
    ("else top * pow(bot, -1, 7)", "else top * bot"),
    ("det not in (1, 2, 4)", "det not in (1, 3, 4)"),
    ("ix[comp(a, b)]", "ix[comp(b, a)]"),
    ("y = t[x][g]", "y = t[g][g]"),
    ("[t[t[z][x]][self.inv[z]]", "[t[t[x][z]][self.inv[z]]"),
    ("for y in u:", "for y in (0,):"),
    ("self.q[g.t[x][y]] = k", "self.q[g.t[y][y]] = k"),
    ("self.q[g.t[x][y]] for y", "self.q[g.t[y][x]] for y"),
    ("if sorted(a.orders) != sorted(b.orders):", "if a.size > 1:"),
    ("b.orders[j] == a.orders[i]", "j == 0"),
    ("outer_b[j] == outer_a[i]", "outer_b[j] != outer_a[i]"),
    ("if y in used:", "if y not in used:"),
    ("== phi[k] for i, v, k in rest", "!= phi[k] for i, v, k in rest"),
    ("todo = [(0, x)]", "todo = [(0, 0)]"),
    ("todo.extend((p[i], p[j])", "todo.extend((p[i], p[i])"),
    ("v = cells[p[i]]", "v = cells[i]"),
    ("if not possible:", "if possible:"),
    ("g.t[g.t[a][x]][g.inv[b]]", "g.t[g.t[a][x]][b]"),
    ("(a in t) == (b in t)", "(a in t) and (b in t)"),
    ("g.t[u][b] == a", "g.t[b][u] == a"),
    ("g.t[g.con[a][x]][u]", "g.t[u][g.con[a][x]]"),
    ("g.t[u][g.con[b][x]]", "g.t[g.con[b][x]][u]"),
    ("g.conj(h, z) == h for z in g.gens[a])}", "g.conj(h, z) == h for z in g.all)}"),
    ("if size != len(overlap) *", "if size == len(overlap) *"),
    ("weight = wa * len(orb)", "weight = len(orb)"),
    ("k = len(a) // len(u)", "k = len(a)"),
    ("if len(v) * k != len(b):", "if len(v) != len(b):"),
    ("f[qa.q[x]] == qb.q[x] for x in overlap", "x != 0 and f[qa.q[x]] == qb.q[x] for x in overlap"),
    ("if size != n * k * stab:", "if size != n * k:"),
    ("ac = v == t", "ac = u == t"),
    ("+= weight", "+= 1"),
    ("min(g.t[i][j] for j in b)", "min(g.t[j][i] for j in b)"),
    ("b in fixed) == all(preserves", "b not in fixed) == all(preserves"),
)


def smoke():
    p, q = (1, 0, 2), (0, 2, 1)
    check(comp(p, q) == (1, 2, 0), "permutation multiplication")
    check(sign(p) == 1 and sign((0, 1, 2)) == 0, "parity")
    ps = sorted(itertools.permutations(range(3)))
    t = table(ps)
    check(t[ps.index(p)][ps.index(q)] == ps.index((1, 2, 0)), "table convention")
    g = Group(t)
    g.lattice()
    check(len(g.gens) == 6 and len(g.reps) == 4, "S3 lattice")
    check(g.con[ps.index(q)][ps.index(p)] == ps.index((2, 1, 0)), "conjugation")
    a = Quot(g, g.all, frozenset([0]))
    check(a.t == t and sorted(a.orders) == [1, 2, 2, 2, 3, 3], "regular quotient")
    aut = set(isos(a, a, [0] * 6, [0] * 6))
    check(len(aut) == 6, "S3 automorphisms")
    cyc = frozenset(i for i, p in enumerate(ps) if not sign(p))
    aq = Quot(g, g.all, cyc)
    check(aq.size == 2 and aq.t == [[0, 1], [1, 0]], "sign quotient")
    check(len(gl()) == 336, "PGL2(7)")
    ctx = gl()
    check(ctx[(1, 2, 3, 4, 5, 6, 0, 7)] == 0, "translation square class")
    check(ctx[(0, 3, 6, 2, 5, 1, 4, 7)] == 1, "dilation nonsquare")
    check(closure(t, [ps.index(p), ps.index(q)]) == g.all, "two generators")
    c = principal([(1, 2, 3, 0)], 4, 2)
    check(c[0] == c[2] and c[1] == c[3] and c[0] != c[1], "principal congruence")
    check(not preserves((1, 0, 2, 3), c), "partition violation")


def mutate():
    data = open(__file__, "rb").read().decode("ascii")
    head, end = data.split("\nMUTATIONS = ", 1)
    killed = 0
    for i, (old, new) in enumerate(MUTATIONS):
        check(head.count(old) == 1, "mutation anchor " + str(i + 1))
        body = head.replace(old, new) + "\nMUTATIONS = " + end
        check(sum(x != y for x, y in zip(data.splitlines(), body.splitlines())) == 1, "physical change")
        compile(body, "<physical mutant>", "exec")
        with tempfile.TemporaryDirectory(prefix="blind_hopf_") as td:
            path = os.path.join(td, "mutant.py")
            with open(path, "wb") as out:
                out.write(body.encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [path]
            r = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=180)
        check(r.returncode != 0 and not r.stdout.endswith(b"VERIFIED\n"), "survivor " + str(i + 1))
        killed += 1
    print("Math one-line mutants killed in fresh full-verifier processes: %d/%d" % (killed, len(MUTATIONS)))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    data = open(__file__, "rb").read()
    check(data.decode("ascii").encode("ascii") == data and b"\r" not in data, "ASCII/LF")
    check(max(map(len, data.splitlines())) <= 115, "line width")
    check(not any(isinstance(x, (ast.Div, ast.Assert)) for x in ast.walk(ast.parse(data))), "language")
    if sys.argv[1:] == ["--mutate"]:
        mutate()
        return
    check(not sys.argv[1:], "unexpected arguments")
    smoke()
    print(previous())
    oc = {p: sign(p) for p in itertools.permutations(range(5))}
    print(run_simple("A5", oc, (120, 7200, 156, 850, (694, 0, 0, 156))))
    print(run_simple("PSL2(7)", gl(), (336, 56448, 413, 2280, (1867, 0, 0, 413))))
    print("VERIFIED")


if __name__ == "__main__":
    main()
