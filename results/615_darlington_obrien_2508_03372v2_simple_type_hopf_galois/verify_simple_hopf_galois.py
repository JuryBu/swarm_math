"""Direct finite tests in the left-regular convention. Pure Python, no input files."""
import hashlib
import itertools
import os
import subprocess
import sys
import tempfile
from collections import Counter
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(condition, tag):
    if not condition:
        raise ValueError("failed: " + tag)


def closure(t, gens):
    queue = [0]
    seen = {0}
    for a in queue:
        for g in gens:
            z = t[a][g]
            if z not in seen:
                queue.append(z)
                seen.add(z)
    return frozenset(seen)


def generators(t, h):
    gs = []
    s = {0}
    for a in sorted(h):
        if a not in s:
            gs.append(a)
            s = closure(t, gs)
    return tuple(gs)


def model(n):
    ps = {}
    if n == 60:
        for p in itertools.permutations(range(5)):
            ps[p] = sum(a > b for i, a in enumerate(p) for b in p[i + 1:]) % 2
    else:
        for a, b, c, d in itertools.product(range(7), repeat=4):
            det = (a * d - b * c) % 7
            if not det:
                continue
            p = []
            for x in range(8):
                top = a if x == 7 else a * x + b
                bot = c if x == 7 else c * x + d
                p.append(7 if bot % 7 == 0 else top * pow(bot, -1, 7) % 7)
            ps[tuple(p)] = int(det not in (1, 2, 4))
    perms = sorted(ps, key=lambda p: (ps[p], p))
    need(len(set(perms)) == 2 * n and sum(ps.values()) == n, "automorphism model size")
    idx = {p: i for i, p in enumerate(perms)}
    t = [[idx[tuple(p[x] for x in q)] for q in perms] for p in perms]
    inv = [line.index(0) for line in t]
    need(t[0] == list(range(2 * n)) and all(row[i] == 0 for row, i in zip(t, inv)), "identity/inverse")
    return t, inv


def projections(t, inv, n):
    cc = [[t[t[a][x]][inv[a]] for x in range(2 * n)] for a in range(2 * n)]
    one = frozenset({0})
    allsubs = {one}
    reps = [(one, (), 1)]
    for h, gs, unused in reps:
        rest = set(range(2 * n)) - h
        while rest:
            x = min(rest)
            rest.difference_update(t[i][x] for i in h)
            k = closure(t, gs + (x,))
            if k in allsubs:
                continue
            orbit = {frozenset(row[i] for i in k) for row in cc[:n]}
            allsubs.update(orbit)
            reps.append((k, generators(t, k), len(orbit)))
    return allsubs, reps, cc


class Quot:
    def __init__(self, t, group, kernel):
        self.kernel = kernel
        self.kgens = generators(t, kernel)
        f = {}
        rs = []
        for a in sorted(group):
            if a in f:
                continue
            k = len(rs)
            rs.append(a)
            for b in kernel:
                f[t[a][b]] = k
        self.f = f
        self.rs = rs
        self.t = [[f[t[a][b]] for b in rs] for a in rs]
        self.ord = []
        for a in range(len(rs)):
            x = a
            count = 1
            while x:
                x = self.t[x][a]
                count += 1
            self.ord.append(count)
        self.sig = tuple(sorted(self.ord))
        self.gs = []
        s = {0}
        for a in sorted(range(len(rs)), key=lambda i: -self.ord[i]):
            if a not in s:
                self.gs.append(a)
                s = closure(self.t, self.gs)


def isos(q, r):
    if q.sig != r.sig:
        return
    dn = len(q.rs)
    choices = [[i for i, j in enumerate(r.ord) if j == q.ord[a]] for a in q.gs]
    for images in itertools.product(*choices):
        f = [-1] * dn
        f[0] = 0
        seen = {0}
        queue = [0]
        bad = False
        for a in queue:
            for g, h in zip(q.gs, images):
                b, v = q.t[a][g], r.t[f[a]][h]
                if f[b] != -1:
                    if f[b] != v:
                        bad = True
                        break
                elif v in seen:
                    bad = True
                    break
                else:
                    f[b] = v
                    queue.append(b)
                    seen.add(v)
            if bad:
                break
        if not bad:
            need(len(seen) == dn, "quotient epimorphism")
            yield f


def principal(perms, x, n):
    parent = list(range(n))

    def root(a):
        while a != parent[a]:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    queue = [(0, x)]
    for a, b in queue:
        i, j = root(a), root(b)
        if i == j:
            continue
        parent[i] = j
        for p in perms:
            queue.append((p[a], p[b]))
    z = root(0)
    return frozenset(i for i in range(n) if root(i) == z)


def run(n, quick, listing=False):
    t, inv = model(n)
    subs, reps, cc = projections(t, inv, n)
    N = frozenset(range(n))
    subn = {h for h in subs if h <= N}
    need(len(subn) == {60: 59, 168: 179}[n], "subgroup lattice N")
    need(len(subs) == sum(m for h, g, m in reps), "projection orbits")
    need(all(not any({0} < h < N and all(frozenset(cc[i][a] for a in h) == h for i in gg)
                     for h in subn) for gg in [generators(t, N)]), "simple")
    nside = [p for p in reps if p[0] == N][0]
    sg = nside[1]

    @lru_cache(None)
    def perm(a, b):
        return tuple(t[t[a][x]][inv[b]] for x in range(n))

    need(all(perm(g, 0)[0] == g and perm(0, g)[0] == inv[g] for g in range(n)), "handedness")
    def test(gens, stable):
        pp = [perm(a, b) for a, b in gens]
        done = set()
        for x in range(1, n):
            if x in done:
                continue
            block = principal(pp, x, n)
            if block not in stable:
                return False
            done.add(x)
            for p in pp:
                if p[0] == 0:
                    done.add(p[x])
        return True

    stable_left = {h for h in subn if all(frozenset(cc[i][a] for a in h) == h for i in sg)}
    need(len(stable_left) == 2, "normal subgroups")
    need(test([(0, i) for i in sg], subn), "right regular")
    need(not test([(i, 0) for i in sg], stable_left), "left regular")
    need(test([(0, i) for i in sg] + [(i, 0) for i in sg], stable_left), "diagonal action")
    if quick:
        return len(subs), len(reps)
    prep = []
    for a, ag, size in reps:
        nq = []
        for k in subs:
            if k <= a and k <= N and all(frozenset(cc[i][v] for v in k) == k for i in ag):
                nq.append(Quot(t, a, k))
        stable = {h for h in subn if all(frozenset(cc[i][v] for v in h) == h for i in ag)}
        prep.append((a, ag, size, nq, stable))
    @lru_cache(None)
    def transporters(side):
        orbit = {}
        for i in range(n):
            orbit.setdefault(frozenset(cc[i][x] for x in side), i)
        return tuple(orbit.values())

    printed = set()

    def emit(a, b, q, r, f, gens, order, ac, bc):
        fibers = {}
        for y in b:
            fibers.setdefault(r.f[y], []).append(y)
        pairs = [(x, y) for x in a for y in fibers[f[q.f[x]]]]
        need(len(pairs) == order, "subdirect product order")
        for i in transporters(a):
            for j in transporters(b):
                # A canonical membership digest, independent of generator choices.
                vals = sorted(cc[i][x] * (2 * n) + cc[j][y] for x, y in pairs)
                key = hashlib.sha256(b"".join(v.to_bytes(4, "big") for v in vals)).hexdigest()
                need(key not in printed, "distinct literal subgroup")
                printed.add(key)
                ids = [(cc[i][x], cc[j][y]) for x, y in gens]
                print("M", n, order, int(ac), int(bc), key, ids)

    rows = Counter()
    for a, ag, sa, qa, stable in prep:
        for b, bg, sb, qb, unused in prep:
            if (a <= N) != (b <= N):
                continue
            ambient = n if a <= N else 2 * n
            if len(a) * len(b) != ambient * len(a & b):
                continue
            for q in qa:
                num = len(a) * len(b)
                if num % (n * len(q.rs)):
                    continue
                order = num // len(q.rs)
                for r in qb:
                    if r.sig != q.sig:
                        continue
                    for f in isos(q, r):
                        if any((x < n) != (r.rs[f[i]] < n) for i, x in enumerate(q.rs)):
                            continue
                        stab = [x for x in a & b if f[q.f[x]] == r.f[x]]
                        if len(stab) * n != order:
                            continue
                        gens = [(x, 0) for x in q.kgens] + [(0, y) for y in r.kgens]
                        gens += [(q.rs[i], r.rs[f[i]]) for i in q.gs]
                        ac = r.kernel == N
                        bc = test(gens, stable)
                        if listing:
                            emit(a, b, q, r, f, gens, order, ac, bc)
                        rows[order, ac, bc] += sa * sb
    need(not listing or len(printed) == sum(rows.values()), "literal census total")
    return sorted((o, int(a), int(b), v) for (o, a, b), v in rows.items())


DIGESTS = {
    60: "bb017672e3daeb1c77404025df9fe4c57861c18284ecd6f49d5eb714bfbfe280",
    168: "7e03baf9dbb7908d592bcf6a5b048caf8293db784be628b503cf2b8a0067bbad",
}


MUTATIONS = (
    ("itertools.permutations(range(5))", "itertools.permutations(range(4))"),
    ("a > b for i", "a == b for i"),
    ("det = (a * d - b * c) % 7", "det = (a * d + b * c) % 7"),
    ("top = a if x == 7", "top = b if x == 7"),
    ("bot = c if x == 7", "bot = d if x == 7"),
    ("top * pow(bot, -1, 7)", "top * bot"),
    ("det not in (1, 2, 4)", "det not in (1, 3, 4)"),
    ("(ps[p], p)", "(1 - ps[p], p)"),
    ("idx[tuple(p[x] for x in q)]", "idx[tuple(p[x] for x in p)]"),
    ("line.index(0) for line", "line.index(1) for line"),
    ("t[t[a][x]][inv[a]]", "t[t[a][x]][a]"),
    ("z = t[a][g]", "z = t[a][a]"),
    ("            gs.append(a)", "            gs.append(0)"),
    ("rest = set(range(2 * n)) - h", "rest = set(range(n)) - h"),
    ("rest.difference_update(t[i][x] for i in h)", "rest.difference_update(range(2 * n))"),
    ("closure(t, gs + (x,))", "closure(t, (x,))"),
    ("generators(t, k), len(orbit)", "generators(t, k), len(orbit) + 1"),
    ("f[t[a][b]] = k", "f[t[a][a]] = k"),
    ("if j == q.ord[a]", "if j > q.ord[a]"),
    ("f[0] = 0", "f[0] = -1"),
    ("if f[b] != v:", "if f[b] == v:"),
    ("for a, b in queue:", "for a, b in queue[:1]:"),
    ("queue.append((p[a], p[b]))", "queue.append((p[a], p[a]))"),
    ("root(i) == z)", "root(i) != z)"),
    ("t[t[a][x]][inv[b]]", "t[t[b][x]][inv[a]]"),
    ("if block not in stable:", "if block in stable:"),
    ("if k <= a and k <= N", "if k < a and k <= N"),
    ("if (a <= N) != (b <= N):", "if (a <= N) == (b <= N):"),
    ("ambient = n if a <= N else 2 * n", "ambient = 2 * n if a <= N else n"),
    ("ambient * len(a & b)", "ambient * len(a | b)"),
    ("if num % (n * len(q.rs)):", "if num % (n * len(q.rs)) == 0:"),
    ("order = num // len(q.rs)", "order = num // (1 + len(q.rs))"),
    ("if r.sig != q.sig:", "if r.sig == q.sig:"),
    ("(x < n) != (r.rs[f[i]] < n)", "(x < n) == (r.rs[f[i]] < n)"),
    ("if f[q.f[x]] == r.f[x]", "if f[q.f[x]] != r.f[x]"),
    ("if len(stab) * n != order:", "if len(stab) * n == order:"),
    ("ac = r.kernel == N", "ac = q.kernel == N"),
    ("bc = test(gens, stable)", "bc = test(gens, subn)"),
    ("rows[order, ac, bc] += sa * sb", "rows[order, ac, bc] += sa + sb"),
)


def display(n, verbose, listing=False):
    rows = run(n, False, listing)
    key = hashlib.sha256(str(rows).encode("ascii")).hexdigest()
    need(key == DIGESTS[n], "order-by-order census")
    if verbose:
        print("degree", n, "groups", sum(row[3] for row in rows), "both", sum(row[1] * row[3] for row in rows))
        for row in rows:
            print(*row)


def trial():
    t, inv = model(168)
    need(len(t) == 336 and sum(i == x for i, x in enumerate(inv)) == 50, "PGL involutions plus identity")
    need(all((t[a][b] < 168) == ((a < 168) == (b < 168)) for a in range(336) for b in range(336)), "cosets")
    display(60, False)


def mutation_test():
    with open(__file__, "rb") as fin:
        data = fin.read().decode("ascii")
    prefix, suffix = data.split("\nMUTATIONS = (", 1)
    refused = []
    with tempfile.TemporaryDirectory() as td:
        for i, (old, new) in enumerate(MUTATIONS, 1):
            need(prefix.count(old) == 1 and old != new, "unique mutation site " + str(i))
            changed = prefix.replace(old, new) + "\nMUTATIONS = (" + suffix
            need(sum(x != y for x, y in zip(data.splitlines(), changed.splitlines())) == 1, "one line")
            fn = os.path.join(td, "mutant_%02d.py" % i)
            compile(changed, fn, "exec")
            with open(fn, "wb") as out:
                out.write(changed.encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            p = subprocess.run([sys.executable] + flags + [fn, "--trial"], capture_output=True, timeout=60)
            need(p.returncode == 7 and p.stdout == b"REJECT\n" and not p.stderr, "survivor " + str(i))
            refused.append(i)
    print("physical one-line mutants killed:", len(refused), "of", len(MUTATIONS))


def main():
    if sys.argv[1:] == ["--trial"]:
        try:
            trial()
        except (ValueError, KeyError, IndexError, ZeroDivisionError):
            print("REJECT")
            return 7
    elif sys.argv[1:] == ["--mutate"]:
        trial()
        mutation_test()
    elif not sys.argv[1:] or sys.argv[1:] == ["--list"]:
        for n in (60, 168):
            display(n, True, "--list" in sys.argv)
    else:
        raise ValueError("unknown option")
    return 0


if __name__ == "__main__":
    sys.exit(main())
