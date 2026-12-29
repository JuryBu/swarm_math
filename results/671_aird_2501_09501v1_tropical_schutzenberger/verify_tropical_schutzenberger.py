import sys
from array import array
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, permutations, product
from math import factorial
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(ok, msg):
    if not ok:
        print("FAIL " + msg)
        raise SystemExit(1)


class Lattice:
    def __init__(self, n):
        self.n = n
        self.p = list(map(bytes, permutations(range(n))))
        self.num = {p: i for i, p in enumerate(self.p)}
        self.all = tuple(range(len(self.p)))
        pad = bytes(256 - n)
        self.mul = [array("H", (self.num[q.translate(p + pad)] for q in self.p)) for p in self.p]
        self.inv = [a.index(0) for a in self.mul]
        self.adj = []
        for i in range(n - 1):
            s = bytearray(range(n))
            s[i], s[i + 1] = s[i + 1], s[i]
            self.adj.append(self.num[bytes(s)])
        self.by = {}
        self.reps = []
        self.insert(frozenset([0]), ())
        for h, gs in self.reps:
            norm = [a for a in self.all if all(self.conj(a, s) in h for s in gs)]
            ng = self.gens(norm)
            seen = set(h)
            for x in self.all:
                if x in seen:
                    continue
                # HxH, inversion and conjugation by N(H) all give conjugate extensions.
                orbit = [x]
                seen.add(x)
                for y in orbit:
                    ns = [self.inv[y]]
                    ns.extend(self.mul[g][y] for g in gs)
                    ns.extend(self.mul[y][g] for g in gs)
                    ns.extend(self.conj(g, y) for g in ng)
                    for a in ns:
                        if a not in seen:
                            seen.add(a)
                            orbit.append(a)
                ss = gs + (x,)
                self.insert(self.closure(ss), ss)

    def conj(self, a, b):
        return self.mul[self.mul[a][b]][self.inv[a]]

    def closure(self, gs):
        q = [0]
        seen = {0}
        rows = [self.mul[g] for g in gs]
        for x in q:
            for row in rows:
                a = row[x]
                if a not in seen:
                    seen.add(a)
                    q.append(a)
        return frozenset(seen)

    def gens(self, h):
        gs = []
        k = {0}
        for x in h:
            if x not in k:
                gs.append(x)
                k = self.closure(gs)
        return tuple(gs)

    def insert(self, h, gs):
        if h in self.by:
            return
        tag = len(self.reps)
        self.reps.append((h, gs))
        q = [h]
        self.by[h] = tag
        for u in q:
            for g in self.adj:
                w = frozenset(self.conj(g, a) for a in u)
                if w not in self.by:
                    self.by[w] = tag
                    q.append(w)


def transitive_parts(l, h, gs, bound):
    hs = defaultdict(list)
    for k in l.by:
        if len(h) % len(k) == 0 and len(h) <= bound * len(k) and k.issubset(h):
            hs[len(k)].append(k)
    parts = []
    for sz, subs in hs.items():
        pending = set(subs)
        while pending:
            k = pending.pop()
            q = [k]
            for u in q:
                for g in gs:
                    v = frozenset(l.conj(g, x) for x in u)
                    if v in pending:
                        pending.remove(v)
                        q.append(v)
            reps = []
            cs = {}
            for x in sorted(h):
                if x not in cs:
                    for y in k:
                        cs[l.mul[x][y]] = len(reps)
                    reps.append(x)
            d = len(reps)
            check(d * sz == len(h), "coset partition")
            if d == 1 and len(h) != 1:
                continue
            images = [tuple(cs[l.mul[s][x]] for x in reps) for s in gs]
            lab = [min(l.p[y][i] for y in k) for i in range(l.n)]
            cols = [bytes(lab[i] for i in l.p[l.inv[x]]) for x in reps]
            parts.append((d, images, cols))
    return parts


def ordinary(l, h):
    n = l.n
    rows = [[None] * n for _ in range(n)]
    for i, j in product(range(n), repeat=2):
        if rows[i][j] is not None:
            continue
        for x in h:
            p = l.p[x]
            rows[p[i]][p[j]] = (i, j)
    return sum(all(rows[p[i]][p[j]] == rows[i][j] for i, j in product(range(n), repeat=2)) for p in l.p)


def examine(l, tag):
    h, gs = l.reps[tag]
    n = l.n
    point_orbits = [min(l.p[x][i] for x in h) for i in range(n)]
    perms = {a for a, p in enumerate(l.p) if all(point_orbits[i] == point_orbits[p[i]] for i in range(n))}
    dleft = max(1, sum(any(l.p[x][i] != i for x in gs) for i in range(n)))
    c = ordinary(l, h)
    parts = transitive_parts(l, h, gs, n)
    basic = []
    for d, images, cols in parts:
        keys = sorted(cols)
        v = Counter(cols)
        multiple = 1
        for freq in v.values():
            multiple *= factorial(freq)
        good = {a for a in perms if sorted(bytes(col[i] for i in l.p[a]) for col in cols) == keys}
        basic.append((d, images, good, multiple))
    iso = set()
    paired = set()
    records = []
    calls = Counter()

    def visit(j, used, imgs, good, mult):
        if used:
            embedded = tuple(l.num[bytes(v + list(range(used, n)))] for v in imgs)
            image = l.closure(embedded)
            if len(image) == len(h):
                dest = l.by[image]
                iso.add(dest)
                calls[used] += 1
                if len(good) * mult == len(h):
                    paired.add(used)
                records.append((used, len(good) * mult))
        for k in range(j, len(basic)):
            d, ims, valid, fac = basic[k]
            if used + d <= n and (len(h) > 1 or not used):
                updated = [v + [used + t for t in im] for v, im in zip(imgs, ims)]
                visit(k, used + d, updated, good & valid, mult * fac)
    visit(0, 0, [[] for g in gs], perms, 1)
    check(tag in iso, "identity action")
    return dleft, c, iso, paired, records, calls


def census(l, verbose=False):
    data = [examine(l, i) for i in range(len(l.reps))]
    groups = {frozenset(rec[2]) for rec in data}
    check(all(data[j][2] == s for s in groups for j in s), "action isomorphism partition")
    print("classes", len(l.reps), "subgroups", len(l.by), "abstract", len(groups))
    goal = {6: (56, 1455, 29), 7: (96, 11300, 55)}
    check((len(l.reps), len(l.by), len(groups)) == goal[l.n], "complete subgroup counts")
    for n in range(1, l.n + 1):
        bad = []
        exceptions = []
        more = []
        pairs = 0
        for s in groups:
            ords = [data[i][0] for i in s if data[i][1] == len(l.reps[i][0])]
            od = min(ords, default=99)
            ok = False
            fail = set()
            tab = []
            for i in s:
                dx, oc, _, paired, records, calls = data[i]
                if dx > n:
                    continue
                # Strip fixed points, then restore labeled singleton orbits on each side.
                pairs += sum(v * (n - d + 1) for d, v in calls.items() if d <= n) * (n - dx + 1)
                for dy in paired:
                    if dy <= n:
                        ok = True
                        if od > min(dx, dy):
                            fail.add(tuple(sorted((dx, dy))))
                tab.append((dx, oc, sorted(records)))
            size = len(l.reps[min(s)][0])
            if tab and od > n:
                bad.append(size)
                if verbose:
                    print("bad", n, size, sorted((d, c, sorted(set(rs))) for d, c, rs in tab))
            if fail:
                more.append((size, sorted(fail)))
            if ok and od > n:
                exceptions.append(size)
        needed = [[], [], [], [12], [12, 20, 60], [12, 18, 20, 36, 60, 360],
                  [12, 12, 18, 20, 24, 24, 36, 36, 40, 42, 60, 72, 72, 120, 168, 360, 2520]]
        check(sorted(bad) == needed[n - 1], "ordinary obstruction classes")
        check(sorted(exceptions) == ([12, 168] if n == 7 else []), "paired gap")
        check(sorted(more) == ([(12, [(6, 7)]), (168, [(7, 7)])] if n == 7 else []), "rectangular gap")
        check(pairs == (1, 5, 15, 53, 146, 773, 2372)[n - 1], "padded paired action count")
        print(n, "bad", sorted(bad), "gap", sorted(exceptions), "rect", sorted(more), "pairs", pairs)
    return data


def binary_aut(a):
    cols = list(zip(*a))
    keys = Counter(cols)
    lifts = 1
    for v in keys.values():
        lifts *= factorial(v)
    good = []
    for perm in permutations(range(len(a))):
        if Counter(tuple(c[i] for i in perm) for c in cols) == keys:
            good.append(perm)
    return good, lifts


def essential(vectors):
    counts = []
    for i, v in enumerate(vectors):
        others = [w for j, w in enumerate(vectors) if j != i]
        scales = [min(a - b for a, b in zip(v, w)) for w in others]
        candidate = [max(t + w[j] for t, w in zip(scales, others)) for j in range(len(v))]
        counts.append(sum(a > b for a, b in zip(v, candidate)))
    return counts


def sign(p):
    return sum(x > y for i, x in enumerate(p) for y in p[i + 1:]) % 2


def alt_geometry():
    edges = list(combinations(range(4), 2))
    signs = [p for p in permutations(range(4)) if sign(p) == 0]
    images = []
    for p in signs:
        e = tuple(edges.index(tuple(sorted((p[i], p[j])))) for i, j in edges)
        q = tuple(min(j, 5 - j) for j in e[:3])
        images.append({1: (0,), 3: q, 4: p, 6: e})
    check(len(signs) == 12, "four alternating group")
    a = [[1 if i in e else -1 for e in edges] + [0] for i in range(4)]
    a += [[(3, -1, -2)[(min(j, 5 - j) - i) % 3] for j in range(6)] + [0] for i in range(3)]
    at = list(zip(*a))
    check(all(sum(r) == 0 for r in a + at), "zero margins")
    actual, lifts = binary_aut(a)
    check(set(actual) == {d[4] + tuple(4 + x for x in d[3]) for d in images}, "actual matrix stabilizer")
    check(lifts == 1 and len(binary_aut(at)[0]) == 12, "bilateral faithful matrix")
    check(essential(a) == [4, 4, 4, 4, 3, 3, 3], "essential rows")
    check(essential(at) == [3, 3, 3, 3, 3, 3, 4], "essential columns")
    ranks = []
    for k in range(7, 3, -1):
        count = 0
        for ii in combinations(range(7), k):
            for jj in combinations(range(7), k):
                weights = [sum(a[i][j] for i, j in zip(ii, perm)) for perm in permutations(jj)]
                count += weights.count(max(weights)) == 1
        ranks.append(count)
    check(ranks == [0, 0, 0, 716], "tropical determinantal rank")
    ractions = [x[4] + tuple(4 + z for z in x[3]) for x in images]
    cactions = [x[6] + (6,) for x in images]
    orbit = [[min((g[i], h[j]) for g, h in zip(ractions, cactions)) for j in range(7)] for i in range(7)]
    paired, lifts = binary_aut(orbit)
    check(set(paired) == set(ractions) and lifts == 1, "mixed orbitals")
    tested = 0
    for t in range(1, 11):
        for a3, a4, a6 in product(range(4), range(3), range(2)):
            dims = [3] * a3 + [4] * a4 + [6] * a6
            if sum(dims) > t or not a4 + a6 or (t == 10 and dims != [4, 6]):
                continue
            action = []
            for x in images:
                perm = []
                for d in dims:
                    off = len(perm)
                    perm.extend(off + z for z in x[d])
                action.append(tuple(perm))
            n = sum(dims)
            grid = [[min((p[i], p[j]) for p in action) for j in range(n)] for i in range(n)]
            cnt = 0
            for selection in product(*(permutations(range(d)) for d in dims)):
                perm = []
                for block in selection:
                    off = len(perm)
                    perm.extend(off + z for z in block)
                cnt += all(grid[i][j] == grid[perm[i]][perm[j]] for i, j in product(range(n), repeat=2))
            check(cnt > 12 if t < 10 else cnt == 12, "ordinary tetrahedron degree")
            tested += 1
    print("tetrahedron tested", tested, "ordinary degree 10; matrix ranks 7/7/4; closure 12")


def fano():
    pts = range(1, 8)
    lines = sorted({tuple(sorted([x, y, x ^ y])) for x, y in combinations(pts, 2)})
    check(len(lines) == 7, "Fano line total")
    incidence = [[int(x in line) for line in lines] for x in pts]
    perms, lifts = binary_aut(incidence)
    check(len(perms) == 168 and lifts == 1, "Fano incidence closure")
    check(len({(p[0], p[1]) for p in perms}) == 42, "Fano double transitivity")
    print("Fano 168 incidence automorphisms, 42 ordered distinct pairs")


def small():
    census(Lattice(6))


def geometry():
    alt_geometry()
    fano()


def mutate():
    source = Path(__file__).read_bytes()
    jobs = [
        ("if sign(p) == 0]", "if sign(p) == 1]", "geometry"),
        ("(3, -1, -2)[", "(3, -1, -1)[", "geometry"),
        ("lifts *= factorial(v)", "lifts *= 1 + factorial(v)", "geometry"),
        ("min(a - b for a, b", "max(a - b for a, b", "geometry"),
        ("weights.count(max(weights)) == 1", "weights.count(max(weights)) != 1", "geometry"),
        ("x ^ y]))", "x & y]))", "geometry"),
        ("[6] * a6", "[6] * 0", "geometry"),
        ("and k.issubset(h):", "and k == h:", "small"),
        ("if len(good) * mult == len(h):", "if len(good) * mult >= len(h):", "small"),
        ("if od > min(dx, dy):", "if od >= min(dx, dy):", "small"),
    ]
    code, spec = source.split(b"def mutate():", 1)
    with TemporaryDirectory() as tmp:
        for i, (old, new, mode) in enumerate(jobs):
            a, b = old.encode("ascii"), new.encode("ascii")
            check(code.count(a) == 1 and a != b, "unique mutation site")
            newcode = code.replace(a, b) + b"def mutate():" + spec
            check(sum(x != y for x, y in zip(source.splitlines(), newcode.splitlines())) == 1, "physical mutant")
            fn = Path(tmp).joinpath("mutant_%02d.py" % i)
            fn.write_bytes(newcode)
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            proc = run(cmd + [str(fn), "--" + mode], capture_output=True, timeout=180)
            check(proc.returncode == 1 and not proc.stderr and b"FAIL " in proc.stdout, "clean kill " + str(i))
            print("killed", i, sha256(newcode).hexdigest(), proc.stdout.decode().splitlines()[-1])
    print("physical mutants", len(jobs), "survivors 0")


if __name__ == "__main__":
    opt = sys.argv[1:]
    if opt == ["--mutate"]:
        mutate()
    elif opt == ["--geometry"]:
        geometry()
    elif opt == ["--small"]:
        small()
    elif not opt:
        geometry()
        small()
        census(Lattice(7))
    else:
        check(False, "unknown arguments")
