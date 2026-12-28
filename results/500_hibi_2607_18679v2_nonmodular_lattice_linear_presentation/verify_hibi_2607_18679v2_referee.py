import ast
import hashlib
import itertools
import math
import os
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def ck(ok, why):
    if not ok:
        raise ValueError(why)


# A monomial is packed into independent six-bit slots. Every operation below is
# on homogeneous components of degree at most 15 (checked before critical lifts).
WIDTH = 6
CAP = 15
V = [1 << (WIDTH * i) for i in range(12)]
GUARD = sum(32 * v for v in V)
PRIMES = (2, 3, 5, 7, 11)


@lru_cache(maxsize=32768)
def deg(a):
    return sum((a // v) % 64 for v in V)


def divs(a, b):
    return (b + GUARD - a) & GUARD == GUARD


@lru_cache(maxsize=65536)
def lcm(a, b):
    return sum(max((a // v) % 64, (b // v) % 64) * v for v in V)


def polygon(n):
    vertices = [1 << i for i in range(n)]
    sides = [v | vertices[(i + 1) % n] for i, v in enumerate(vertices)]
    return [0] + vertices + sides + [sum(vertices)]


def bounds(faces, a, b):
    lows = [w for w in faces if (w & a & b) == w]
    ups = [w for w in faces if (w | a | b) == w]
    meet = [w for w in lows if all(x & w == x for x in lows)]
    join = [w for w in ups if all(x | w == x for x in ups)]
    ck(len(meet) == len(join) == 1, "not a lattice")
    return faces.index(meet[0]), faces.index(join[0])


def gens(faces):
    res = []
    n = len(faces)
    for i in range(n):
        for j in range(i, n):
            u, v = bounds(faces, faces[i], faces[j])
            if u not in (i, j):
                res.append((V[i] + V[j], V[u] + V[v]))
    return res


def nonmod(faces):
    witness = None
    for a, z, y in itertools.permutations(faces, 3):
        if a & y != a:
            continue
        meet = lambda u, v: faces[bounds(faces, u, v)[0]]
        join = lambda u, v: faces[bounds(faces, u, v)[1]]
        if join(a, meet(z, y)) != meet(join(a, z), y):
            witness = (a, z, y)
            break
    return witness


def singular(n):
    bottom, top = V[0], V[2 * n + 1]
    vert = lambda i: V[i]
    side = lambda j: V[n + j]
    result = []
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1):
            w = j == i + 1
            wrap = i == 1 and j == n
            ve = side(i) if w else side(n) if wrap else top
            ev = vert(j) if w else vert(1) if wrap else bottom
            result.extend([(vert(i) + vert(j), bottom + ve), (side(i) + side(j), top + ev)])
        for j in range(1, n + 1):
            if i != j and i != 1 + j % n:
                result.append((vert(i) + side(j), bottom + top))
    return result


def nf(m, rows):
    while True:
        for a, b in rows:
            if divs(a, m):
                ck(a < b, "orientation")
                m += b - a
                break
        else:
            return m


def gb(gg):
    rows = [tuple(sorted(pair)) for pair in gg]
    for j, (a, b) in enumerate(rows):
        for c, d in rows[:j]:
            u = lcm(a, c)
            ck(deg(u) <= CAP, "critical degree")
            if u == a + c:
                continue
            x, y = nf(u - a + b, rows), nf(u - c + d, rows)
            if x != y:
                rows.append(tuple(sorted((x, y))))
    minimal = [(a, b) for a, b in rows if not any(c != a and divs(c, a) for c, _ in rows)]
    basis = sorted({(a, nf(b, minimal)) for a, b in minimal}, key=lambda x: (deg(x[0]), x[0]))
    ck(len({a for a, _ in basis}) == len(basis), "ambiguous tail")
    for a, b in gg:
        ck(nf(a, basis) == nf(b, basis), "input not reduced")
    for i, (a, b) in enumerate(basis):
        for c, d in basis[:i]:
            u = lcm(a, c)
            ck(nf(u - a + b, basis) == nf(u - c + d, basis), "Buchberger pair")
    return basis


def add(row, term, coef):
    value = row.get(term, 0) + coef
    if value:
        row[term] = value
    else:
        row.pop(term, None)


def act(row, m, s, target):
    for (k, a), c in row.items():
        add(target, (k, m + a), c * s)


def lift(cols, key):
    heads = [max(row, key=key) for row in cols]
    ck(all(row[t] == 1 for row, t in zip(cols, heads)), "not monic")
    def up(term):
        i, m = term
        k, b = heads[i]
        return key((k, m + b)) + (i,)
    result = []
    for j, (p, a) in enumerate(heads):
        tests = {}
        for k, (h, b) in enumerate(heads[:j]):
            if h == p:
                tests.setdefault(lcm(a, b) - a, k)
        for q, k in tests.items():
            if any(r != q and divs(r, q) for r in tests):
                continue
            w = q + a - heads[k][1]
            ck(deg(q + a) <= CAP, "module bound")
            rel = {(j, q): 1, (k, w): -1}
            im = {}
            act(cols[j], q, 1, im)
            act(cols[k], w, -1, im)
            while im:
                h, b = max(im, key=key)
                c = im[h, b]
                idx = next(i for i, (t, m) in enumerate(heads) if t == h and divs(m, b))
                mult = b - heads[idx][1]
                ck(c == im[h, b] and cols[idx][heads[idx]] == 1, "reduction coefficient")
                before = key((h, b))
                add(rel, (idx, mult), -c)
                act(cols[idx], mult, -c, im)
                ck(not im or key(max(im, key=key)) < before, "nondecreasing reduction")
            check = {}
            for (i, m), c in rel.items():
                act(cols[i], m, c, check)
            ck(not check, "nonzero composite")
            ck(max(rel, key=up) == (j, q) and rel[j, q] == 1, "wrong Schreyer head")
            result.append(rel)
    return result, up


def rank(cols, p):
    rows = [{k: c % p for k, c in x.items() if c % p} if p else dict(x) for x in cols]
    rows = [x for x in rows if x]
    rank_ = 0
    while rows:
        rows.sort(key=len, reverse=True)
        for i in reversed(range(len(rows))):
            unit = next((k for k, c in rows[i].items() if p or abs(c) == 1), None)
            if unit is not None:
                break
        else:
            raise ValueError("nonunit block; torsion not excluded")
        row = rows.pop(i)
        inv = pow(row[unit], -1, p) if p else row[unit]
        for other in rows:
            coef = other.get(unit, 0) * inv
            if coef:
                for k, v in row.items():
                    val = other.get(k, 0) - coef * v
                    val = val % p if p else val
                    if val:
                        other[k] = val
                    else:
                        other.pop(k, None)
        rows = [r for r in rows if r]
        rank_ += 1
    return rank_


def qrank(rows):
    piv = {}
    for orig in rows:
        row = dict(orig)
        while row:
            i = min(row)
            if i not in piv:
                piv[i] = row
                break
            b = piv[i]
            x, y = b[i], row[i]
            row = {k: x * row.get(k, 0) - y * b.get(k, 0) for k in row.keys() | b.keys()}
            common = math.gcd(*row.values())
            row = {k: c // common for k, c in row.items() if c}
    return len(piv)


def resolution(gg, census=False):
    g = gb(gg)
    f = [{(0, a): 1, (0, b): -1} for a, b in g]
    key = lambda t: (-t[1],)
    levels = [f]
    shifts = [[deg(a) for a, _ in g]]
    ranks = []
    for depth in range(2):
        f, key = lift(f, key)
        old = shifts[-1]
        degrees = []
        by = defaultdict(list)
        for col in f:
            ds = {old[k] + deg(m) for k, m in col}
            ck(len(ds) == 1, "inhomogeneous")
            d = ds.pop()
            degrees.append(d)
            by[d].append({k: v for (k, m), v in col.items() if m == 0})
        integral = {}
        for d, mat in by.items():
            u = qrank(mat)
            if not census:
                ck(rank(mat, 0) == u, "unit invariant factors")
                for p in PRIMES:
                    ck(rank(mat, p) == u, "characteristic rank")
            integral[d] = u
        levels.append(f)
        shifts.append(degrees)
        ranks.append(integral)
    return [[s.count(d) for s in shifts] + [r.get(d, 0) for r in ranks]
            for d in range(2, max(map(max, shifts)) + 1)]


def mons(n, d):
    return [sum(xs) for xs in itertools.combinations_with_replacement(V[:n], d)]


def cycles(n, d, gg):
    tree = defaultdict(list)
    parent = {}
    def root(a):
        while a in parent:
            a = parent[a]
        return a
    edgeid, chords = {}, {}
    cycles_ = []
    for m in mons(n, d - 2):
        for j, (a, b) in enumerate(gg):
            key = j, m
            edgeid[key] = len(edgeid)
            x, y = m + a, m + b
            u, v = root(x), root(y)
            if u != v:
                parent[u] = v
                tree[x].append((y, key))
                tree[y].append((x, key))
            else:
                chords[key] = len(chords)
                cycles_.append((x, y, key))
    # Tree prefix paths; symmetric difference is exactly the unique tree path.
    prefix = {}
    for x in tree:
        if x not in prefix:
            prefix[x] = frozenset()
            stack = [x]
            while stack:
                u = stack.pop()
                for v, edge in tree[u]:
                    if v not in prefix:
                        prefix[v] = prefix[u] ^ {edge}
                        stack.append(v)
    basis = [(prefix[x] ^ prefix[y]) | {key} for x, y, key in cycles_]
    ck(len(edgeid) == len(parent) + len(basis), "cycle dimension")
    return basis, chords


def graph(gg):
    prior, out = [], []
    for d in (2, 3, 4, 5):
        basis, ch = cycles(12, d, gg)
        piv = {}
        for old in prior:
            for x in V:
                vec = 0
                for i, m in old:
                    k = ch.get((i, m + x))
                    if k is not None:
                        vec ^= 1 << k
                while vec:
                    k = vec.bit_length() - 1
                    if k not in piv:
                        piv[k] = vec
                        break
                    vec ^= piv[k]
        out.append((len(basis), len(piv)))
        prior = basis
    return out


TRACE = [[35, 0, 0, 0, 0], [11, 160, 0, 11, 0], [0, 96, 356, 0, 96],
         [0, 40, 397, 0, 40], [0, 0, 200, 0, 0], [0, 0, 6, 0, 0]]
GRAPH = [(0, 0), (149, 0), (1528, 1528), (8625, 8625)]


def fixtures():
    ck(deg(7 * V[0] + 4 * V[-1]) == 11, "degree fixture")
    ck(divs(V[1], 2 * V[1]) and not divs(V[1], V[2]), "divisibility fixture")
    ck(lcm(2 * V[1], V[1] + V[2]) == 2 * V[1] + V[2], "lcm fixture")
    ck(len(mons(3, 2)) == 6 and len(mons(4, 3)) == 20, "monomials")
    dic = {}
    add(dic, 5, -3)
    ck(dic == {5: -3}, "addition")
    add(dic, 5, 3)
    ck(not dic, "cancellation")
    m = [{0: 1, 1: 1}, {0: 1, 1: -1}, {1: 1, 2: -1}, {2: 1}]
    ck(all(rank(m, p) == 3 for p in (0,) + PRIMES), "full rank")
    ck(rank(m[:2], 2) == 1 and rank(m[:2], 3) == 2, "torsion detection")
    try:
        rank(m[:2], 0)
    except ValueError:
        pass
    else:
        raise ValueError("accepted nonunit block")


def core():
    fixtures()
    faces = polygon(5)
    gg = gens(faces)
    ck(len(faces) == 12 and len(set(faces)) == 12, "face count")
    ck(len(gg) == len(set(gg)) == 35, "incomparable count")
    ck(sorted(gg) == sorted(singular(5)), "Singular encoding")
    ck(nonmod(faces) is not None, "modular?")
    h = [faces[i] for i in (0, 1, 6, 4, 11)]
    ck(bool(nonmod(h)) and len(gens(h)) == 2, "N5 sublattice")
    for a, b in itertools.product(h, repeat=2):
        inside = tuple(h[i] for i in bounds(h, a, b))
        ck(tuple(faces[i] for i in bounds(faces, a, b)) == inside, "closure")
    # Neither graph-cycle ordering nor SI/PDF software enters this branch.
    trace = resolution(gg)
    ck(trace == TRACE, "Schreyer trace")
    ck(graph(gg) == GRAPH, "chord-space trace")
    return trace


def analyze(line):
    edges=ast.literal_eval(line); n=1+max(max(p) for p in edges)
    down=[1<<i for i in range(n)]
    for _ in range(n):
        for i,j in edges: down[j] |= down[i]
    order=sorted(range(n),key=lambda i:bin(down[i]).count('1'))
    idx={i:j for j,i in enumerate(order)}
    faces=[down[i] for i in order]
    mt=[[faces.index(a&b) for a in faces] for b in faces]
    jt=[[next(k for k,c in enumerate(faces) if (a|b)&c==a|b) for a in faces] for b in faces]
    mod=all(jt[a][mt[z][b]]==mt[jt[a][z]][b] for a in range(n) for b in range(n)
        if mt[a][b]==a for z in range(n))
    if mod:return 'mod'
    def nd(els):
        return any(mt[a][jt[b][c]]!=jt[mt[a][b]][mt[a][c]] for a in els for b in els for c in els)
    if any(nd([idx[j] for j in order if down[j]&down[i]==down[j]]) for i,j0 in edges if j0==1):
        return 'interval'
    if any(nd([idx[j] for j in order if down[j]&down[i]==down[i]]) for j0,i in edges if j0==0):
        return 'interval'
    g=[(V[i]+V[j],V[mt[i][j]]+V[jt[i][j]]) for i in range(n) for j in range(i+1,n) if mt[i][j]!=i]
    # Count cubic cycles translated to each quartic component, then compare its cycle rank.
    def comps(d):
        p={};ch=[]
        def root(a):
            z=a
            while z in p:z=p[z]
            while a in p: old=p[a]; p[a]=z; a=old
            return z
        for m in mons(n,d-2):
            for a,b in g:
                u,w=root(a+m),root(b+m)
                if u==w:ch.append(a+m)
                else:p[u]=w
        return ch,root
    c,_=comps(3);d,q=comps(4)
    small=Counter(q(x+y) for x in c for y in V[:n])
    big=Counter(q(x) for x in d)
    if big-small:return 'dimension'
    # Full exact signed ranks through F3 in all remaining cases.
    tr=resolution(g, census=True)
    if any(r[1]-r[3]-r[4] for r in tr[2:]):return 'Schreyer'
    ck(False, 'smaller witness: ' + line)
    return 'linear'


def catalog(directory):
    # Optional: exact snapshot of Malandro's SHSU census, already uncompressed.
    checksums = [
        "5371a32368f98e630610f5d0bda7703c3a7ac152e44ddc0afdde5b899eb8b081",
        "71c238380b8949f7aab00da366bb1cbfae0528319859a349eb7d2a56635b6fbc",
        "c9604ab24b22f871b3f9128e87260a74a8636e5d03e46efcff3f26859da5550c",
        "0724ddfd8ebfcaa715c8c0e49bf37c0ad50c8471d11002ab723c3e2ab07c3f52",
        "5904dc31cc40737cc9e0b64cbb2a2edd73dfc234050b823b6b5b79e2768a51ca",
        "027c6e916a71405ee4873708ccb838692b76352577a68c40d43756fbcdba0cb8",
    ]
    expected = [5, 15, 53, 222, 1078, 5994]
    for n, size in zip(range(5, 11), expected):
        file = Path(directory).joinpath("l%d.txt" % n)
        ck(hashlib.sha256(file.read_bytes()).hexdigest() == checksums[n - 5], "catalog hash")
        with file.open(encoding="ascii") as f:
            hist = Counter(map(analyze, f))
        ck(sum(hist.values()) == size and not hist.get("linear", 0), "census")
        print(n, sorted(hist.items()), flush=True)


MUTATIONS = [
    ("sum((a // v) % 64 for v in V)",
     "sum((a // v) % 64 for v in V[:-1])"),
    ("(b + GUARD - a) & GUARD == GUARD",
     "(a + GUARD - b) & GUARD == GUARD"),
    ("sum(max((a // v)",
     "sum(min((a // v)"),
    ("vertices[(i + 1) % n]",
     "vertices[(i + 2) % n]"),
    ("[sum(vertices)]",
     "[sum(vertices) - 1]"),
    ("(w & a & b) == w",
     "(w & a) == w"),
    ("(w | a | b) == w",
     "(w | b) == w"),
    ("all(x & w == x for x in lows)",
     "all(x & w == w for x in lows)"),
    ("all(x | w == x for x in ups)",
     "all(x | w == w for x in ups)"),
    ("if u not in (i, j):",
     "if u in (i, j):"),
    ("V[u] + V[v]",
     "V[v] + V[v]"),
    ("return witness",
     "return None"),
    ("V[2 * n + 1]",
     "V[2 * n]"),
    ("vert = lambda i: V[i]",
     "vert = lambda i: V[i - 1]"),
    ("side = lambda j: V[n + j]",
     "side = lambda j: V[n + j - 1]"),
    ("w = j == i + 1",
     "w = j == i + 2"),
    ("wrap = i == 1 and j == n",
     "wrap = i == 2 and j == n"),
    ("ve = side(i) if w",
     "ve = side(j) if w"),
    ("ev = vert(j) if w",
     "ev = vert(i) if w"),
    ("vert(1) if wrap",
     "vert(n) if wrap"),
    ("i != 1 + j % n",
     "i != 1 + (j - 1) % n"),
    ("if u == a + c:",
     "if u != a + c:"),
    ("x, y = nf(u - a + b, rows), nf(u - c + d, rows)",
     "x, y = b, b"),
    ("rows.append(tuple(sorted((x, y))))",
     "continue"),
    ("for a, b in rows if not any",
     "for a, b in rows if any"),
    ("value = row.get(term, 0) + coef",
     "value = row.get(term, 0) - coef"),
    ("row.pop(term, None)",
     "row[term] = 0"),
    ("add(target, (k, m + a), c * s)",
     "add(target, (k, m + a), c)"),
    ("heads = [max(row, key=key)",
     "heads = [min(row, key=key)"),
    ("+ (i,)",
     "+ (-i,)"),
    ("if h == p:",
     "if h != p:"),
    ("lcm(a, b) - a, k",
     "lcm(a, b) - b, k"),
    ("q + a - heads[k][1]",
     "q + a"),
    ("(k, w): -1",
     "(k, w): 1"),
    ("act(cols[k], w, -1, im)",
     "act(cols[k], w, 1, im)"),
    ("mult = b - heads[idx][1]",
     "mult = b"),
    ("add(rel, (idx, mult), -c)",
     "add(rel, (idx, mult), c)"),
    ("act(cols[idx], mult, -c, im)",
     "act(cols[idx], mult, c, im)"),
    ("abs(c) == 1",
     "abs(c) == 2"),
    ("other.get(k, 0) - coef * v",
     "other.get(k, 0) + coef * v"),
    ("rank_ += 1",
     "rank_ += 2"),
    ("if m == 0})",
     "if m != 0})"),
    ("itertools.combinations_with_replacement(V[:n], d)",
     "itertools.combinations(V[:n], d)"),
    ("if u != v:",
     "if False:"),
    ("prefix[u] ^ {edge}",
     "prefix[u]"),
    ("| {key} for x, y, key",
     "| set() for x, y, key"),
    ("for x in V:",
     "for x in V[:-1]:"),
    ("k = ch.get((i, m + x))",
     "k = ch.get((i, m))"),
    ("if k is not None:",
     "if False:"),
    ("vec ^= 1 << k",
     "vec ^= 1 << (k + k % 2)"),
    ("prior = basis",
     "prior = []"),
]


def signed_cycles(n, d, gg):
    parent, tree, extra = {}, defaultdict(list), []
    def root(a):
        while a in parent:
            a = parent[a]
        return a
    for m in mons(n, d - 2):
        for j, (a, b) in enumerate(gg):
            x, y = a + m, b + m
            u, v = root(x), root(y)
            edge = (j, m)
            if u == v:
                extra.append((x, y, edge))
            else:
                parent[u] = v
                tree[x].append((y, edge, 1))
                tree[y].append((x, edge, -1))
    pref = {}
    for start in tree:
        if start in pref:
            continue
        pref[start] = {}
        stack = [start]
        while stack:
            x = stack.pop()
            for y, edge, s in tree[x]:
                if y not in pref:
                    p = pref[x].copy()
                    p[edge] = s
                    pref[y] = p
                    stack.append(y)
    basis, index = [], {}
    for x, y, chord in extra:
        c = pref[x].copy()
        for k, v in pref[y].items():
            add(c, k, -v)
        c[chord] = 1
        # Verify integer incidence is zero, independently of the path signs.
        boundary = {}
        for (j, m), v in c.items():
            a, b = gg[j]
            add(boundary, a + m, -v)
            add(boundary, b + m, v)
        ck(not boundary, "signed graph cycle")
        index[chord] = len(basis)
        basis.append(c)
    return basis, index


def saturation(rows, dimension):
    piv = {}
    rem = []
    for r in rows:
        rem.append(r)
    while rem:
        waiting = []
        before = len(piv)
        for col in rem:
            while col:
                choices = [(piv[k][0], k) for k in col if k in piv]
                if not choices:
                    break
                _, k = min(choices)
                c = col[k]
                for a, b in piv[k][1].items():
                    add(col, a, -c * b)
            if col:
                units = [k for k, v in col.items() if abs(v) == 1]
                if not units:
                    waiting.append(col)
                    continue
                k = min(units)
                c = col[k]
                piv[k] = (len(piv), {i: v * c for i, v in col.items()})
                if len(piv) == dimension:
                    return dimension
        ck(len(piv) > before or not waiting, "nonunit graph residual")
        rem = waiting
    return len(piv)


def graph_z(gg):
    prior, work = [], []
    for d in (2, 3, 4, 5):
        basis, chords = signed_cycles(12, d, gg)
        rows = []
        for cycle in prior:
            for x in V:
                vec = {chords[j, m + x]: c for (j, m), c in cycle.items() if (j, m + x) in chords}
                if vec:
                    rows.append(vec)
        work.append((len(basis), saturation(rows, len(basis))))
        prior = basis
    return work


def mutants():
    raw = Path(__file__).read_bytes()
    ck(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "source encoding")
    ck(max(map(len, raw.splitlines())) <= 115, "line width")
    tree = ast.parse(raw)
    for node in ast.walk(tree):
        ck(not isinstance(node, (ast.Assert, ast.Div)), "forbidden syntax")
        ck(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "float")
    body, end = raw.decode("ascii").split("\nMUTATIONS = [", 1)
    ln = body.splitlines(keepends=True)
    seen = set()
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory(prefix="pentagon-referee-") as tmp:
        for number, (needle, replacement) in enumerate(MUTATIONS):
            hits = [j for j, l in enumerate(ln) if needle in l]
            ck(len(hits) == 1, "mutation location: " + needle)
            j = hits[0]
            copy = ln[:]
            copy[j] = copy[j].replace(needle, replacement)
            data = ("".join(copy) + "\nMUTATIONS = [" + end).encode("ascii")
            ck(sum(a != b for a, b in zip(copy, ln)) == 1, "single line")
            ck(data not in seen and data != raw, "duplicate mutant")
            seen.add(data)
            path = Path(tmp).joinpath("mutant_%02d.py" % (number + 1))
            path.write_bytes(data)
            cp = subprocess.run([sys.executable] + flags + [str(path), "--child"], capture_output=True,
                                timeout=45)
            ck((cp.returncode, cp.stdout, cp.stderr) == (17, b"REJECT\n", b""), "survivor: " + needle)
    return len(seen)


def main():
    if sys.argv[1:] == ["--child"]:
        try:
            core()
        except (ArithmeticError, IndexError, KeyError, StopIteration, ValueError):
            print("REJECT")
            return 17
        print("SURVIVED")
        return 0
    if len(sys.argv) == 3 and sys.argv[1] == "--catalog":
        catalog(sys.argv[2])
        return 0
    ck(not sys.argv[1:] or sys.argv[1:] == ["--core"], "usage: [--core | --catalog DIR]")
    tr = core()
    square = polygon(4)
    smaller = square[:-1] + [16, 31]
    sg = gens(smaller)
    ck(len(smaller) == 11 and len(sg) == 28 and nonmod(smaller) is not None, "smaller lattice")
    sm = resolution(sg)
    sb = [r[1] - r[3] - r[4] for r in sm]
    ck(sb == [0, 102, 0, 0, 0, 0], "smaller lattice syzygies")
    print("11-element witness: 28 quadrics; first syzygies in degrees 2..7:", sb)
    print("d F1 F2 F3 r2 r3 beta1(I)")
    for d, r in enumerate(tr, 2):
        print(d, *r, r[1] - r[3] - r[4])
    integral_graph = graph_z(gens(polygon(5)))
    ck(integral_graph == GRAPH, "signed graph saturation")
    print("Z graph (cycle rank, unit image rank) = Z/2 graph, d=2..5:", integral_graph)
    print("Integer unit blocks = rational ranks = ranks modulo", *PRIMES)
    if not sys.argv[1:]:
        print("Independent physical single-line mutations rejected:", mutants())
    return 0


if __name__ == "__main__":
    sys.exit(main())
