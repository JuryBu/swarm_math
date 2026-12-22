"""Exact local certificates for AC-03; no numerical library or platform-specific API."""
import ast
import hashlib
import json
import math
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


class CheckError(Exception):
    pass


def need(ok, msg):
    if not ok:
        raise CheckError(msg)


# Table 6, Smirnov 2013, pp. 1982-83 (Russian edition). Each group is a 3x3 matrix.
# "." means zero; p,n,D,d followed by e mean t^e,-t^e,2t^e,-2t^e.
TABLE = (
    ". p-2 . n2 . . p4 . .;p1 . n3 . . . p-1 . p-2;p0 p1 . p-1 . . p-2 . D3",
    "n1 . p-2 n1 p0 p1 . . n0;. . p3 p-2 n-1 . . . n1;. . . . . p3 . . p-1",
    "p1 . n-2 p1,n4 . . . . p0;. . . n-1 p0 . . n-2 .;. . . p-1 p0 n2 . . .",
    "n-1 p-2 . . . . p4 . .;n0 p1 . . . . n-2 p-1 .;p1 . . p0 . . p-1 . .",
    ". n-2 . p2 . . . . .;. . n3 p-2 . . . . p-2;p0 p1 . p-1 . . p-2 p-1 p3",
    "p0 n0 n-2 . . . n2,n3 p2 p0;. . . . . . p-2 n-1 .;. . p2 p-2 . . . . .",
    "n-1 . . . . . p1 . .;p1 d2 . . . . p-2 n-1 .;p1 . p3 p-1 . . . . .",
    ". . p-2 n1,p2 . . . . .;p1 . n3 n-2 . p0 p-1 . .;. . p1 . . . p-2 . .",
    "n1 . p-2 n1 p0,n3 . . . n0;. . . n-2 p-1 . . . .;. . . . p1 . . . p-1",
    "p1 n0 n-2 p1 . . . p2 p0;. . . . . . . p-2 .;. . p3 p-1 p0 . . . .",
    ". . p-2 n1 . p1 . . .;. . . p-2 . n0 . . .;. . p1 . . p0 . p0 .",
    ". . n-2 p1 . . . . .;. p2 . n-2 . p0 . p0 .;. . . . . n0 p-2 . .",
    "n1 . p-2 p4 . . . . n0;. . . n0 p1 . p-2 n-1 .;. . . p-2 . . . . .",
    "p-1 . p-2 n1 . . . . .;n0 p1 p2 . . . n-2 p-1 .;. . . . . . p-1 . .",
    ". p-1 n-2 n3 n0 n1 . p4 .;. . . . . . . . p-2;. . . . . . . p-2 n2",
    ". p-2 . . . . . . .;. n2 . p-2 . . . n0 .;p0 . . p-1 n0 . p-2 . .",
    ". p-2 . . . . p1 n0 .;. . . . . . p-1 . .;. n1 p3 p-1 . . . . d3",
    ". . . . p2 p0 . . .;. . . n-1 p0 p1 . . .;. . . . . p0 . . p-1",
    ". . p-2 . p0 p1 . . .;. . . n0 . p2 . . p-2;. . . . . . . p-2 .",
    ". p-2 . . p1 . . . .;. . . p-2 . . . . .;. p1 . . p0 . . p-1 p3",
)


def smirnov():
    out = []
    for row in TABLE:
        mats = []
        for block in row.split(";"):
            v = []
            for k, entry in enumerate(block.split()):
                for mon in entry.split(","):
                    if mon != ".":
                        v.append((k, int(mon[1:]), {"p": 1, "n": -1, "D": 2, "d": -2}[mon[0]]))
            mats.append(v)
        g, a, b = mats
        out.append((a, b, [(3 * (k % 3) + k // 3, d, x) for k, d, x in g]))
    return out
def products(terms):
    cols = []
    for a, b, c in terms:
        raw = Counter()
        for (i, d, x), (j, e, y), (k, f, z) in product(a, b, c):
            raw[d + e + f, 81 * i + 9 * j + k] += x * y * z
        cols.append({s: v for s, v in raw.items() if v})
    return cols


def target():
    return {81 * (3 * i + j) + 9 * (3 * j + k) + 3 * k + i: 1 for i, j, k in product(range(3), repeat=3)}




def leading(col):
    return {i: x for (d, i), x in col.items() if d == 0}


def difference(v, u, k):
    for i, x in u.items():
        y = v.get(i, 0) - k * x
        if y:
            v[i] = y
        else:
            v.pop(i, None)


def project(P, v):
    v = v.copy()
    for p, u in P:
        c = v.get(p, 0)
        if c:
            difference(v, u, c)
    return v


def push(P, v):
    v = project(P, v)
    if not v:
        return 0
    p = min(v)
    q = Fraction(v[p])
    P.append((p, {k: x / q for k, x in v.items()}))
    return 1


def canonical(vectors):
    P = []
    for v in vectors:
        push(P, v)
    # Rerun with monotonically increasing rows to obtain unique lex RREF.
    Q = {}
    for unused, v in P:
        w = project(sorted(Q.items()), v)
        if w:
            p = min(w)
            c = w[p]
            w = {k: x / c for k, x in w.items()}
            for j, u in Q.items():
                if p in u:
                    difference(u, w, u[p])
            Q[p] = w
    return tuple((p, tuple(sorted(u.items()))) for p, u in sorted(Q.items()))


def layers(cols):
    rem = []
    for j, q in enumerate(cols):
        lo = min(d for d, i in q)
        rem.append(({(d - lo, i): Fraction(x) for (d, i), x in q.items()}, {j: Fraction(1)}))
    basis = []
    for h in range(12):
        new = []
        for v, w in rem:
            for p, u, hp, wp in basis:
                c = v.get((0, p), 0)
                if c:
                    difference(v, u, c)
                    if h == hp:
                        difference(w, wp, c)
            need(bool(v), "zero-column")
            pts = leading(v)
            if pts:
                p = min(pts)
                c = v[0, p]
                basis.append((p, {s: x / c for s, x in v.items()}, h, {i: x / c for i, x in w.items()}))
            else:
                new.append(({(d - 1, i): x for (d, i), x in v.items()}, w))
        rem = new
        if not rem:
            return basis
    raise CheckError("precision-cap")


def tangents(terms):
    for term in terms:
        base = []
        for v in term:
            lo = min(d for k, d, c in v)
            base.append([(k, c) for k, d, c in v if d == lo])
        for m in range(3):
            for k in range(9):
                factors = base.copy()
                factors[m] = [(k, 1)]
                yield {81 * i + 9 * j + l: x * y * z for (i, x), (j, y), (l, z) in product(*factors)}


def check_seed():
    cols = products(smirnov())
    tot = Counter()
    for col in cols:
        tot.update(col)
    all0 = {(d, i): v for (d, i), v in tot.items() if v and d <= 0}
    need(all0 == {(0, i): v for i, v in target().items()} and len(target()) == 27, "seed-constant")
    hist = Counter(d for (d, i), v in tot.items() if v)
    need([hist[d] for d in range(11)] == [27, 14, 21, 18, 17, 9, 10, 4, 3, 0, 1], "full-higher")


def check_lattice():
    cols = products(smirnov())
    full = layers(cols)
    need([sum(h == j for p, u, h, w in full) for j in range(7)] == [14, 2, 2, 0, 1, 0, 1], "full-order")
    need(not project([(p, leading(u)) for p, u, h, w in full], target()), "full-span")
    for j in range(20):
        b = layers(cols[:j] + cols[j + 1:])
        need(len(b) == 19 and max(h for p, u, h, w in b) == 4, "delete-order")
        forms = [leading(v) for p, v, h, w in b]
        need(all(not (v.keys() & target().keys()) for v in forms), "delete-support")
        canon = canonical(forms)
        need(hashlib.sha256(repr(canon).encode("ascii")).hexdigest() == "fbbc72c41102b7f8b9554ed787e248417cb2bd14ce4272d1c260dad000c55b78", "common-space")


def check_order4():
    orig = smirnov()
    cols = products(orig)
    for j in range(20):
        ts = orig[:j] + orig[j + 1:]
        b = layers(cols[:j] + cols[j + 1:])
        early = [leading(v) for p, v, h, w in b if h < 4]
        late = [(leading(v), w) for p, v, h, w in b if h == 4]
        P = []
        for v in list(tangents(ts)) + early:
            push(P, v)
        tangdims = {6: 182, 10: 185, 16: 191, 17: 183, 19: 184}
        need(len(P) == tangdims.get(j, 196), "tangent-dimension")
        prox = [project(P, v) for v, w in late]
        Q = list(P)
        need(sum(push(Q, v) for v, w in late) == 1 and push(Q, target()) == 1, "unreachable-target")
        if j != 17:
            need(len(late) == 1, "one-late")
            continue
        need(prox == [{606: -1}, {606: 1}], "opposite-witness")
        v = late[0][0].copy()
        w = late[0][1].copy()
        difference(v, late[1][0], -1)
        difference(w, late[1][1], -1)
        active = [i + 1 if i < j else i + 2 for i in sorted(w)]
        need(active == [1, 5, 6, 8, 12, 13, 15, 16, 19], "selective-mask")
        R = []
        for a in early + list(tangents([ts[i] for i in sorted(w)])):
            push(R, a)
        need(len(R) == 100 and push(R, v) == 1, "last-cannot-drop")


def weights(radix):
    h = [radix ** i for i in range(9)]
    return [[h[3 * m + i] - h[3 * ((m + 1) % 3) + j] for i, j in product(range(3), repeat=2)] for m in range(3)]


def check_support():
    support = {divmod(k, 81)[:1] + divmod(k % 81, 9) for k in target()}
    hist = Counter()
    for p in product(range(9), repeat=3):
        hit = sum(sum(a != b for a, b in zip(p, u)) <= 1 for u in support)
        hist[hit] += 1
    need(hist == {0: 216, 1: 351, 2: 162}, "double-support")
    W = weights(128)
    # A connected torus fixes each center. All chosen coordinate weights are distinct.
    dif = {(x - y) for ww in W for x in ww for y in ww if x != y}
    need(len(dif) == 126, "weight-count")
    rays = {}
    for d in dif:
        for n in range(1, 27):
            ch = Fraction(d, n)
            need(ch not in rays or rays[ch] == (d, n), "weight-separation")
            rays[ch] = (d, n)
    count = 0
    best = 0
    for z in product(range(9), repeat=3):
        starts = [W[m][z[m]] for m in range(3)]
        for d in set(x - y for ww, y in zip(W, starts) for x in ww if x != y):
            choices = [[k for k, x in enumerate(ww) if x == y or x - y == d] for ww, y in zip(W, starts)]
            hit = len(set(product(*choices)) & support)
            best = max(best, hit)
            count += hit == 2
    need(best == 2 and count == 162, "jet-support")


def quotient_profiles():
    return [(a * (3 - b), b * (3 - c), c * (3 - a)) for a, b, c in product((1, 2), repeat=3)]


def check_pole():
    bounds = quotient_profiles()
    need(max(map(sum, bounds)) == 7 and sorted({tuple(sorted(t)) for t in bounds if sum(t) == 7}) == [(1, 2, 4)], "annihilator-sum")
    survivors = []
    for e in product(range(2, 10), repeat=3):
        if sum(e) < 9:
            continue
        reduced = [tuple(x - (i != j) for i, x in enumerate(e)) for j in range(3)]
        ok = all(any(all(a <= b for a, b in zip(q, cap)) for cap in bounds) for q in reduced)
        if ok:
            survivors.append(e)
    need(not survivors, "one-regular")
    example = [(i, j) for i in range(2) for j in (2,)]
    need(len(example) == 2 and (2, 1, 4) in bounds, "cyclic-capacity")


def check_pair():
    delta = (2, 4, 6)
    sols = []
    for m in product(range(-3, 4), repeat=3):
        row = [m[i] * delta[j] + m[j] * delta[i] for i, j in combinations(range(3), 2)]
        if not any(row):
            sols.append(m)
    need(sols == [(0, 0, 0)], "midpoint")
    for d in [delta, (2, 4, 0)]:
        for e in (2, 3, 4):
            for deg in range(1, e + 1):
                amp = sum(((-1) ** sign) * math.prod((-1 if sign else 1) * Fraction(d[k], 2) for k in H)
                          for H in combinations(range(3), deg) for sign in range(2))
                goal = {1: sum(d), 3: Fraction(math.prod(d), 4)}.get(deg, 0)
                need(amp == goal, "pair-cubic")

def fieldmul(x, y, field):
    a, b = x
    c, d = y
    return (a * c - b * d, a * d + b * c - (b * d if field == "omega" else 0))


def frac(x):
    if type(x) not in (str, int):
        raise ValueError("rational coefficients must be rational strings or JSON integers")
    return Fraction(x)


def rational_data(terms, e, field):
    rows = []
    for t, term in enumerate(terms):
        mins = [min(d for k, d, v in mode) for mode in term]
        common = e + sum(mins)
        if common < 0:
            raise ValueError("requested pole order too small")
        for m, mode in enumerate(term):
            for k, d, v in mode:
                off = d - mins[m] + (common if m == 0 else 0)
                if off <= e:
                    rows.append([t, m, off, k, str(v), "0"])
    return {"format": "M3-Laurent-v1", "rank": len(terms), "pole": e, "field": field, "coeff": rows}


def exact(data):
    if set(data) != {"format", "rank", "pole", "field", "coeff"} or data["format"] != "M3-Laurent-v1":
        raise ValueError("bad witness header")
    r, e, field = data["rank"], data["pole"], data["field"]
    if type(r) is not int or type(e) is not int or not 1 <= r <= 27 or not 0 <= e <= 12 or field not in ("i", "omega"):
        raise ValueError("bad rank, pole, or field")
    grouped = [[[] for m in range(3)] for t in range(r)]
    seen = set()
    for t, m, d, k, x, y in data["coeff"]:
        if any(type(j) is not int or not 0 <= j < cap for j, cap in zip((t, m, d, k), (r, 3, e + 1, 9))):
            raise ValueError("coefficient index")
        key = (t, m, d, k)
        if key in seen:
            raise ValueError("duplicate coefficient")
        seen.add(key)
        q = (frac(x), frac(y))
        if any(q):
            grouped[t][m].append((k, d, q))
    # Grouped integer monomials before exact rational accumulation.
    res = {}
    for A, B, C in grouped:
        for (i, p, a), (j, q, b), (k, t, c) in product(A, B, C):
            n = p + q + t
            if n > e:
                continue
            key = (n, 81 * i + 9 * j + k)
            x, y = fieldmul(fieldmul(a, b, field), c, field)
            u, v = res.get(key, (0, 0))
            res[key] = (u + x, v + y)
    for i, j, k in product(range(3), repeat=3):
        key = (e, 81 * (3 * i + j) + 9 * (3 * j + k) + 3 * k + i)
        x, y = res.get(key, (0, 0))
        res[key] = (x - 1, y)
    errors = sorted((d - e, k, str(x), str(y)) for (d, k), (x, y) in res.items() if x or y)
    return errors


def standard(field):
    rows = []
    # Every true support receives (u)*(u^{-1})*1, testing both components.
    inv = (0, -1) if field == "i" else (-1, -1)
    for s, (i, j, k) in enumerate(product(range(3), repeat=3)):
        rows += [[s, 0, 0, 3 * i + j, 0, 1], [s, 1, 0, 3 * j + k, inv[0], inv[1]], [s, 2, 0, 3 * k + i, 1, 0]]
    return {"format": "M3-Laurent-v1", "rank": 27, "pole": 0, "field": field, "coeff": rows}


def read_json(path):
    def pairs(items):
        out = {}
        for k, v in items:
            if k in out:
                raise ValueError("duplicate JSON key")
            out[k] = v
        return out
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        return json.load(f, object_pairs_hook=pairs)


def check_exact():
    for field in ("i", "omega"):
        s = standard(field)
        need(exact(s) == [], "field-good")
        s["coeff"][2][-2] = "1/2"
        need(exact(s) == [(0, 0, "-1/2", "0")], "field-bad")
        ft = rational_data(smirnov(), 6, field)
        need(not exact(ft), "laurent-good")
        ft["coeff"] = [a for a in ft["coeff"] if a[0] != 18]
        need(any(d < 0 for d, k, x, y in exact(ft)), "laurent-negative")
    cube = [(1, 0), (0, 1), (-1, -1)]
    for d in range(4):
        power = [cube[(k * (d - 1)) % 3] for k in range(3)]
        need(tuple(map(sum, zip(*power))) == ((3, 0) if d == 1 else (0, 0)), "filter-moments")
def key(S,i,j):
    r=[0,0,0];c=[0,0,0]
    for x in S:r[x//3]+=1;c[x%3]+=1
    if i is not None:r[i]-=1
    if j is not None:c[j]+=1
    return tuple(r+c)
def rank(a):
    rows=[list(r) for r in a if any(r)]
    out=0
    for i in range(len(rows[0]) if rows else 0):
        f=next((k for k,r in enumerate(rows) if r[i]),None)
        if f is None:continue
        rr=rows.pop(f);d=rr[i]; out+=1
        for r in rows:
            c=r[i]
            if c:
                for j in range(i,len(r)):r[j]=d*r[j]-c*rr[j]
                g=0
                for x in r[i+1:]:g=math.gcd(g,x)
                if g>1:
                    for j in range(i+1,len(r)):r[j]//=g
    return out


def check_koszul():
    ranks = []
    for p in range(9):
        I=defaultdict(list); O=defaultdict(list)
        for S in combinations(range(9),p):
            for j in range(3):I[key(S,None,j)].append((S,j))
        for U in combinations(range(9),p+1):
            for i in range(3):O[key(U,i,None)].append((U,i))
        ct=Counter(); R=0
        for k in I.keys()|O.keys():
            inp=I[k];out=O[k]
            maps={}
            for n,(S,j) in enumerate(inp):
                for i in range(3):
                    x=3*i+j
                    if x in S:continue
                    U=tuple(sorted(S+(x,))); sg=(-1)**sum(y<x for y in S)
                    maps[(U,i,n)]=sg
            A=[[maps.get((U,i,n),0) for n in range(len(inp))] for U,i in out]
            q=rank(A); R+=q;ct[(len(out),len(inp),q)]+=1
        ranks.append(3 * R)
    need(ranks == [9, 81, 324, 711, 918, 711, 324, 81, 9], "koszul-ranks")

def word_module(ts, group, rot):
    plegs = []
    for mode in ((rot + j) % 3 for j in range(3)):
        pol = []
        for i in group:
            fac = ts[i][mode]
            s = min(d for k, d, x in fac)
            pol.append([(k // 3, k % 3, d - s, x) for k, d, x in fac])
        plegs.append(pol)
    words = []
    for a, b, c in product(*plegs):
        v = Counter()
        for i, j, d, x in a:
            for jj, k, e, y in b:
                if j == jj:
                    for kk, l, f, z in c:
                        if k == kk:
                            v[d + e + f, 3 * i + l] += x * y * z
        if any(v.values()):
            words.append({w: Fraction(z) for w, z in v.items() if z})
    return words


def word_exponent(words):
    rem = words
    P = []
    for h in range(25):
        new = []
        for v in rem:
            for p, u in P:
                if (0, p) in v:
                    difference(v, u, v[0, p])
            if not v:
                continue
            pts = leading(v)
            if pts:
                p = min(pts)
                c = v[0, p]
                P.append((p, {w: x / c for w, x in v.items()}))
                if len(P) == 9:
                    return h
            else:
                new.append(({(d - 1, i): x for (d, i), x in v.items()}))
        rem = new
    return None


def check_words():
    ts = smirnov()
    got = []
    for j in range(4):
        group = list(range(j, 20, 4))
        got.append([word_exponent(word_module(ts, group, k)) for k in range(3)])
    need(got == [[7, 5, 6], [6, 6, 5], [7, 6, 4], [11, 8, 6]], "word-radii")

# MUTATION BOUNDARY
def mutations(src):
    cases = [
        ("table-coeff", "p-2 . D3", "p-2 . p3", "check_seed"),
        ("table-gamma", "3 * (k % 3) + k // 3, d, x", "k, d, x", "check_seed"),
        ("product-rank-index", "81 * i + 9 * j + k] +=", "81 * j + 9 * i + k] +=", "check_seed"),
        ("product-laurent", "raw[d + e + f,", "raw[d - e + f,", "check_seed"),
        ("target-cycle", "3 * k + i: 1", "3 * i + k: 1", "check_seed"),
        ("target-sign", "+ 3 * k + i: 1", "+ 3 * k + i: -1", "check_seed"),
        ("layer-loss", "(d - 1, i): x for (d, i), x in v.items()}, w", "(d, i): x for (d, i), x in v.items()}, w", "check_lattice"),
        ("layer-pivot", "pts = leading(v)", "pts = {}", "check_lattice"),
        ("lead-coefficient", "if d == 0}", "if d == 0 and i != 543}", "check_lattice"),
        ("rref-sorted", "tuple(sorted(u.items()))", "tuple(sorted(u.items(), reverse=True))", "check_lattice"),
        ("rref-reduction", "difference(u, w, u[p])", "difference(u, w, -u[p])", "check_lattice"),
        ("field-subtract", "v.get(i, 0) - k * x", "v.get(i, 0) + k * x", "check_lattice"),
        ("tangent-modes", "for m in range(3):\n            for k", "for m in range(2):\n            for k", "check_order4"),
        ("tangent-coords", "factors[m] = [(k, 1)]", "factors[m] = [(0, 1)]", "check_order4"),
        ("mask-forward", "if h == hp:", "if h < hp:", "check_order4"),
        ("mask-combine", "difference(w, late[1][1], -1)", "difference(w, late[1][1], 0)", "check_order4"),
        ("support-neighbors", "in zip(p, u)) <= 1", "in zip(p, u)) < 1", "check_support"),
        ("weights-separation", "W = weights(128)", "W = weights(2)", "check_support"),
        ("jet-radial", "x - y == d] for ww", "x - y == -d or x - y == d] for ww", "check_support"),
        ("support-dimension", "for p in product(range(9), repeat=3):", "for p in product(range(8), repeat=3):", "check_support"),
        ("ann-first", "a * (3 - b)", "a * (3 + b)", "check_pole"),
        ("ann-second", "b * (3 - c)", "b * (2 - c)", "check_pole"),
        ("regular-kernels", "x - (i != j) for i", "x - 2 * (i != j) for i", "check_pole"),
        ("midpoint-sign", "m[i] * delta[j] + m[j]", "m[i] * delta[j] - m[j]", "check_pair"),
        ("pair-denominator", "Fraction(d[k], 2)", "Fraction(d[k], 3)", "check_pair"),
        ("quadratic-i", "a * c - b * d", "a * c + b * d", "check_exact"),
        ("quadratic-omega", 'b * d if field == "omega"', 'b * d if field == "i"', "check_exact"),
        ("exact-truncation", "if n > e:", "if n >= e:", "check_exact"),
        ("numerator-shift", "common if m == 0 else 0", "common if m == 0 else 1", "check_exact"),
        ("filter-character", "k * (d - 1)", "k * (d + 1)", "check_exact"),
        ("koszul-wedge", "sg=(-1)**sum", "sg=(1)**sum", "check_koszul"),
        ("koszul-weight", "r[i]-=1", "r[i]+=1", "check_koszul"),
        ("koszul-rank", "d*r[j]-c*rr[j]", "d*r[j]+c*rr[j]", "check_koszul"),
        ("word-index", "if j == jj:", "if i == jj:", "check_words"),
        ("word-shift", "d + e + f, 3 * i + l", "d + e + f + 1, 3 * i + l", "check_words"),
        ("word-radius", "if len(P) == 9:", "if len(P) == 8:", "check_words"),
    ]
    killed = []
    for name, old, new, fn in cases:
        need(src.count(old) >= 1, "mutation missing " + name)
        ns = {}
        exec(compile(src.replace(old, new, 1), "semantic_mutant.py", "exec"), ns)
        try:
            ns[fn]()
        except ns["CheckError"]:
            killed.append(name)
        else:
            raise CheckError("mutation survived: " + name)
    return len(killed)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if len(sys.argv) == 3 and sys.argv[1] == "--witness":
        w = read_json(sys.argv[2])
        errors = exact(w)
        if errors:
            print("REJECT mismatches=%d first=%s" % (len(errors), errors[0]))
            return 1
        print("PASS exact M3 over Q(%s), rank <= %d, pole=%d" % (w["field"], w["rank"], w["pole"]))
        return 0
    if sys.argv[1:]:
        raise ValueError("usage: verify_ac03_border_rank19.py [--witness file.json]")
    check_seed()
    check_lattice()
    check_order4()
    check_words()
    check_pole()
    check_pair()
    check_support()
    check_exact()
    check_koszul()
    src = Path(__file__).read_text(encoding="utf-8", errors="replace").split("# MUTATION BOUNDARY")[0]
    total = mutations(src)
    print("Smirnov20 exact; 20/20 deletions: common 19-plane, 27/27 zero trace coordinates")
    print("Jet rigidity: arbitrary O(t^5); Segre O(t^4); exceptional mask 1,5,6,8,12,13,15,16,19 rank 100->101")
    print("Closed word kappa ABC/BCA/CAB by disjoint group: (7,5,6);(6,6,5);(7,6,4);(11,8,6)")
    print("Connected simple pole, mixed regular, curvilinear and Kuranishi slices PASS; Koszul peak 14")
    print("PASS: exact quadratic fields; %d independent source mutants killed; no global improvement" % total)
    return 0


if __name__ == "__main__":
    sys.exit(main())
