"""Exact small-category audit. No database or algebra-system input is used."""
import itertools
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Discrepancy(Exception):
    pass


def ck(test, tag):
    if not test:
        raise Discrepancy(tag)


def red(x, p):
    return x % 2 if p else x


def unit(x, p):
    return 1 if p else (x if x in (-1, 1) else Fraction(1, x))


def rr(rows, n, p):
    a = [[red(x, p) for x in row] for row in rows if any(row)]
    piv = []
    for j in range(n):
        i = len(piv)
        k = next((k for k in range(i, len(a)) if a[k][j]), None)
        if k is None:
            continue
        a[i], a[k] = a[k], a[i]
        inv = unit(a[i][j], p)
        a[i] = [red(x * inv, p) for x in a[i]]
        for k in range(len(a)):
            if k != i and a[k][j]:
                h = a[k][j]
                a[k] = [red(x - h * y, p) for x, y in zip(a[k], a[i])]
        piv.append(j)
    return a[:len(piv)], piv


def kernel(rows, n, p):
    e, piv = rr(rows, n, p)
    free = [j for j in range(n) if j not in piv]
    basis = []
    for j in free:
        v = [0] * n
        v[j] = 1
        for i, row in zip(piv, e):
            v[i] = red(-row[j], p)
        basis.append(v)
    return basis, free


def points(n, edges):
    rel = {(i, i) for i in range(n)} | set(edges)
    for k in range(n):
        rel.update((i, j) for i in range(n) for j in range(n) if (i, k) in rel and (k, j) in rel)
    return frozenset(rel)


def opp(rel):
    return frozenset((b, a) for a, b in rel)


def vertices(rel):
    return range(sum(a == b for a, b in rel))


def up(rel, i):
    return frozenset(b for a, b in rel if a == i)


def thin(rel, s):
    d = [int(i in s) for i in vertices(rel)]
    m = {(a, b): [[1] * d[a]] * d[b] for a, b in rel if a != b}
    return d, m


def cover(rel, rep, p):
    # A basis arrow a->b exists per pair in rel; concatenation is zero for missing endpoints.
    d, maps = rep
    gens = []
    for v in vertices(rel):
        rad = [list(c) for (a, b), f in maps.items() if b == v for c in zip(*f)]
        piv = rr(rad, d[v], p)[1]
        gens.extend((v, j) for j in range(d[v]) if j not in piv)
    ix = {b: [k for k, (v, _) in enumerate(gens) if (v, b) in rel] for b in vertices(rel)}
    ker = {}
    free = {}
    for b, ix_b in ix.items():
        ev = []
        for u in range(d[b]):
            row = []
            for k in ix_b:
                v, j = gens[k]
                row.append(int(j == u) if v == b else maps[v, b][u][j])
            ev.append(row)
        ker[b], free[b] = kernel(ev, len(ix_b), p)
        ck(len(ker[b]) + d[b] == len(ix_b), "cover not onto")
    kd = [len(ker[b]) for b in vertices(rel)]
    km = {}
    for a, b in maps:
        pos = {k: j for j, k in enumerate(ix[a])}
        def push(k, v):
            return v[pos[k]] if k in pos else 0
        km[a, b] = [[push(ix[b][j], v) for v in ker[a]] for j in free[b]]
        # Kernel stability and coordinate reconstruction; checks exactness at every vertex.
        for t, v in enumerate(ker[a]):
            full = [push(k, v) for k in ix[b]]
            reco = [red(sum(km[a, b][u][t] * w[i] for u, w in enumerate(ker[b])), p) for i in range(len(full))]
            ck(reco == full, "kernel not natural")
    emb = [[dict(zip(ix[b], w)) for w in ker[b]] for b in vertices(rel)]
    return gens, (kd, km), emb


def resolution(rel, module, p):
    levels, diffs = [], []
    emb = None
    while any(module[0]):
        gens, module, nxt = cover(rel, module, p)
        if emb is not None:
            coeffs = [emb[v][j] for v, j in gens]
            diffs.append(coeffs)
            for (v, _), co in zip(gens, coeffs):
                ck(all(levels[-1][k] != v for k in co if co[k]), "differential not radical")
        levels.append([v for v, _ in gens])
        emb = nxt
        ck(len(levels) <= len(vertices(rel)), "directed resolution too long")
    return levels, diffs


def hom_to_projective(res, support, p):
    # Yoneda identifies each Hom(P(v),P(y)) with the stalk at v.
    levels, diffs = res
    dims = [sum(v in support for v in lev) for lev in levels]
    ranks = [0]
    previous = None
    for i, co in enumerate(diffs):
        cols = [k for k, w in enumerate(levels[i]) if w in support]
        mat = [[mp.get(k, 0) for k in cols] for v, mp in zip(levels[i+1], co) if v in support]
        if previous:
            for row in mat:
                for col in zip(*previous):
                    ck(red(sum(a*b for a, b in zip(row, col)), p) == 0, "Hom square nonzero")
        ranks.append(len(rr(mat, len(cols), p)[1]))
        previous = mat
    ranks.append(0)
    return [v - ranks[i] - ranks[i+1] for i, v in enumerate(dims)]


def grade(e):
    ck(any(e) and min(e) >= 0, "nonzero module needs a grade")
    return next(i for i, t in enumerate(e) if t)


def ext(rel, support, p):
    res = resolution(rel, thin(rel, support), p)
    cols = [hom_to_projective(res, up(rel, y), p) for y in vertices(rel)]
    return [sum(col) for col in zip(*cols)]


def injterms(rel, p):
    # D sends the left projective resolution of D(P(y)) to a right injective coresolution.
    terms = []
    for y in vertices(rel):
        op = opp(rel)
        levels, _ = resolution(op, thin(op, up(rel, y)), p)
        for i, lev in enumerate(levels):
            if i == len(terms):
                terms.append(Counter())
            terms[i].update(lev)
    return terms


def thin_hom(rel, s, t, pinned=frozenset()):
    # Naturality for thin modules is a system of differences and zero pins, in any field.
    both = s & t
    parent = {v: v for v in both | {-1}}
    def root(v):
        while parent[v] != v:
            v = parent[v]
        return v
    def join(i, j):
        parent[root(i)] = root(j)
    for v in pinned & both:
        join(v, -1)
    for a, b in rel:
        if a != b and a in s and b in t:
            join(a if a in t else -1, b if b in s else -1)
    return len({root(v) for v in both} - {root(-1)})


def extrema(rel, s, greatest):
    sols = [i for i in s if all(((j, i) if greatest else (i, j)) in rel for j in s)]
    return sols[0] if len(sols) == 1 else None


def tables(rel):
    vs = vertices(rel)
    down = opp(rel)
    me, jo = {}, {}
    for a in vs:
        for b in vs:
            me[a, b] = extrema(rel, up(down, a) & up(down, b), True)
            jo[a, b] = extrema(rel, up(rel, a) & up(rel, b), False)
    return me, jo


def upper_sets(rel):
    vs = vertices(rel)
    for mask in range(1, 1 << len(vs)):
        s = frozenset(i for i in vs if mask & (1 << i))
        if all(b in s for a, b in rel if a in s):
            yield s


def canonical(rel, n):
    blocks = {}
    for i in range(n):
        signature = (sum(b == i for a, b in rel), sum(a == i for a, b in rel))
        blocks.setdefault(signature, []).append(i)
    orders = [itertools.permutations(blocks[k]) for k in sorted(blocks)]
    def encode(pieces):
        perm = sum(pieces, ())
        return tuple(sum(1 << j for j, b in enumerate(perm) if (a, b) in rel) for a in perm)
    return min(encode(a) for a in itertools.product(*orders))


def posets(n):
    # Add a maximal vertex to each smaller unlabeled poset, above any order ideal.
    seen = {(): frozenset()}
    for k in range(n):
        following = {}
        for rel in seen.values():
            ideals = [frozenset()] + list(upper_sets(opp(rel)))
            for ds in ideals:
                nxt = rel | {(i, k) for i in ds} | {(k, k)}
                code = canonical(nxt, k+1)
                if code not in following:
                    following[code] = nxt
        seen = following
    return tuple(seen.values())


def bounded(rel):
    n = len(vertices(rel)) + 2
    return points(n, {(a+1, b+1) for a, b in rel} | {(0, j) for j in range(n)} | {(j, n-1) for j in range(n)})


def cov(rel, v):
    return {y for y in up(rel, v) if y != v and not any(
        z not in (v, y) and (z, y) in rel for z in up(rel, v))}


def audit_lattice(rel, p):
    algebra(rel)
    vs = vertices(rel)
    me, jo = tables(rel)
    ck(None not in me.values() and None not in jo.values(), "not lattice")
    dist = all(me[x, jo[y, z]] == jo[me[x, y], me[x, z]] for x, y, z in itertools.product(vs, repeat=3))
    terms = injterms(rel, p)
    down = opp(rel)
    ucount = obs = nonprincipal = 0
    for s in upper_sets(rel):
        lb = set(vs).intersection(*(up(down, a) for a in s))
        b = extrema(rel, lb, True)
        pr = up(rel, b)
        for y in vs:
            target = up(rel, y)
            h, h0 = thin_hom(rel, s, target), thin_hom(rel, pr, target)
            ck(h == h0 and h == int((y, b) in rel), "restriction dimensions")
            ck(thin_hom(rel, pr, target, s) == 0, "restriction kernel")
        ucount += 1
    for x in vs:
        e = ext(rel, {x}, p)
        ck(all((e[i] if i < len(e) else 0) == term[x] for i, term in enumerate(terms)), "Bass multiplicity")
        ck(len(e) <= len(terms) or not any(e[len(terms):]), "Bass tail")
        covers = cov(rel, x)
        if len(covers) != 1:
            continue
        c = next(iter(covers))
        ck(up(rel, x) - {x} == up(rel, c), "principal radical")
        res = resolution(rel, thin(rel, {x}), p)
        ck(res[0] == [[x], [c]], "simple resolution")
        ck(hom_to_projective(res, up(rel, c), p) == [0, 1], "Ext to cover")
        ck(len(terms) > 1 and terms[1][x] > 0, "I1 occurrence")
        s = set(vs) - up(down, x)
        b = extrema(rel, set(vs).intersection(*(up(down, a) for a in s)), True)
        if (b, x) in rel:
            nonprincipal += 1
            w = up(rel, b) & up(down, x)
            ck(bool(w) and w == up(rel, b) - s, "quotient support")
            ck(all(v in w for u, v in rel if u in w and (v, x) in rel), "injective embedding")
            e = ext(rel, w, p)
            ck(e[:2] == [0, 0] and any(e[2:]), "interval Ext")
            obs += 1
    ck(bool(obs) != dist and obs == nonprincipal, "distributivity vs actual obstruction")
    perfect = 0
    if dist:
        grades = [ext(rel, up(down, x), p) for x in vs]
        perfect = int(all(next(i for i, a in enumerate(v) if a) == len(v)-1 for v in grades))
        klass = all(len(cov(rel, a)) >= len(cov(rel, b)) for a in vs for b in cov(rel, a))
        ck(perfect == int(klass), "distributive classification")
    return int(dist), obs, ucount, perfect


def serial(n, largest, p):
    # Linearly oriented Nakayama quotient; every indecomposable is a surviving interval.
    r = frozenset((a, b) for a in range(n) for b in range(a, largest[a]+1))
    terms = injterms(r, p)
    grades, dims = {}, {}
    for i, j in r:
        w = frozenset(range(i, j+1))
        e = ext(r, w, p)
        grades[i, j] = next(k for k, a in enumerate(e) if a)
        dims[i, j] = len(e)-1
        ck(e[-1] > 0, "top Ext")
    pure, regular = True, True
    for i, term in enumerate(terms):
        for v in term:
            lo = min(up(opp(r), v))
            regular &= dims[lo, v] <= i
            pure &= all(grades[t, v] == i for t in range(lo, v+1))
    d = max(dims[v, v] for v in range(n))
    if pure:
        for i, j in r:
            ck(grades[i, j] == min(grades[t, t] for t in range(i, j+1)), "minimum constituent")
        for v in range(n):
            g = grades[v, v]
            ck(g == dims[v, v] and [i for i, t in enumerate(terms) if t[v]] == [g], "simple perfect")
        ck(all(dims[min(up(opp(r), v)), v] == 0 for v in terms[0]), "I0 projective")
        ck(d > 2 or regular, "low global dimension")
    return d, pure, regular, tuple(tuple(sorted(t.items())) for t in terms)


def fixtures():
    m3 = bounded(points(3, []))
    n5 = bounded(points(3, [(0, 1)]))
    return m3, n5


def probe():
    m3, n5 = fixtures()
    for p in (0, 2):
        mat = [[2, 1, 0], [0, 1, 1]]
        k, f = kernel(mat, 3, p)
        ck(k == ([[Fraction(1, 2), -1, 1]] if not p else [[1, 0, 0]]), "rational and binary kernel")
        ck(f == ([2] if not p else [0]), "free coordinates")
        for r, expected in [(m3, 3), (n5, 1)]:
            d, o, _, _ = audit_lattice(r, p)
            ck(d == 0 and o == expected, "five point obstruction counts")
        ck(audit_lattice(bounded(points(2, [])), p) == (1, 0, 5, 1), "square distributive")
        ck(audit_lattice(points(1, []), p) == (1, 0, 1, 1), "singleton")
        ck(serial(3, [1, 2, 2], p)[:3] == (2, False, True), "radical square zero A3")
        ck(serial(4, [3, 3, 3, 3], p)[:3] == (1, True, True), "hereditary A4")
    ck(tuple(len(posets(k)) for k in range(4)) == (1, 1, 2, 5), "unlabeled posets")


def full():
    probe()
    all_l = [[points(1, [])]]
    for n in range(7):
        ps = posets(n)
        ck(len(ps) == (1, 1, 2, 5, 16, 63, 318)[n], "interior poset census")
        batch = []
        for r in ps:
            z = bounded(r)
            me, jo = tables(z)
            if None not in me.values() and None not in jo.values():
                batch.append(z)
        all_l.append(batch)
    ck([len(b) for b in all_l] == [1, 1, 1, 2, 5, 15, 53, 222], "lattice census")
    extra = [points(9, [(a, b) for a in range(9) for b in range(9) if a % 3 <= b % 3 and a // 3 <= b // 3]),
             bounded(points(7, [])), bounded(points(7, [(0, 1), (1, 2)]))]
    for p in (0, 2):
        cnt = Counter()
        for n, batch in enumerate(all_l):
            data = [audit_lattice(r, p) for r in batch]
            for k in range(4):
                cnt[k] += sum(row[k] for row in data)
            print("field", p, "size", n+1, "lattices", len(batch), "distributive", sum(z[0] for z in data))
        print("total dist witnesses upper_sets classified_pure", *(cnt[k] for k in range(4)))
        print("order-nine extras", [audit_lattice(r, p) for r in extra])
        # Two maxima: two free scalars on {1,2} rather than one from P(0).
        vee = points(3, [(0, 1), (0, 2)])
        ck(thin_hom(vee, {1, 2}, up(vee, 0)) == 2 and thin_hom(vee, up(vee, 0), up(vee, 0)) == 1,
           "nonlattice restriction failure")
        # A unique top but no greatest common lower bound for vertices 2 and 3.
        bow = points(5, [(0, 2), (1, 2), (0, 3), (1, 3), (2, 4), (3, 4)])
        ck(tables(bow)[0][2, 3] is None, "missing meet")
        print("nonlattice injective terms", [len(injterms(r, p)) for r in (vee, bow)])
        serials = [(1, [0]), (4, [3]*4), (3, [1, 2, 2]), (4, [1, 2, 3, 3]), (4, [2, 2, 3, 3])]
        print("serial (gldim,pure,AR,multiplicities)", [serial(n, a, p) for n, a in serials])


def multiply(rel, f, g):
    if f is None or g is None:
        return None
    a, b = f
    u, v = g
    return (a, v) if b == u and (a, v) in rel else None


def algebra(rel):
    # Explicit basis structure constants, including the monomial zero relations.
    prod = {(f, g): multiply(rel, f, g) for f in rel for g in rel}
    for a, b in rel:
        f = (a, b)
        ck(prod[(a, a), f] == f and prod[f, (b, b)] == f, "idempotent units")
        for g in rel:
            if b == g[0]:
                for h in rel:
                    if g[1] == h[0]:
                        ck(multiply(rel, prod[f, g], h) == multiply(rel, f, prod[g, h]), "associativity")
            else:
                ck(prod[f, g] is None, "orthogonality")
    return prod


def square_case(p):
    # The commutative-square bound quiver, with a genuine pure degree-two case.
    r = bounded(points(2, []))
    prod = algebra(r)
    ck(prod[(0, 1), (1, 3)] == prod[(0, 2), (2, 3)] == (0, 3), "square relation")
    g = [grade(ext(r, {v}, p)) for v in range(4)]
    ck(g == [2, 1, 1, 0], "square simple grades")
    for side in (r, opp(r)):
        terms = injterms(side, p)
        ck(len(terms) == 3, "square has three terms")
        for i, term in enumerate(terms):
            for v in term:
                s = up(opp(side), v)
                e = ext(side, s, p)
                ck(len(e) - 1 == i and e[-1] > 0, "square term degree")
                # All submodules of one thin summand: precisely its relative upper subsets.
                for m in range(1, 1 << len(s)):
                    w = frozenset(a for j, a in enumerate(sorted(s)) if m & (1 << j))
                    if all(b in w for a, b in side if a in w and b in s):
                        ex = ext(side, w, p)
                        ck(next(j for j, t in enumerate(ex) if t) == i, "square submodule grade")
                        if i:
                            ck(len(ex) == i+1, "square positive term submodule Ext concentrated")
    # All convex thin subquotients, including the branching fork.
    for m in range(1, 16):
        s = {j for j in range(4) if m & (1 << j)}
        if all(b in s for a, b in r for u, c in r if u == b and a in s and c in s):
            ex = ext(r, s, p)
            ck(next(t for t, z in enumerate(ex) if z) == min(g[v] for v in s), "square constituent grade")


def extra_probe():
    chain = points(3, [(0, 1), (1, 2)])
    ck((0, 2) in chain and (2, 0) not in chain, "transitive closure")
    ck(up(chain, 0) == {0, 1, 2} and up(opp(chain), 0) == {0}, "orientation")
    ck((tables(chain)[0][0, 2], tables(chain)[1][0, 2]) == (0, 2), "lattice operations")
    ck(cov(chain, 0) == {1}, "covers not transitive")
    ck(set(upper_sets(chain)) == {frozenset(range(k, 3)) for k in range(3)}, "upper set enumeration")
    r = frozenset(chain - {(0, 2)})
    ck(algebra(r)[(0, 1), (1, 2)] is None, "zero length-two product")
    for p in (0, 2):
        square_case(p)
    ck(thin_hom(chain, {1, 2}, {0, 1, 2}, {2}) == 0, "pinned scalar")
    ck(thin_hom(chain, {1, 2}, {1}) == 1 and thin_hom(chain, {1}, {1, 2}) == 0, "thin naturality")
    ck(thin_hom(chain, set(), set()) == 0, "zero Hom")


MUTATIONS = [
    ("x % 2 if p else x", "x if p else x"),
    ("Fraction(1, x)", "Fraction(x, 1)"),
    ("x - h * y", "x + h * y"),
    ("if k != i and a[k][j]:", "if k > i and a[k][j]:"),
    ("v[i] = red(-row[j], p)", "v[i] = red(row[j], p)"),
    ("v[j] = 1", "v[j] = 0"),
    ("if (i, k) in rel and (k, j) in rel", "if (i, k) in rel and (j, k) in rel"),
    ("(b, a) for a, b in rel", "(a, b) for a, b in rel"),
    ("b for a, b in rel if a == i", "a for a, b in rel if b == i"),
    ("[int(i in s) for i in vertices(rel)]", "[int(i not in s) for i in vertices(rel)]"),
    ("[[1] * d[a]] * d[b]", "[[0] * d[a]] * d[b]"),
    ("if b == v for c in zip(*f)", "if b != v and False for c in zip(*f)"),
    ("if j not in piv)", "if j not in piv and j != 0)"),
    ("int(j == u) if v == b", "int(j != u) if v == b"),
    ("return v[pos[k]] if k in pos else 0", "return 0 if k in pos else 0"),
    ("levels.append([v for v, _ in gens])", "levels.append([0 for v, _ in gens])"),
    ("mp.get(k, 0) for k in cols", "0 for k in cols"),
    ("v - ranks[i] - ranks[i+1]", "v - ranks[i] + ranks[i+1]"),
    ("terms[i].update(lev)", "terms[i].update(set(lev))"),
    ("join(v, -1)", "join(v, v)"),
    ("if a != b and a in s and b in t:", "if a != b and a in both and b in both:"),
    ("{root(v) for v in both} - {root(-1)}", "{root(v) for v in both}"),
    ("if greatest else (i, j)", "if not greatest else (i, j)"),
    ("if all(b in s for a, b in rel if a in s):", "if all(a in s for a, b in rel if b in s):"),
    ("ideals = [frozenset()] +", "ideals = [] +"),
    ("z not in (v, y) and (z, y) in rel", "z != v and (z, y) in rel"),
    ("return (a, v) if b == u and (a, v) in rel", "return (a, v) if b == u"),
    ("regular &= dims[lo, v] <= i", "regular &= dims[lo, v] < i"),
    ("if (b, x) in rel:", "if (x, b) in rel:"),
    ("return min(encode(a)", "return tuple() if n >= 2 else min(encode(a)"),
]


def modes():
    out = []
    if sys.dont_write_bytecode:
        out.append("-B")
    if sys.flags.no_site:
        out.append("-S")
    if sys.flags.optimize:
        out.append("-" + "O" * sys.flags.optimize)
    return out


def mutate():
    src = Path(__file__).read_bytes()
    orig, tail = src.split(b"\nMUTATIONS =", 1)
    flags = modes()
    with tempfile.TemporaryDirectory() as d:
        path = Path(d).joinpath("replica.py")
        for i, (a, b) in enumerate(MUTATIONS, 1):
            aa, bb = a.encode(), b.encode()
            ck(orig.count(aa) == 1 and aa != bb, "nonunique mutation " + str(i))
            path.write_bytes(orig.replace(aa, bb) + b"\nMUTATIONS =" + tail)
            proc = subprocess.run([sys.executable] + flags + [str(path), "--probe", ",".join(flags)],
                                  capture_output=True, timeout=60, check=False)
            ck(proc.returncode == 31 and proc.stdout.startswith(b"KILL ") and not proc.stderr,
               "mutant not semantically killed: " + str(i) + " " + repr((proc.stdout, proc.stderr)))
            print("M%02d" % i, proc.stdout.decode("ascii").strip())
    print("physical independent mutants killed", len(MUTATIONS))


def main():
    ck(sys.version_info >= (3, 9), "need Python 3.9 or newer")
    if sys.argv[1:2] == ["--probe"]:
        if sys.argv[2:] != [",".join(modes())]:
            raise RuntimeError("child did not inherit native invocation mode")
        try:
            extra_probe()
            probe()
        except Discrepancy as e:
            print("KILL", e)
            return 31
    elif sys.argv[1:] == ["--mutate"]:
        extra_probe()
        probe()
        mutate()
    elif not sys.argv[1:]:
        extra_probe()
        full()
        print("PASS")
    else:
        raise ValueError("unrecognized argument")
    return 0


if __name__ == "__main__":
    sys.exit(main())
