"""Exact graph-regularity experiments. Run with no arguments, or --mutations."""
import ast
import itertools
import math
import os
import subprocess
import sys
import tempfile
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def ck(ok, name):
    if not ok:
        raise ValueError(name)


def bits(x):
    while x:
        b = x & -x
        yield b
        x ^= b


def size(x):
    return bin(x).count("1")


def subs(s):
    x = s
    while True:
        yield x
        if not x:
            return
        x = (x - 1) & s


def graph(n, edges):
    adj = [0] * n
    for i, j in edges:
        adj[i] |= 1 << j
        adj[j] |= 1 << i
    return tuple(adj)


def union(g, h, cross=False):
    n = len(g)
    l = (1 << n) - 1
    r = ((1 << len(h)) - 1) << n
    return tuple(x | (r if cross else 0) for x in g) + tuple((x << n) | (l if cross else 0) for x in h)


@lru_cache(None)
def parts(g, s):
    cs = []
    while s:
        f = s & -s
        c = f
        while f:
            u = f & -f
            f ^= u
            z = g[u.bit_length() - 1] & s & ~c
            c |= z
            f |= z
        cs.append(c)
        s ^= c
    return tuple(cs)


def cuts(g):
    allv = (1 << len(g)) - 1
    return {s for s in subs(allv) if all(len(parts(g, (allv ^ s) | u)) < len(parts(g, allv ^ s)) for u in bits(s))}


def checkcut(g, h):
    l, r = (1 << len(g)) - 1, (1 << len(h)) - 1
    a = {s | (r << len(g)) for s in cuts(g) if len(parts(g, l ^ s)) >= 2}
    b = {l | (s << len(g)) for s in cuts(h) if len(parts(h, r ^ s)) >= 2}
    ck(cuts(union(g, h, True)) == {0} | a | b, "join cut sets")


def rank(cols, prime):
    basis = {}
    for col in cols:
        v = dict(col)
        while v:
            j = min(v)
            if j not in basis:
                basis[j] = v
                break
            a, b = v[j], basis[j][j]
            keys = v.keys() | basis[j].keys()
            w = {i: b * v.get(i, 0) - a * basis[j].get(i, 0) for i in keys}
            if prime:
                w = {i: z % prime for i, z in w.items()}
            else:
                div = math.gcd(*w.values()) or 1
                w = {i: z // div for i, z in w.items()}
            ck(not w.get(j, 0), "pivot did not cancel")
            v = {i: z for i, z in w.items() if z}
    return len(basis)


@lru_cache(maxsize=12000)
def profile(faces, prime):
    """Augmented chains; omission of rows not in faces gives relative boundary."""
    fs = set(faces)
    groups = {}
    for s in fs:
        groups.setdefault(size(s), []).append(s)
    ranks = {}
    for k, layer in groups.items():
        cols = []
        for s in layer:
            col = {}
            for j, u in enumerate(bits(s)):
                if s ^ u in fs:
                    col[s ^ u] = (-1) ** j
            cols.append(col)
        ranks[k] = rank(cols, prime)
    ans = {}
    for k, layer in groups.items():
        b = len(layer) - ranks[k] - ranks.get(k + 1, 0)
        ck(b >= 0, "chain dimensions")
        if b:
            ans[k] = b
    return ans


def fullprof(fs, p):
    fs = set(fs)
    allv = 0
    for s in fs:
        allv |= s
    if any(all(s | u in fs for s in fs) for u in bits(allv)):
        return {}
    return profile(tuple(sorted(fs)), p)


def low(g, m):
    n = len(g)
    cs = parts(g, (1 << n) - 1)
    b = sum(min(m, size(c)) - 1 for c in cs)
    high = any(size(s) == m and len(parts(g, s)) > 1 for c in cs for s in subs(c))
    return b, high


def bad(g, m):
    return any(size(s) == m and len(parts(g, s)) > 1 for s in range(1 << len(g)))


def joinvalue(g, h, m, p):
    if m >= len(g) + len(h):
        return len(g) + len(h) - 1
    bump = m if bad(g, m) or bad(h, m) else m - 1
    return max(bump, weighted(g, m, p), weighted(h, m, p))


def twins(g):
    blocks = []
    for j in range(len(g)):
        for b in blocks:
            i = b[0]
            mask = ~((1 << i) | (1 << j))
            if not (g[i] ^ g[j]) & mask:
                b.append(j)
                break
        else:
            blocks.append([j])
    return blocks


def labelings(g, m):
    blocks = twins(g)
    pools = [itertools.combinations_with_replacement(range(-1, m), len(b)) for b in blocks]
    for arr in itertools.product(*pools):
        a = [0] * len(g)
        for block, vals in zip(blocks, arr):
            for j, v in zip(block, vals):
                a[j] = v
        yield a


@lru_cache(None)
def weighted(g, m, p):
    n = len(g)
    best = upper = 0
    for a in labelings(g, m):
        u = sum(1 << j for j, v in enumerate(a) if v >= 0)
        w = {0: 0}
        fs, rel = [], []
        for s in reversed(tuple(subs(u))):
            if s:
                b = s & -s
                w[s] = w[s ^ b] + a[b.bit_length() - 1]
            if all(w[c] < m for c in parts(g, s)):
                fs.append(s)
                if w[s] >= m:
                    rel.append(s)
        d = max(fullprof(fs, p), default=0)
        e = max(profile(tuple(rel), p), default=0)
        ck((d if d > m else 0) == (e if e > m else 0), "relative high strand")
        best = max(best, d)
        upper = max(upper, e)
    b, hi = low(g, m)
    ck((best >= m) == (b >= m or hi), "threshold obstruction")
    ck((best == m - 1) == (b == m - 1 and not hi), "minimum regularity")
    ck((best == m) == ((b >= m or hi) and upper <= m), "next level")
    if n >= 2 and len(parts(g, (1 << n) - 1)) == 1:
        noncuts = sum(len(parts(g, ((1 << n) - 1) ^ (1 << j))) == 1 for j in range(n))
        ck((best == n - 1) == (noncuts <= m), "top degree")
    return best


def lexfaces(g, m):
    """Lex-minimal monomials in each row-exchange class, not the columnwise gin."""
    n = len(g)
    ok = set()
    for s in range(1 << (n * m)):
        rows = [(s >> (j * m)) & ((1 << m) - 1) for j in range(n)]
        supp = sum(1 << j for j, v in enumerate(rows) if v)
        good = True
        for c in parts(g, supp):
            last = m
            for b in bits(c):
                v = rows[b.bit_length() - 1]
                if v.bit_length() - 1 > last:
                    good = False
                    break
                last = (v & -v).bit_length() - 1
        if good:
            ok.add(s)
    return ok


def lexreg(g, m, p):
    ok = lexfaces(g, m)
    best = 0
    for w in range(1 << (len(g) * m)):
        if w not in ok:
            best = max(best, max(fullprof((s for s in subs(w) if s in ok), p), default=0))
    return best


def swap_dimension(g, m, colset, p):
    """Squarefree COLUMN degree, Koszul degree zero in the quotient by the edge relations."""
    vs = [u.bit_length() - 1 for u in bits(colset)]
    words = list(itertools.product(range(m), repeat=len(vs)))
    ids = {v: i for i, v in enumerate(words)}
    cs = []
    for v in words:
        for i, j in itertools.combinations(range(len(vs)), 2):
            if (g[vs[i]] & (1 << vs[j])) and v[i] < v[j]:
                w = list(v)
                w[i], w[j] = w[j], w[i]
                cs.append({ids[v]: 1, ids[tuple(w)]: -1})
    ans = len(words) - rank(cs, p)
    expected = math.prod(math.comb(size(c) + m - 1, size(c)) for c in parts(g, colset))
    ck(ans == expected, "multigraded quotient dimension")
    return ans


def quick():
    p3 = graph(3, [(0, 1), (1, 2)])
    k2 = graph(2, [(0, 1)])
    e2 = graph(2, [])
    k1 = (0,)
    for a, b in [(e2, e2), (p3, p3), (k1, p3), (k2, k1), (e2, p3)]:
        checkcut(a, b)
    cycle = union(e2, e2, True)
    star = union(k1, graph(3, []), True)
    ck(5 in lexfaces(k2, 2) and 9 not in lexfaces(k2, 2), "repeated and inverted row")
    p5 = graph(5, [(i, i + 1) for i in range(4)])
    for p in [0, 2, 3]:
        ck(weighted(p5, 3, p) == 4, "relative cycle")
        ck(joinvalue(k1, k1, 4, p) == 1, "small join")
        ck(joinvalue(k2, k2, 3, p) == 2, "no bad set")
        ck(joinvalue(k1, e2, 2, p) == 2 and joinvalue(e2, k1, 2, p) == 2, "one-sided bump")
        ck(joinvalue(p5, k1, 3, p) == 4 and joinvalue(k1, p5, 3, p) == 4, "factor transfer")
        ck(rank([{0: 1, 1: 1}, {0: 1, 1: -1}], p) == (1 if p == 2 else 2), "rank sign")
        ck(profile((0, 1, 2, 4, 3, 5, 6), p) == {2: 1}, "triangle boundary")
        ck(lexreg(p3, 2, p) == 2 and swap_dimension(p3, 3, 7, p) == 10, "independent")
        ck(swap_dimension(p3, 3, 5, p) == 9, "disconnected support")
        for g, m, val in [(star, 3, 3), (cycle, 3, 2), (cycle, 2, 2), (p3, 4, 2),
                          (union(k2, k2), 4, 2), (graph(4, []), 4, 0), (k2, 2, 1)]:
            ck(weighted(g, m, p) == val, "named example")
    return True


def suite():
    quick()
    cnt, joins, lx = 0, 0, 0
    for n in range(1, 5):
        es = list(itertools.combinations(range(n), 2))
        for mask in range(1 << len(es)):
            g = graph(n, [ij for j, ij in enumerate(es) if mask & (1 << j)])
            for m in [2, 3, 4]:
                rr = [weighted(g, m, p) for p in [0, 2, 3]]
                ck(len(set(rr)) == 1, "field comparison")
                cnt += 1
    e = lambda n: graph(n, [])
    path = lambda n: graph(n, [(i, i + 1) for i in range(n - 1)])
    k = lambda n: graph(n, itertools.combinations(range(n), 2))
    for g, h in [(e(3), e(4)), (k(2), e(4)), (path(3), path(3)), (e(1), path(4)),
                 (k(2), k(3)), (union(k(2), k(2)), k(1)), (e(1), e(1)), (k(1), k(2))]:
        jg = union(g, h, True)
        checkcut(g, h)
        for m, p in itertools.product([2, 3, 4], [0, 2, 3]):
            val = weighted(jg, m, p)
            ck(val == joinvalue(g, h, m, p), "join formula")
            joins += 1
    for g, m in [(path(3), 4), (union(e(2), e(2), True), 3), (k(3), 3), (path(4), 2),
                 (union(k(2), e(1)), 3), (union(e(1), e(3), True), 3)]:
        for p in [0, 2, 3]:
            ck(lexreg(g, m, p) == weighted(g, m, p), "independent lex regularity")
            for s in subs((1 << len(g)) - 1):
                swap_dimension(g, m, s, p)
            lx += 1
    print("PASS labeled graph-row cases", cnt, "join-field-row cases", joins, "independent lex-field cases", lx)


MUTANTS = [
    ("bump = m if bad(g, m) or bad(h, m)", "bump = m if bad(g, m) and bad(h, m)"),
    ("bad(h, m) else m - 1", "bad(h, m) else m"),
    ("max(bump, weighted(g, m, p), weighted(h, m, p))", "max(bump, weighted(h, m, p))"),
    ("return len(g) + len(h) - 1", "return len(g) + len(h)"),
    ("len(parts(g, allv ^ s)) for", "len(parts(g, allv ^ s)) - 1 for"),
    ("(r if cross else 0)", "(0 if cross else 0)"),
    ("if len(parts(g, l ^ s)) >= 2", "if len(parts(g, l ^ s)) >= 3"),
    ("if len(parts(h, r ^ s)) >= 2", "if len(parts(h, r ^ s)) >= 1"),
    ("b * v.get(i, 0) - a", "b * v.get(i, 0) - 2 * a"),
    ("z % prime for", "z % (prime + 1) for"),
    ("(-1) ** j", "1 ** j"),
    ("- ranks.get(k + 1, 0)", "- ranks.get(k + 2, 0)"),
    ("min(m, size(c)) - 1", "min(m, size(c))"),
    ("size(s) == m and len(parts(g, s)) > 1 for c", "size(s) == m and len(parts(g, s)) > 2 for c"),
    ("if v >= 0)", "if v > 0)"),
    ("all(w[c] < m for c", "all(w[c] <= m for c"),
    ("if w[s] >= m:", "if w[s] > m:"),
    ("not hi),", "hi),"),
    ("(noncuts <= m)", "(noncuts < m)"),
    ("v.bit_length() - 1 > last", "v.bit_length() - 1 >= last"),
    ("if (g[vs[i]] & (1 << vs[j]))", "if (g[vs[i]] | (1 << vs[j]))"),
    ("math.comb(size(c) + m - 1, size(c))", "math.comb(size(c) + m, size(c))"),
]


def mutations():
    with open(__file__, encoding="ascii") as src:
        raw = src.read()
    head, tail = raw.split("\nMUTANTS = ", 1)
    ck(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(ast.parse(raw))), "source AST")
    ck(max(map(len, raw.splitlines())) <= 115, "line width")
    with tempfile.TemporaryDirectory() as td:
        path = os.path.join(td, "changed.py")
        for k, (a, b) in enumerate(MUTANTS):
            ck(head.count(a) == 1, "nonunique mutation " + str(k))
            with open(path, "w", encoding="ascii", newline="\n") as out:
                out.write(head.replace(a, b) + "\nMUTANTS = " + tail)
            try:
                run = subprocess.run([sys.executable, "-B", "-S", path, "--quick"],
                                     capture_output=True, timeout=12, check=False)
            except subprocess.TimeoutExpired:
                raise ValueError("timeout is not a kill: " + str(k))
            ck(run.returncode != 0 and b"ValueError" in run.stderr, "surviving mutation " + str(k))
    print("PASS physical targeted mutations", len(MUTANTS))


if __name__ == "__main__":
    if sys.argv[1:] == ["--mutations"]:
        mutations()
    elif sys.argv[1:] == ["--quick"]:
        quick()
        print("PASS quick")
    elif not sys.argv[1:]:
        suite()
    else:
        raise SystemExit("unknown arguments")
