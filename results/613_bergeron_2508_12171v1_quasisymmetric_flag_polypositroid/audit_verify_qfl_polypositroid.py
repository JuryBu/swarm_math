import hashlib
import itertools
import os
import subprocess
import sys
import tempfile
from collections import Counter
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def ck(condition, label):
    if not condition:
        raise Failure(label)


def inds(x):
    while x:
        b = x & -x
        yield b.bit_length() - 1
        x ^= b


def mask(xs):
    return sum(1 << i for i in xs)


def sub(x):
    s = x
    while True:
        yield s
        if not s:
            break
        s = (s - 1) & x


def partitions(n, seq=()):
    if len(seq) == n:
        yield seq
        return
    for t in range(2 + max(seq, default=-1)):
        yield from partitions(n, seq + (t,))


def crosses(s):
    return any(s[a] == s[c] != s[b] == s[d] for a, b, c, d in itertools.combinations(range(len(s)), 4))


def backward(s):
    w = list(range(len(s)))
    for t in set(s):
        block = [i for i, b in enumerate(s) if b == t]
        for h, i in enumerate(block):
            w[i] = block[h - 1]
    return tuple(w)


def exch(w, i, j):
    v = list(w)
    v[i], v[j] = v[j], v[i]
    return tuple(v)


def point(w):
    n = len(w)
    return tuple(n - w.index(a) for a in range(n))


def height(z):
    return sum(a * h for a, h in enumerate(z))


def linear(z, cut):
    return sum(z[a] for a in inds(cut))


def root(u, v):
    return sum(i != j for i, j in zip(u, v)) == 2


def arrows(w, pool):
    return tuple((i, j) for i, j in itertools.combinations(range(len(w)), 2)
                 if w[i] > w[j] and exch(w, i, j) in pool)


@lru_cache(None)
def trees(lo, hi):
    if hi == lo:
        return ((),)
    return tuple(((m, hi),) + a + b for m in range(lo, hi)
                 for a in trees(lo, m) for b in trees(m + 1, hi))


def product(n, ts, use):
    w = tuple(range(n))
    for t, (i, j) in enumerate(ts):
        if use & (1 << t):
            w = exch(w, i, j)
    return w


def forest_faces(n, lookup):
    ans = set()
    for ts in trees(0, n - 1):
        full = (1 << len(ts)) - 1
        verts = [product(n, ts, use) for use in range(full + 1)]
        ck(len(set(verts)) == 1 << (n - 1), "cube labels")
        ck(all(w in lookup for w in verts), "backward product")
        for free in sub(full):
            for on in sub(full ^ free):
                face = mask(lookup[verts[on | t]] for t in sub(free))
                ans.add(face)
    return ans


def adj_masks(words):
    return [mask(j for j, v in enumerate(words) if root(u, v)) for u in words]


def cut_data(points, adj):
    n = len(points[0])
    values = [[linear(z, d) for z in points] for d in range(1 << n)]
    pairs = []
    for i in range(len(points)):
        distinct = set()
        for col in values:
            imp = mask(j for j, h in enumerate(col) if h > col[i])
            if imp:
                distinct.add((imp, imp & adj[i]))
        pairs.append(sorted(distinct, key=lambda p: (p[1], p[0])))
    return pairs


def passes(s, pairs):
    for i in inds(s):
        for better, ways in pairs[i]:
            if better & s and not ways & s:
                return False
    return True


def cut_models(words, adj, pairs):
    heights = [height(point(w)) for w in words]
    solutions = set()
    tested = 0
    for i, h in enumerate(heights):
        down = mask(j for j, k in enumerate(heights) if k < h)
        for immediate in sub(down & adj[i]):
            base = (1 << i) | immediate
            unknown = down & ~adj[i]
            for better, ways in pairs[i]:
                if not ways & immediate:
                    unknown &= ~better
            for other in sub(unknown):
                s = base | other
                tested += 1
                if passes(s, pairs):
                    solutions.add(s)
    return solutions, tested


def chains_at_chambers(n, points):
    orderings = []
    for order in itertools.permutations(range(n)):
        d = 0
        chain = []
        for i in order[:-1]:
            d |= 1 << i
            byval = {}
            for j, z in enumerate(points):
                h = linear(z, d)
                byval[h] = byval.get(h, 0) | (1 << j)
            chain.append([byval[h] for h in sorted(byval, reverse=True)])
        orderings.append(chain)
    return orderings


def greedy(s, chains):
    for chain in chains:
        simultaneous = s
        for bins in chain:
            best = next(b for b in bins if b & s)
            simultaneous &= best
            if not simultaneous:
                return False
    return True


def choices(w, directions, k):
    return [set([w[i]] + [w[j] for a, j in directions if a == i]) for i in range(k)]


def hall(cols, rows):
    k = len(cols)
    for t in range(1, 1 << k):
        neigh = set().union(*(cols[i] for i in inds(t)))
        if len(neigh & rows) < len(list(inds(t))):
            return False
    return True


def parity(rr):
    inversions = sum(i > j for i, j in itertools.combinations(rr, 2))
    return (-1) ** inversions


def polynomial(w, cols, rows):
    terms = {}
    count = 0
    for rr in itertools.permutations(sorted(rows)):
        if not all(r in col for r, col in zip(rr, cols)):
            continue
        mon = tuple((i, r) for i, r in enumerate(rr) if r != w[i])
        ck(mon not in terms, "colliding minor assignment")
        terms[mon] = parity(rr)
        count += 1
    return terms, count


def determinant(mat):
    if not mat:
        return 1
    ans = 0
    for j, val in enumerate(mat[0]):
        if val:
            minor = [r[:j] + r[j + 1:] for r in mat[1:]]
            ans += (-1) ** j * val * determinant(minor)
    return ans


def audit_minors(w, dirs, v):
    n = len(w)
    cnt = 0
    for k in range(1, n + 1):
        rows = set(v[:k])
        cols = choices(w, dirs, k)
        ok = hall(cols, rows)
        terms, count = polynomial(w, cols, rows)
        ck(ok == bool(terms), "Hall vs Leibniz")
        ck(count == len(terms), "monomial multiplicity")
        if not ok:
            return False, cnt
        # Kronecker binary substitution: distinct squarefree monomials have distinct bit positions.
        def val(i, r):
            if r not in cols[i]:
                return 0
            if r == w[i]:
                return 1
            return 1 << (1 << dirs.index((i, w.index(r))))
        actual = determinant([[val(i, r) for i in range(k)] for r in sorted(rows)])
        expected = sum(sign * times(val(i, r) for i, r in mon) for mon, sign in terms.items())
        ck(actual == expected and actual != 0, "Laplace vs matching")
        cnt += count
    return True, cnt


def times(seq):
    acc = 1
    for x in seq:
        acc *= x
    return acc


def delta(w, i, j):
    return (w[j] - w[i]) * (j - i)


def trap():
    w = (3, 1, 0, 2)
    v = (0, 3, 2, 1)
    pool = {backward(s) for s in partitions(4) if not crosses(s)}
    dirs = arrows(w, pool)
    ck(dirs == ((0, 2), (0, 3), (1, 2)), "trap directions")
    co = (0, 1, 2)
    d = [0] * 4
    for (i, j), t in zip(dirs, co):
        d[w[j]] += t
        d[w[i]] -= t
    ck(tuple(d) == tuple(b - a for a, b in zip(point(w), point(v))), "numerical cone")
    ck(not hall(choices(w, dirs, 3), set(v[:3])), "trap Hall obstruction")
    ck(audit_minors(w, dirs, v)[0] is False, "trap polynomial")


def run():
    ck(sys.version_info >= (3, 9), "need Python 3.9+")
    trap()
    # Dense test fixture, not a noncrossing chart: two perfect matchings really do occur.
    wm = (0, 1, 2, 3)
    dense = choices(wm, ((0, 2), (0, 3), (1, 2), (1, 3)), 2)
    poly, nr = polynomial(wm, dense, {2, 3})
    ck(nr == 2 and poly == {((0, 2), (1, 3)): 1, ((0, 3), (1, 2)): -1}, "distinct signed terms")
    ck(parity((2, 0, 1)) == 1 and parity((1, 0)) == -1, "determinant signs")
    ck(determinant([[2, 3], [4, 5]]) == -2, "Laplace base")
    ck(point((2, 0, 1)) == (2, 1, 3), "inverse coordinates")
    ck(linear((2, 1, 3), 5) == 5 and height((2, 1, 3)) == 7, "characters")
    ck(backward((0, 0, 0)) == (2, 0, 1), "backward cycles")
    ck(crosses((0, 1, 0, 1)) and not crosses((0, 1, 1, 0)), "crossing definition")
    ck(set(inds(21)) == {0, 2, 4} and mask((1, 4)) == 18, "row masks")
    ck(list(sub(5)) == [5, 4, 1, 0], "all submasks")
    ck(times([3, 4]) == 12, "product")
    for n, cat in [(3, 5), (4, 14), (5, 42), (6, 132)]:
        words = sorted({backward(s) for s in partitions(n) if not crosses(s)})
        ck(len(words) == cat, "Catalan")
        lookup = {w: i for i, w in enumerate(words)}
        ec = 0
        for w in words:
            dirs = arrows(w, lookup)
            ec += len(dirs)
            ck(not ({i for i, j in dirs} & {j for i, j in dirs}), "alternation")
            for i, j in dirs:
                v = exch(w, i, j)
                ck(height(point(v)) - height(point(w)) == delta(w, i, j) < 0, "sign")
        print("n=%d NC=%d arrows=%d alternating=all" % (n, cat, ec))
        if n == 6:
            continue
        adj = adj_masks(words)
        pts = list(map(point, words))
        pairs = cut_data(pts, adj)
        models, tests = cut_models(words, adj, pairs)
        faces = forest_faces(n, lookup)
        ck(models == faces, "cut/forest set inequality")
        chains = chains_at_chambers(n, pts)
        if n < 5:
            ck(all((s in models) == greedy(s, chains) for s in range(1, 1 << cat)), "exhaustive chamber")
        else:
            ck(all(greedy(s, chains) for s in models), "accepted chamber")
        stats = Counter()
        nv = terms = 0
        for s in sorted(models):
            vv = list(inds(s))
            w = words[max(vv, key=lambda j: height(pts[j]))]
            dirs = tuple((i, j) for i, j in arrows(w, lookup) if s & (1 << lookup[exch(w, i, j)]))
            ck(len(vv) == 1 << len(dirs), "cube degrees")
            stats[len(dirs)] += 1
            for j in vv:
                ck(len(list(inds(s & adj[j]))) == len(dirs), "induced root graph")
                success, t = audit_minors(w, dirs, words[j])
                ck(success, "selected vertex has zero minor")
                nv += 1
                terms += t
        hist = tuple(stats[h] for h in range(n))
        ck(hist == {3: (5, 6, 2), 4: (14, 28, 20, 5), 5: (42, 120, 135, 70, 14)}[n], "census")
        print("  tested=%d faces=%d dims=%s rank_minors=%d monomials=%d" % (tests, len(models), hist, n*nv, terms))


# Mutation data are separate from the prefix being tested.
EDITS = [
    ("sum(1 << i for i in xs)", "sum(2 << i for i in xs)"),
    ("s = (s - 1) & x", "s = 0"),
    ("2 + max(seq, default=-1)", "1 + max(seq, default=-1)"),
    ("s[a] == s[c] != s[b] == s[d]", "s[a] == s[b] != s[c] == s[d]"),
    ("block[h - 1]", "block[h]"),
    ("v[i], v[j] = v[j], v[i]", "v[i], v[j] = v[i], v[j]"),
    ("n - w.index(a)", "n - w[a]"),
    ("a * h for a, h", "(a + 1) * h for a, h"),
    ("z[a] for a in inds(cut)", "-z[a] for a in inds(cut)"),
    ("zip(u, v)) == 2", "zip(u, v)) == 1"),
    ("w[i] > w[j] and exch", "w[i] < w[j] and exch"),
    ("((m, hi),) + a + b", "a + b + ((m, hi),)"),
    ("if use & (1 << t):", "if use == (1 << t):"),
    ("for on in sub(full ^ free):", "for on in sub(0):"),
    ("verts[on | t]", "verts[on]"),
    ("if h > col[i]", "if h >= col[i]"),
    ("(imp, imp & adj[i])", "(imp, imp)"),
    ("if better & s and not ways & s:", "if better & s or not ways & s:"),
    ("base = (1 << i) | immediate", "base = (1 << i)"),
    ("unknown &= ~better", "unknown &= better"),
    ("key=lambda j: height(pts[j])", "key=lambda j: -height(pts[j])"),
    ("order[:-1]:", "order[:1]:"),
    ("simultaneous &= best", "simultaneous |= best"),
    ("if a == i])", "if j == i])"),
    ("len(neigh & rows) <", "len(neigh | rows) <"),
    ("return (-1) ** inversions", "return 1 ** inversions"),
    ("if r != w[i])", "if r == w[i])"),
    ("if not all(r in col", "if not any(r in col"),
    ("ans += (-1) ** j", "ans += 1 ** j"),
    ("acc *= x", "acc += x"),
    ("(w[j] - w[i]) * (j - i)", "(w[j] - w[i]) * (i - j)"),
    ("co = (0, 1, 2)", "co = (0, 2, 1)"),
    ("rows = set(v[:k])", "rows = set(v[-k:])"),
]


def mutate():
    source = Path(__file__).read_bytes().decode("ascii")
    prefix, suffix = source.split("# Mutation data", 1)
    flags = []
    if sys.flags.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    if sys.flags.optimize:
        flags.append("-" + "O" * sys.flags.optimize)
    f = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    env = dict(os.environ, AUDIT_MODE=",".join(map(str, f)))
    with tempfile.TemporaryDirectory() as temp:
        for ix, (old, new) in enumerate(EDITS, 1):
            ck(prefix.count(old) == 1 and "\n" not in old + new, "ambiguous mutation %d" % ix)
            changed = prefix.replace(old, new, 1) + "# Mutation data" + suffix
            ck(sum(a != b for a, b in zip(changed.splitlines(), source.splitlines())) == 1, "physical delta")
            dest = Path(temp).joinpath("mutant%02d.py" % ix)
            dest.write_bytes(changed.encode("ascii"))
            p = subprocess.run([sys.executable, *flags, str(dest)], capture_output=True, env=env)
            ck(p.returncode == 41 and p.stdout.splitlines()[-1].startswith(b"CHECK ") and not p.stderr,
               "mutant %d not mathematically killed: %r %r" % (ix, p.stdout[-180:], p.stderr[-180:]))
            print("M%02d %s" % (ix, p.stdout.decode("ascii").splitlines()[-1]))
    print("physical mathematical mutants=%d" % len(EDITS))


def main():
    required = os.environ.get("AUDIT_MODE")
    if required is not None:
        f = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if required != ",".join(map(str, f)):
            sys.exit(98)
    try:
        if sys.argv[1:] == ["--mutate"]:
            run()
            mutate()
        else:
            ck(not sys.argv[1:], "unknown arguments")
            run()
    except Failure as exc:
        print("CHECK", exc)
        sys.exit(41)
    return 0


if __name__ == "__main__":
    sys.exit(main())
