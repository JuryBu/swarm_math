"""Finite witnesses for a folding construction. No finite run proves operator rigidity."""
import functools
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile


class Wrong(Exception):
    pass


def check(test, name):
    if not test:
        raise Wrong(name)


def partitions(m):
    left = [(i,) for i in range(m)]
    right = [(m + i,) for i in range(m)]
    diagonal = [(i, m + i) for i in range(m)]
    graph = [(0,)] + [(i, m + i - 1) for i in range(1, m)]
    return left, right, diagonal, graph


def constraints(d, parts):
    eqs = []
    for blocks in parts:
        flat = [i for block in blocks for i in block]
        check(len(set(flat)) == len(flat) and all(0 <= i < d for i in flat), "partition")
        for inp in blocks:
            def form(i):
                return {i * d + j: 1 for j in inp}
            for i in range(d):
                if i not in flat:
                    eqs.append(form(i))
            for block in blocks:
                for i in block[1:]:
                    row = form(i)
                    row.update({k: -v for k, v in form(block[0]).items()})
                    eqs.append(row)
    return eqs


def exact_rank(rows):
    pivots = {}
    for r in rows:
        a = dict(r)
        while a:
            p = min(a)
            if p not in pivots:
                pivots[p] = a
                break
            b = pivots[p]
            u, v = b[p], a[p]
            keys = a.keys() | b.keys()
            a = {k: u * a.get(k, 0) - v * b.get(k, 0) for k in keys}
            a = {k: x for k, x in a.items() if x}
            g = math.gcd(*a.values()) if a else 1
            a = {k: x // g for k, x in a.items()}
    return len(pivots)


def powers(m, k):
    d = 2 * m
    return [int(i // m == j // m and i % m + k == j % m) for i in range(d) for j in range(d)]


def multiply(a, b, d):
    return [sum(a[i * d + k] * b[k * d + j] for k in range(d)) for i in range(d) for j in range(d)]


def annihilates(rows, a):
    return all(sum(v * a[i] for i, v in row.items()) == 0 for row in rows)


def algebra():
    for m in range(1, 8):
        d = 2 * m
        p = partitions(m)
        eq = constraints(d, p)
        mat = [powers(m, k) for k in range(m + 1)]
        check(exact_rank(eq) == d * d - m, "rational rank")
        check(all(annihilates(eq, a) for a in mat), "invariance")
        check(not any(mat[m]) and any(mat[m - 1]), "nilpotence index")
        check(mat[0] == [int(i == j) for i in range(d) for j in range(d)], "unit")
        for h, a in enumerate(mat):
            for k, b in enumerate(mat):
                check(multiply(a, b, d) == mat[min(m, h + k)], "power table")
        columns = [tuple(a[i * d + m - 1] for i in range(m)) for a in mat[:-1]]
        check(len(set(columns)) == m and all(sum(c) == 1 for c in columns), "cyclic vector")
        proj = [int(i == j and i < m) for i in range(d) for j in range(d)]
        check(not annihilates(eq, proj), "axes projection forbidden")
        co = [(-2 if k % 2 else 3) * (k + 1) for k in range(m)]
        poly = [sum(c * a[j] for c, a in zip(co, mat)) for j in range(d * d)]
        norm = max(sum(abs(x) for x in poly[i * d:(i + 1) * d]) for i in range(d))
        check(norm == sum(abs(c) for c in co), "matrix norm")
        sq = multiply(poly, poly, d)
        conv = [sum(co[h] * co[k - h] for h in range(k + 1)) for k in range(m)]
        check(sq == [sum(c * a[j] for c, a in zip(conv, mat)) for j in range(d * d)], "convolution")


def f2ideals(m):
    n = 1 << m
    zero = frozenset([0])
    seen = {zero}
    todo = [zero]
    while todo:
        w = todo.pop()
        for x in range(1, n):
            if x not in w:
                bigger = w | frozenset(t ^ x for t in w)
                if bigger not in seen:
                    seen.add(bigger)
                    todo.append(bigger)
    ideals = {w for w in seen if all(((x << 1) % n) in w for x in w)}
    powers_of_x = {frozenset(range(0, n, 1 << k)) for k in range(m + 1)}
    check(ideals == powers_of_x and len(ideals) == m + 1, "F2 ideals")
    check(len(seen) == (2, 5, 16, 67, 374)[m - 1], "F2 spaces")
    return len(ideals)


def natural_posets(n):
    pairs = list(itertools.combinations(range(n), 2))
    for mask in range(1 << len(pairs)):
        rel = {(i, i) for i in range(n)}
        rel.update(pair for k, pair in enumerate(pairs) if mask & (1 << k))
        if all((a, d) in rel for a, b in rel for c, d in rel if b == c):
            yield rel


def upset_count(rel):
    iv = sorted(rel)
    lo = []
    hi = []
    for s, t in iv:
        lo.append(sum(1 << i for i, (u, v) in enumerate(iv) if (s, u) in rel and (v, t) in rel))
        hi.append(sum(1 << i for i, (u, v) in enumerate(iv) if (u, s) in rel and (t, v) in rel))

    @functools.lru_cache(None)
    def rec(mask):
        if not mask:
            return 1
        p = (mask & -mask).bit_length() - 1
        return rec(mask & ~hi[p]) + rec(mask & ~lo[p])
    return rec((1 << len(iv)) - 1)


def poset_checks():
    useful = {3}
    ranks = []
    for n in range(1, 6):
        rels = list(natural_posets(n))
        ranks.append(len(rels))
        for r in rels:
            c = upset_count(r)
            check(c >= 1 << n, "diagonal lower bound")
            if c <= 63:
                useful.add(c)
        chain = {(i, j) for i in range(n) for j in range(i, n)}
        check(upset_count(chain) == (2, 5, 14, 42, 132)[n - 1], "Catalan")
    check(ranks == [1, 2, 7, 40, 357], "natural posets")
    for a, b in [(1, 2), (1, 3), (2, 2), (2, 3)]:
        r = {(i, i) for i in range(a + b)} | {(i, j) for i in range(a) for j in range(a, a + b)}
        cnt = sum(math.comb(a, i) * (1 + (1 << i)) ** b for i in range(a + 1))
        check(upset_count(r) == cnt, "height two")
    feasible = {1}
    for i in range(1, 64):
        if i in feasible:
            feasible.update(i * k for k in useful if i * k <= 63)
    gaps = sorted(set(range(1, 64)) - feasible)
    check([x for x in gaps if x < 32] == [7, 11, 17, 19, 21, 22, 23, 29, 31], "old gaps")
    return gaps


def run():
    algebra()
    ideals = [f2ideals(m) for m in range(1, 6)]
    gaps = poset_checks()
    return "m=1..7; F2 ideals=%s; old monoid gaps <=63=%s" % (ideals, gaps)


# Each entry changes a single executable mathematical line in a fresh physical copy.
MUTATIONS = [
    ("(m + i,) for i", "(i,) for i"),
    ("(i, m + i) for i", "(i, m + m - 1 - i) for i"),
    ("[(0,)] +", "[(m,)] +"),
    ("(i, m + i - 1) for", "(i, m + i) for"),
    ("if i not in flat:", "if i in flat:"),
    ("i * d + j: 1", "j * d + i: 1"),
    ("k: -v for k, v in form", "k: v for k, v in form"),
    ("i % m + k == j % m", "i % m - k == j % m"),
    ("i // m == j // m", "i // m != j // m"),
    ("a[i * d + k] * b", "a[k * d + i] * b"),
    ("== mat[min(m, h + k)]", "== mat[min(m, max(h, k))]"),
    ("j: 1 for j in inp", "j: 1 for j in inp[:1]"),
    ("return len(pivots)", "return len(pivots) + 1"),
    ("range(m + 1)]", "range(1, m + 2)]"),
    ("i * d + m - 1] for i", "i * d] for i"),
    ("i == j and i < m", "i == j and i < d"),
    ("co[h] * co[k - h]", "co[h] * co[h]"),
    ("sum(abs(x) for x in poly", "sum(x for x in poly"),
    ("norm = max(sum", "norm = min(sum"),
    ("t ^ x for t in w", "t | x for t in w"),
    ("((x << 1) % n) in w", "((x >> 1) % n) in w"),
    ("range(0, n, 1 << k)", "range(0, n, 1 << (m - k + 1))"),
    ("if b == c):", "if a == d):"),
    ("if mask & (1 << k)", "if mask & (2 << k)"),
    ("(s, u) in rel and (v, t)", "(u, s) in rel and (v, t)"),
    ("(u, s) in rel and (t, v)", "(s, u) in rel and (t, v)"),
    ("rec(mask & ~lo[p])", "rec(mask & ~hi[p])"),
    ("(1 + (1 << i)) ** b", "(1 + (1 << b)) ** i"),
    ("useful = {3}", "useful = {7}"),
    ("feasible = {1}", "feasible = {2}"),
]


def mutate():
    source = pathlib.Path(__file__).read_text(encoding="ascii")
    body, marker, tail = source.partition("# Each entry")
    check(bool(marker), "source split")
    flags = []
    if sys.flags.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    flags.extend(["-O"] * sys.flags.optimize)
    signature = "%d:%d:%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    with tempfile.TemporaryDirectory() as temp:
        for i, (old, new) in enumerate(MUTATIONS):
            check(body.count(old) == 1, "ambiguous mutation %d" % i)
            target = pathlib.Path(temp).joinpath("mutant_%02d.py" % i)
            alt = body.replace(old, new, 1)
            target.write_bytes((alt + marker + tail).encode("ascii"))
            cmd = [sys.executable] + flags + [str(target), "--child", signature]
            res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=25)
            check(res.returncode == 13 and res.stdout == b"" and res.stderr == b"", "survivor %d" % i)
    return len(MUTATIONS)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    args = sys.argv[1:]
    child = len(args) == 2 and args[0] == "--child"
    if child:
        actual = "%d:%d:%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if actual != args[1]:
            return 19
    elif args not in ([], ["--mutate"]):
        return 2
    try:
        s = run()
        if not child:
            print(s)
            if args:
                print("physical mathematical mutants killed: %d" % mutate())
        return 0
    except Wrong as ex:
        if not child:
            print(str(ex), file=sys.stderr)
        return 13


if __name__ == "__main__":
    sys.exit(main())
