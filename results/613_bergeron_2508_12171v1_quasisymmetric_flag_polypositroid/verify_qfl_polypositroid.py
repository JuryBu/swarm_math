"""Exact enumeration, independent forest generation, and cyclic interval certificates."""
import itertools as it
import json
import os
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

if not sys.version_info >= (3, 9):
    raise SystemExit("Python 3.9 or later required")
for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


def check(ok, label):
    if not ok:
        raise ValueError("mathematical discrepancy: " + label)


def bits(x):
    while x:
        b = x & -x
        yield b
        x ^= b


def nc(w):
    n = len(w)
    block = {}
    for i in range(n):
        if i in block:
            continue
        j = i
        cycle = []
        while j not in block:
            cycle.append(j)
            block[j] = i
            j = w[j]
        if cycle[1:] != sorted(cycle[1:], reverse=True):  # m01
            return False
    return not any(block[a] == block[c] and block[b] == block[d] and block[a] != block[b]  # m02
                   for a, b, c, d in it.combinations(range(n), 4))


def roots(v, w):
    return sum(x != y for x, y in zip(v, w)) == 2  # m03


def points(vs):
    return [tuple(len(w) - w.index(a) for a in range(len(w))) for w in vs]  # m04


def selected(s, k):
    return sum(x for i, x in enumerate(s) if (k >> i) & 1)  # m05


def constraints(vs, pts):
    n = len(vs[0])
    near = [sum(1 << j for j, u in enumerate(vs) if roots(v, u)) for v in vs]
    rr = set()
    for k in range(1, (1 << n) - 1):
        score = [selected(p, k) for p in pts]
        for i, value in enumerate(score):
            h = sum(1 << j for j, s in enumerate(score) if s > value)  # m06
            r = h & near[i]  # m07
            if h != r:
                rr.add((1 << i, r, h & ~r))  # m08
    return sorted(rr)


def okay(mask, rr):
    return all(not(mask & x and mask & h and not mask & r) for x, r, h in rr)  # m09


def enumerate_all(nv, rr):
    solutions = set()
    nodes = 0

    def visit(inside, allowed):
        nonlocal nodes
        nodes += 1
        while True:
            forbid = force = 0
            for x, r, h in rr:
                if not x & allowed or not h & allowed or r & inside:
                    continue
                left = r & allowed
                if not left:
                    if x & inside:
                        forbid |= h  # m10
                    if h & inside:
                        forbid |= x  # m11
                elif x & inside and h & inside and not left & (left - 1):
                    force |= left  # m12
            if forbid & inside or force & (~allowed | forbid):
                return
            forbid &= allowed
            force &= ~inside
            if not (force | forbid):
                break
            inside |= force
            allowed &= ~forbid
        if inside == allowed:
            if inside:
                solutions.add(inside)
            return
        z = (allowed ^ inside) & -(allowed ^ inside)
        visit(inside | z, allowed)
        visit(inside, allowed ^ z)

    visit(0, (1 << nv) - 1)
    return solutions, nodes


def tree_words(lo, hi):
    if lo == hi:
        yield ()
    for t in range(lo, hi):
        for a in tree_words(lo, t):
            for b in tree_words(t + 1, hi):
                yield ((t, hi),) + a + b  # m13


def product(n, word, mask):
    v = list(range(n))
    for i, (a, b) in enumerate(word):
        if mask & (1 << i):
            v[a], v[b] = v[b], v[a]  # m14
    return tuple(v)


def forest_faces(n, vs):
    index = {w: i for i, w in enumerate(vs)}
    faces = set()
    for word in tree_words(0, n - 1):
        labels = [product(n, word, k) for k in range(1 << len(word))]
        check(all(w in index for w in labels), "tree product not noncrossing")
        for choices in it.product(range(3), repeat=len(word)):
            yes = sum(1 << i for i, a in enumerate(choices) if a == 1)  # m15
            no = sum(1 << i for i, a in enumerate(choices) if a == 0)  # m16
            fixed = [w for k, w in enumerate(labels) if k & yes == yes and not k & no]  # m17
            faces.add(sum(1 << index[w] for w in fixed))
    return faces


def cyclic_certificate(pts):
    n = len(pts[0])
    total = sum(pts[0])
    t = [tuple(sum(p[:i]) for i in range(n)) for p in pts]  # m18
    dist = [[max(v[j] - v[i] for v in t) for j in range(n)] for i in range(n)]  # m19
    for mask in range(1, (1 << n) - 1):
        s = [(mask >> i) & 1 for i in range(n)]
        start = [i for i in range(n) if s[i] > s[i - 1]]  # m20
        end = [i for i in range(n) if s[i] < s[i - 1]]  # m21
        price = min(sum(dist[a][b] for a, b in zip(start, ends)) for ends in it.permutations(end))  # m22
        if price + s[-1] * total != max(selected(p, mask) for p in pts):  # m23
            return False
    return True


def match(rows, k, adj):
    if not k:
        return not rows
    return any(match(rows ^ (1 << j), k - 1, adj) for j in adj[k - 1] if rows & (1 << j))  # m24


def test_chart(w, star, permutations):
    n = len(w)
    arcs = []
    for u in star:
        i, j = [a for a in range(n) if w[a] != u[a]]
        check(w[i] > w[j], "apex inversion")
        arcs.append((i, j))
    check(not ({i for i, j in arcs} & {j for i, j in arcs}), "nonalternating apex")
    adj = [set([w[i]]) for i in range(n)]
    for i, j in arcs:
        adj[i].add(w[j])  # m25
    support = set()
    for v in permutations:
        rows = 0
        for k, a in enumerate(v, 1):
            rows |= 1 << a  # m26
            if not match(rows, k, adj):
                break
        else:
            support.add(v)
    return support


def suite(smoke):
    expect = {3: [5, 6, 2], 4: [14, 28, 20, 5], 5: [42, 120, 135, 70, 14]}
    check(nc((2, 0, 1)) and not nc((1, 2, 0)), "backwards cycle")
    check(not nc((2, 3, 0, 1)), "crossing involution")
    check(points([(2, 0, 1)]) == [(2, 1, 3)], "inverse action")
    check(selected([9, 2, 4], 5) == 13, "coordinate subset")
    check(cyclic_certificate([(4, 3, 2, 1)]), "singleton interval hull")
    check(not cyclic_certificate([(4, 3, 2, 1), (2, 1, 4, 3)]), "nonalcoved segment")
    out = []
    for n in ((3, 4) if smoke else (3, 4, 5)):
        perms = list(it.permutations(range(n)))
        vs = [v for v in perms if nc(v)]
        pts = points(vs)
        rr = constraints(vs, pts)
        sol, nodes = enumerate_all(len(vs), rr)
        check(len(rr) == {3: 18, 4: 152, 5: 1090}[n], "exact constraint census")
        check(nodes == {3: 27, 4: 135, 5: 763}[n], "deterministic search tree")
        if n <= 4:
            brute = {s for s in range(1, 1 << len(vs)) if okay(s, rr)}
            check(brute == sol, "direct all-subsets sweep")
        check(sol == forest_faces(n, vs), "independent forest comparison")
        hist = Counter()
        for s in sorted(sol):
            pv = [i for i in range(len(vs)) if s & (1 << i)]  # m27
            verts = [vs[i] for i in pv]
            hist[len(pv)] += 1
            check(cyclic_certificate([pts[i] for i in pv]), "interval support")
            w = max(verts)  # m28
            star = [u for u in verts if roots(w, u)]  # m29
            recovered = test_chart(w, star, perms)
            check(recovered == set(verts), "Hall chart reconstruction")
            rank = len(star)
            check(len(verts) == 1 << rank, "cube vertex number")
            for v in verts:
                check(sum(roots(v, u) for u in verts) == rank, "no root diagonals")
        counts = [hist[1 << d] for d in range(n)]  # m30
        check(counts == expect[n] and sum(counts) == len(sol), "face count")
        out.append(dict(n=n, vertices=len(vs), cut_rules=len(rr), nodes=nodes, histogram=counts))
    return out


CHANGES = {
    1: ("reverse=True", "reverse=False"), 2: ("block[a] != block[b]", "block[a] == block[b]"),
    3: ("== 2", "== 1"), 4: ("w.index(a)", "w[a]"), 5: ("if (k >> i) & 1", "if not ((k >> i) & 1)"),
    6: ("s > value", "s >= value"), 7: ("h & near[i]", "h | near[i]"), 8: ("h & ~r", "h & r"),
    9: ("not mask & r", "mask & r"), 10: ("forbid |= h", "forbid |= x"), 11: ("forbid |= x", "forbid |= h"),
    12: ("force |= left", "force |= h"), 13: ("((t, hi),)", "((lo, hi),)"),
    14: ("v[b], v[a]  #", "v[a], v[b]  #"), 15: ("a == 1", "a == 0"), 16: ("a == 0", "a == 1"),
    17: ("== yes", "!= yes"), 18: ("p[:i]", "p[i:]"), 19: ("v[j] - v[i]", "v[i] - v[j]"),
    20: ("s[i] > s[i - 1]", "s[i] < s[i - 1]"), 21: ("s[i] < s[i - 1]", "s[i] > s[i - 1]"),
    22: ("price = min", "price = max"), 23: ("s[-1] * total", "s[0] * total"), 24: ("k - 1, adj)", "0, adj)"),
    25: ("adj[i].add(w[j])", "adj[j].add(w[i])"), 26: ("1 << a", "1 << (n - 1 - a)"),
    27: ("if s &", "if not s &"), 28: ("max(verts)", "min(verts)"), 29: ("if roots(w, u)", "if w < u"),
    30: ("hist[1 << d]", "hist[d + 1]"),
}


def mutations():
    lines = Path(__file__).read_text(encoding="ascii").splitlines(True)
    flags = []
    if sys.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    if sys.flags.optimize:
        flags.append("-" + "O" * sys.flags.optimize)
    env = os.environ.copy()
    env["QFL_PARENT_FLAGS"] = str((sys.flags.optimize, sys.flags.no_site, sys.dont_write_bytecode))
    killed = []
    with tempfile.TemporaryDirectory() as folder:
        for i, (a, b) in sorted(CHANGES.items()):
            tag = "# m%02d" % i
            pos, = [j for j, line in enumerate(lines) if line.rstrip().endswith(tag)]
            check(lines[pos].count(a) == 1, "mutation specification %s" % tag)
            changed = list(lines)
            changed[pos] = changed[pos].replace(a, b)
            dest = Path(folder).joinpath("mut_%02d.py" % i)
            dest.write_bytes("".join(changed).encode("ascii"))
            proc = subprocess.run([sys.executable] + flags + [str(dest), "--child"], capture_output=True, env=env)
            check(proc.returncode == 19 and proc.stdout == b"MATH_DIFFERENCE\n" and not proc.stderr,
                  "surviving or invalid mutant %s: %r %r" % (tag, proc.stdout, proc.stderr))
            killed.append(i)
    return killed


if __name__ == "__main__":
    if sys.argv[1:] == ["--child"]:
        state = (sys.flags.optimize, sys.flags.no_site, sys.dont_write_bytecode)
        if os.environ.get("QFL_PARENT_FLAGS") != str(state):
            raise SystemExit("child flags differ")
        try:
            suite(True)
        except ValueError as exc:
            if not str(exc).startswith("mathematical discrepancy:"):
                raise
            print("MATH_DIFFERENCE")
            raise SystemExit(19)
        print("NO_DIFFERENCE")
    elif sys.argv[1:] in ([], ["--mutate"]):
        result = {"census": suite(False)}
        if sys.argv[1:]:
            result["mathematical_mutants_killed"] = mutations()
        print(json.dumps(result, sort_keys=True, separators=(",", ":")))
    else:
        raise SystemExit("usage: verify_qfl_polypositroid.py [--mutate]")
