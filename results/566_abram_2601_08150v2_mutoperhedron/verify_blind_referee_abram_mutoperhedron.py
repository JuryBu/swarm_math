"""Independent arithmetic referee. --mutate runs physical variants of the functions below."""
import itertools as it
import sys
import subprocess
import tempfile
from collections import Counter
from functools import lru_cache
from math import factorial
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failed(Exception):
    pass


def need(ok, why):
    if not ok:
        raise Failed(why)


def det(m):
    a = [list(r) for r in m]
    n = len(a)
    if not n:
        return 1
    prev = sign = 1
    for j in range(n - 1):
        k = next((k for k in range(j, n) if a[k][j]), None)
        if k is None:
            return 0
        if k != j:
            a[k], a[j] = a[j], a[k]
            sign = -sign
        v = a[j][j]
        for k in range(j + 1, n):
            for t in range(j + 1, n):
                a[k][t] = (v * a[k][t] - a[k][j] * a[j][t]) // prev
        prev = v
    return sign * a[-1][-1]


def graph(c):
    blue = [((i, s), (i + 1, s)) for i in range(c + 1) for s in (0, 1)]
    red = [((i, s), (i, 1 - s)) for i in range(1, c + 1) for s in (0, 1)]
    return blue + red


def path(a):
    v = [(0, a[0])]
    for i, s in enumerate(a):
        if s != v[-1][1]:
            v.append((i, s))
        v.append((i + 1, s))
    return tuple(v)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def normal(a):
    return tuple(v - a[-1] for v in a[:-1])


def check_flow(c):
    n = c + 1
    e = graph(c)
    nodes = list(it.product(range(1, n), (0, 1)))
    b = [[int(h == v) - int(t == v) for t, h in e] for v in nodes]
    up = [2 * i + 1 for i in range(n)]
    free = up + [2 * c] + [2 * n + 2 * i for i in range(c)]
    dep = [i for i in range(len(e)) if i not in free]
    need(abs(det([[row[i] for i in dep] for row in b])) == 1, "balance minor")
    basis = []
    for s in (0, 1):
        basis.append([int(i < 2 * n and i % 2 == s) for i in range(len(e))])
    for i in range(c):
        basis.append([int(j in (2 * n + 2 * i, 2 * n + 2 * i + 1)) for j in range(len(e))])
    for i in range(c):
        y = [int(i == k) for k in range(n)]
        blue = list(it.chain.from_iterable((-v, v) for v in y))
        red = list(it.chain.from_iterable((0, u - v) for u, v in zip(y, y[1:])))
        basis.append(blue + red)
    need(all(dot(row, v) == 0 for row in b for v in basis), "signed flow balance")
    udet = det([[v[j] for j in free] for v in basis])
    need(abs(udet) == 1, "free-coordinate basis minor")
    for k, v in enumerate(basis):
        target = tuple(int(k == 2 + c + i) for i in range(c))
        need(normal(tuple(v[j] for j in up)) == target, "exceptional quotient")
    for a in it.product((0, 1), repeat=n):
        vs = path(a)
        used = list(zip(vs, vs[1:]))
        v = [int(edge in used) for edge in e]
        need(sum(v) == len(used) and all(not dot(row, v) for row in b), "route lift")
        need(tuple(v[j] for j in up) == a, "route label")
    return (len(e), len(b), len(basis), len(free) - c, abs(udet))


def arcs(a):
    stops = [0] + [i for i in range(1, len(a)) if a[i] != a[i - 1]] + [len(a)]
    return tuple((l, r, a[l]) for l, r in zip(stops, stops[1:]))


def arc_obstruction(d, e):
    for i, (l, r, s) in enumerate(d):
        for j, (p, q, t) in enumerate(e):
            if s != t:
                continue
            if l < p <= r < q or p < l <= q < r:
                return True
            if r != q or l == p:
                continue
            k, h = i + 1, j + 1
            while k < len(d) and h < len(e) and d[k] == e[h]:
                k += 1
                h += 1
            if k < len(d) and h < len(e):
                if (p - l) * (e[h][1] - d[k][1]) > 0:
                    return True
    return False


def walks_obstruct(a, b):
    # All common vertex strings with all four flanks, including length-zero edge strings.
    for i in range(1, len(a) - 1):
        for j in range(1, len(b) - 1):
            if a[i] != b[j]:
                continue
            enter_a = a[i - 1][0] == a[i][0]
            enter_b = b[j - 1][0] == b[j][0]
            if enter_a == enter_b:
                continue
            k, h = i, j
            while k + 1 < len(a) and h + 1 < len(b) and a[k] == b[h]:
                exit_a = a[k][0] == a[k + 1][0]
                exit_b = b[h][0] == b[h + 1][0]
                if exit_a != enter_a and exit_b != enter_b:
                    return True
                k += 1
                h += 1
    return False


def switches(a):
    return tuple(int(x != y) for x, y in zip(a, a[1:]))


def witnesses(a, b):
    d = [k for k in range(len(a)) if a[k] != b[k]]
    for i, j in zip(d, d[1:]):
        if j == i + 1:
            if a[i] != a[j]:
                yield i, j
        elif (a[i] != a[i + 1]) != (a[j - 1] != a[j]):
            yield i, j


@lru_cache(None)
def ht(a):
    t = switches(a)
    scale = 4 ** (len(t) - 1)
    pairs = sum(4 ** (len(t) - 1 - (q - p)) * t[p] * t[q] for p, q in it.combinations(range(len(t)), 2))
    return scale * sum(t) - pairs


def exch(a, b, i, j):
    x = a[:i + 1] + b[i + 1:]
    y = b[:i + 1] + a[i + 1:]
    need(tuple(map(sum, zip(a, b))) == tuple(map(sum, zip(x, y))), "conservation")
    sc = 4 ** (len(a) - 2)
    drop = ht(a) + ht(b) - ht(x) - ht(y)
    t, u, f, g = map(switches, (a, b, x, y))
    c = len(t)
    d = tuple(l - r for l, r in zip(t, u))
    need((t[:i], u[:i], t[i + 1:], u[i + 1:]) == (f[:i], g[:i], g[i + 1:], f[i + 1:]), "swap")
    if j == i + 1:
        need((t[i], u[i], f[i], g[i]) == (1, 1, 0, 0), "immediate flip")
        loss = sum(sc // 4 ** abs(i - p) * (t[p] + u[p]) for p in range(c) if p != i)
        cross = sum(sc // 4 ** (q - p) * d[p] * d[q] for p in range(i) for q in range(i + 1, c))
        need(drop == 2 * sc - loss - cross, "immediate identity")
        need(3 * loss <= 4 * sc and 9 * abs(cross) <= sc and 9 * drop >= 5 * sc, "immediate bound")
    else:
        need((t[i], u[i]) == (f[i], g[i]), "fixed boundary")
        need(d[i] * d[j - 1] == -1 and not any(d[i + 1:j - 1]), "leading signs")
        lft = sum(4 ** p * d[p] for p in range(i + 1))
        rgt = sum(4 ** (c - 1 - q) * d[q] for q in range(j - 1, c))
        need(drop == -lft * rgt and drop > 0, "separated identity")
        need(3 * abs(lft - 4 ** i * d[i]) <= 4 ** i, "left tail")
        need(3 * abs(rgt - 4 ** (c - j) * d[j - 1]) <= 4 ** (c - j), "right tail")
    return drop


def check_pairs(c):
    words = list(it.product((0, 1), repeat=c + 1))
    diagrams = {a: arcs(a) for a in words}
    paths = {a: path(a) for a in words}
    count = [0, 0, 0, 0]
    low = [None, None]
    sc = 4 ** (c - 1)
    for a in words:
        need(ht(a) == ht(tuple(1 - s for s in a)), "complement height")
        need(2 * sc * sum(switches(a)) <= 3 * ht(a) <= 3 * sc * sum(switches(a)), "height bounds")
    for a, b in it.combinations(words, 2):
        w = list(witnesses(a, b))
        obs = arc_obstruction(diagrams[a], diagrams[b])
        need(obs == bool(w) == walks_obstruct(paths[a], paths[b]), "arc/word/walk")
        count[0] += 1
        count[1] += int(obs)
        for i, j in w:
            z = int(j != i + 1)
            drop = exch(a, b, i, j)
            count[2 + z] += 1
            low[z] = drop if low[z] is None else min(drop, low[z])
    return tuple(count), tuple(low), sc


def cliques(words):
    nb = {a: {b for b in words if b != a and not arc_obstruction(arcs(a), arcs(b))} for a in words}
    out = set()

    def visit(r, p, x):
        if not p and not x:
            out.add(frozenset(r))
        for a in sorted(p.copy()):
            visit(r | {a}, p & nb[a], x & nb[a])
            p.remove(a)
            x.add(a)

    visit(set(), set(words), set())
    return out


@lru_cache(maxsize=100000)
def small_det(m):
    if len(m) == 1:
        return m[0][0]
    a = m[0]
    return sum((-1) ** i * x * small_det(tuple(r[:i] + r[i + 1:] for r in m[1:])) for i, x in enumerate(a) if x)


def vertices(words, hs, total):
    rows = {a: normal(a) for a in words}
    rhs = {a: hs[a] - total * a[-1] for a in words}
    c = len(words[0]) - 1
    vr = {}
    for basis in it.combinations(words, c):
        m = tuple(rows[a] for a in basis)
        d = small_det(m)
        if not d:
            continue
        nums = []
        for j in range(c):
            u = tuple(r[:j] + (rhs[a],) + r[j + 1:] for a, r in zip(basis, m))
            nums.append(small_det(u) * (1 if d > 0 else -1))
        den = abs(d)
        sl = {a: rhs[a] * den - dot(rows[a], nums) for a in words}
        if min(sl.values()) < 0:
            continue
        need(all(x % den == 0 for x in nums), "integral feasible vertex")
        v = tuple(x // den for x in nums)
        vr[v + (total - sum(v),)] = frozenset(a for a in words if sl[a] == 0)
    return vr


def faces(c, words, vr, maximal):
    # Every face is a vertex-set intersection of facets. Store bitsets; subset order is the entire poset.
    vlist = sorted(vr)
    allv = (1 << len(vlist)) - 1
    masks = {a: sum(1 << i for i, v in enumerate(vlist) if a in vr[v]) for a in words}
    closure = {allv}
    for mask in masks.values():
        closure |= {s & mask for s in closure}
    need(0 in closure and len(set(masks.values())) == len(words), "bottom and facets")
    sub = {frozenset(t) for k in maximal for j in range(c + 1) for t in it.combinations(k, j)}
    label = {s: frozenset(a for a in words if (s & masks[a]) == s) for s in closure if s}
    need(len(label) == len(sub) and set(label.values()) == sub, "all face incidences")
    full = dict(label)
    full[0] = frozenset(words)
    ranked = Counter(c - len(t) for t in label.values())
    levels = {-1: [0]}
    levels.update({k: [s for s, t in label.items() if c - len(t) == k] for k in range(c + 1)})
    covers = 0
    for k in range(-1, c):
        for s in levels[k]:
            for q in levels[k + 1]:
                need(((s & q) == s) == (full[q] < full[s]), "cover incidence")
                covers += int((s & q) == s)
    return tuple(ranked[i] for i in range(c + 1)), covers


def all_poly(c):
    words = list(it.product((0, 1), repeat=c + 1))[1:-1]
    hs = {a: ht(a) for a in words}
    vr = vertices(words, hs, 0)
    maxc = cliques(words)
    need(set(vr.values()) == maxc and len(vr) == factorial(c + 1), "maximal clique labels")
    need(all(len(f) == c and abs(det([normal(a) for a in sorted(f)])) == 1 for f in maxc), "cone basis")
    need(all(tuple(-x for x in v) in vr for v in vr), "vertex central symmetry")
    f, edges = faces(c, words, vr, maxc)
    expect = ((2, 1), (6, 6, 1), (24, 36, 14, 1), (120, 240, 150, 30, 1))
    need(f == expect[c - 1], "face-vector")
    return f, edges


EXAMPLE = (
    (6, 12, 6, 2), (11, 1, 7, 7), (11, 7, 1, 7), (11, 7, 6, 2), (11, 6, 1, 8), (11, 1, 6, 8),
    (11, 6, 7, 2), (7, 11, 1, 7), (2, 12, 6, 6), (2, 6, 12, 6), (6, 12, 2, 6), (6, 6, 12, 2),
    (2, 12, 7, 5), (5, 12, 7, 2), (2, 7, 12, 5), (5, 7, 12, 2), (7, 1, 11, 7), (6, 2, 12, 6),
    (7, 1, 7, 11), (2, 6, 7, 11), (2, 7, 6, 11), (7, 7, 1, 11), (8, 6, 1, 11), (8, 1, 6, 11),
)


def example():
    words = list(it.product((0, 1), repeat=4))[1:-1]
    # Section numbers are one-based. Table in Example 9.17, not derived from this referee's heights.
    tbl = dict(zip(("1", "2", "3", "4", "12", "13", "14", "23", "24", "34", "123", "124", "134", "234"),
                   (11, 12, 12, 11, 18, 18, 19, 19, 18, 18, 24, 25, 25, 24)))
    hs = {a: tbl["".join(str(i + 1) for i, s in enumerate(a) if s)] for a in words}
    v = vertices(words, hs, 26)
    need(set(v) == set(EXAMPLE) and len(v) == 24, "Example 9.17 vertices")
    # Compare labelled normal cones; this is stronger than equality of face numbers.
    need(set(v.values()) == cliques(words), "Example 9.17 labels")
    return len(v)


def run(group):
    if group in ("flow", "all"):
        for c in range(1, 6):
            print("flow", c, check_flow(c))
    if group in ("pair", "all"):
        for c in range(1, 7):
            print("pair", c, check_pairs(c))
    if group in ("poly", "all"):
        end = 5 if group == "all" else 4
        for c in range(1, end):
            print("poly", c, all_poly(c))
    if group in ("ex", "all"):
        print("example", example())


# MUTATION TABLE
# Unique source fragments before this marker. One fresh file + interpreter per mathematical change.
MUT = [
    ("flow", "(i + 1, s)) for i", "(i + 1, 1 - s)) for i"),
    ("flow", "(i, 1 - s)) for i", "(i, s)) for i"),
    ("flow", "int(h == v) - int(t == v)", "int(h == v) + int(t == v)"),
    ("flow", "2 * i + 1 for i in range(n)", "2 * i for i in range(n)"),
    ("flow", "free = up + [2 * c]", "free = up + [2 * c + 1]"),
    ("flow", "i % 2 == s", "i % 2 == 0"),
    ("flow", "j in (2 * n + 2 * i, 2 * n + 2 * i + 1)", "j == 2 * n + 2 * i"),
    ("flow", "((-v, v) for v in y)", "((v, v) for v in y)"),
    ("flow", "((0, u - v) for u, v", "((0, v - u) for u, v"),
    ("flow", "v - a[-1] for v", "v + a[-1] for v"),
    ("flow", "if s != v[-1][1]:", "if s == v[-1][1]:"),
    ("pair", "if a[i] != a[i - 1]]", "if a[i] == a[i - 1]]"),
    ("pair", "if s != t:", "if s == t:"),
    ("pair", "l < p <= r < q or p < l <= q < r", "l < p < r < q or p < l < q < r"),
    ("pair", "if r != q or l == p:", "if r == q or l == p:"),
    ("pair", "(e[h][1] - d[k][1]) > 0", "(e[h][1] - d[k][1]) < 0"),
    ("pair", "if enter_a == enter_b:", "if enter_a != enter_b:"),
    ("pair", "exit_a != enter_a and exit_b != enter_b", "exit_a == enter_a and exit_b == enter_b"),
    ("pair", "if a[k] != b[k]]", "if a[k] == b[k]]"),
    ("pair", "if a[i] != a[j]:", "if a[i] == a[j]:"),
    ("pair", "!= (a[j - 1] != a[j]):", "== (a[j - 1] != a[j]):"),
    ("pair", "int(x != y) for x, y", "int(x == y) for x, y"),
    ("pair", "scale * sum(t) - pairs", "scale * sum(t) + pairs"),
    ("pair", "- 1 - (q - p)) * t[p]", "- (q - p)) * t[p]"),
    ("pair", "x = a[:i + 1] + b[i + 1:]", "x = a[:i] + b[i:]"),
    ("pair", "l - r for l, r in zip(t, u)", "l + r for l, r in zip(t, u)"),
    ("pair", "2 * sc - loss - cross", "2 * sc - loss + cross"),
    ("pair", "abs(i - p) * (t[p] + u[p])", "abs(i - p) * (t[p] - u[p])"),
    ("pair", "4 ** (c - 1 - q) * d[q]", "4 ** (c - q) * d[q]"),
    ("pair", "drop == -lft * rgt", "drop == lft * rgt"),
    ("poly", "nb[a], x & nb[a]", "nb[a], x - nb[a]"),
    ("poly", "if not p and not x:", "if not p or not x:"),
    ("poly", "s & mask for s in closure", "s | mask for s in closure"),
    ("poly", "if (s & masks[a]) == s", "if (s & masks[a]) == masks[a]"),
    ("poly", "(-1) ** i * x * small_det", "1 ** i * x * small_det"),
    ("poly", "if sl[a] == 0)", "if sl[a] > 0)"),
    ("ex", "hs[a] - total * a[-1]", "hs[a] + total * a[-1]"),
    ("ex", "(total - sum(v),)", "(total + sum(v),)"),
    ("ex", "(11, 12, 12, 11, 18, 18", "(10, 12, 12, 11, 18, 18"),
]


def mutated():
    content = Path(__file__).read_bytes().decode("ascii")
    before, after = content.split("\n# MUTATION TABLE\n")
    flags = ["-B", "-S"] + ["-O"] * sys.flags.optimize
    with tempfile.TemporaryDirectory() as work:
        def child(p, g):
            args = [sys.executable] + flags + [str(p), "--child", g, str(sys.flags.optimize)]
            return subprocess.run(args, capture_output=True, check=False)

        out = Path(work).joinpath("referee.py")
        out.write_bytes(content.encode("ascii"))
        for g in sorted({g for g, _, _ in MUT}):
            z = child(out, g)
            need(z.returncode == 0 and z.stdout.endswith(b"CONTROL-PASS\n") and not z.stderr, "control " + g)
        for num, (group, old, new) in enumerate(MUT, 1):
            need(before.count(old) == 1 and "\n" not in old + new and old != new, "mutation site " + str(num))
            edit = before.replace(old, new) + "\n# MUTATION TABLE\n" + after
            need(sum(a != b for a, b in zip(content.splitlines(), edit.splitlines())) == 1, "physical edit")
            target = Path(work).joinpath("change_%02d.py" % num)
            target.write_bytes(edit.encode("ascii"))
            z = child(target, group)
            need(z.returncode == 7 and z.stdout.startswith(b"KILLED ") and not z.stderr, "survivor " + str(num))
            print("mutation %02d:" % num, z.stdout.decode("ascii").strip())
    print("physical mutants", len(MUT), "killed")


def main():
    if sys.argv[1:2] == ["--child"]:
        mode_ok = sys.flags.optimize == int(sys.argv[3])
        need(sys.flags.dont_write_bytecode and sys.flags.no_site and mode_ok, "flags")
        from contextlib import redirect_stdout
        from io import StringIO
        with redirect_stdout(StringIO()):
            run(sys.argv[2])
        print("CONTROL-PASS")
    elif sys.argv[1:] == ["--mutate"]:
        mutated()
    else:
        need(not sys.argv[1:], "usage: [--mutate]")
        run("all")


if __name__ == "__main__":
    try:
        main()
    except Failed as exc:
        print("KILLED", exc)
        raise SystemExit(7)
