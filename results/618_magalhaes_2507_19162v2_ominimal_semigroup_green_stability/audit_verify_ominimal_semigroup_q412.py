"""Independent finite algebra checks and unbounded normal-form shift model; no imported data."""
import ast
import itertools
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
prod = itertools.product


class Mismatch(Exception):
    pass


def eq(a, b, tag):
    if a != b:
        raise Mismatch(tag)


def table(n, f):
    return tuple(tuple(f(i, j) for j in range(n)) for i in range(n))


def unitize(t):
    n = len(t)
    d = range(n)
    for i in d:
        if all(t[i][j] == j and t[j][i] == j for j in d):  # m01
            return t, i  # m02

    def f(i, j):
        if i == n:
            return j  # m03
        if j == n:
            return i  # m04
        return t[i][j]  # m05
    return table(n + 1, f), n


def opposite(t):
    return table(len(t), lambda i, j: t[j][i])  # m06


def right(t, x):
    return set(t[x])  # m07


def left(t, x):
    return {row[x] for row in t}  # m08


def two(t, x):
    return set().union(*(right(t, k) for k in left(t, x)))  # m09


def sandwich(t, u, s, v):
    return t[t[u][s]][v]  # m10


def pair(t, p, q):
    u, v = p
    a, b = q
    l = t[u][a]  # m11
    r = t[b][v]  # m12
    return l, r  # m13


def stabilizers(t, s, x):
    return {(u, v) for u in range(len(t)) for v in right(t, x) if sandwich(t, u, s, v) == s}  # m14


def seeds(t, s, x):
    sx = t[s][x]  # m15
    return {(a, t[x][b]) for a, b in prod(range(len(t)), repeat=2) if sandwich(t, a, sx, b) == s}  # m16


def idem(t, i):
    return t[i][i] == i  # m17


def projections(t, z):
    return {(e, f) for e, f in z if idem(t, e) and idem(t, f)}  # m18


def factors(t, x, f):
    return {k for k in range(len(t)) if t[x][k] == f}  # m19


def absorb(t, e, s, f):
    sf = t[s][f]  # m20
    fold = t[sandwich(t, e, s, f)][f]  # m21
    flat = t[t[e][s]][t[f][f]]  # m22
    return sf, fold, flat


def recovery(t, s, x, k):
    return t[t[s][x]][k]  # m23


def translate(t, s, x, k, w):
    return t[t[s][x]][t[k][w]]  # m24


def independently_generated(t, s, sides):
    seen = {s}
    while True:
        extra = set()
        for i in range(len(t)):
            for y in seen:
                if "l" in sides:
                    extra.add(t[i][y])
                if "r" in sides:
                    extra.add(t[y][i])
        if extra <= seen:
            return seen
        seen.update(extra)


def finite(t0, counts):
    t, one = unitize(t0)
    m = len(t0)
    old = range(m)
    oldids = [i for i in old if all(t0[i][z] == t0[z][i] == z for z in old)]
    eq((len(t), one), (m, oldids[0]) if oldids else (m + 1, m), "unitization-size")
    d = range(len(t))
    for i, j in prod(d, repeat=2):
        expected = j if i == one else i if j == one else t0[i][j]
        eq(t[i][j], expected, "multiplication")
    ot = opposite(t)
    for i, j, k in prod(d, repeat=3):
        eq(ot[i][j], t[j][i], "opposite")
        eq(t[i][t[j][k]], t[t[i][j]][k], "assoc")
        eq(sandwich(t, i, j, k), t[i][t[j][k]], "action")
        eq(idem(t, i), t[i][i] == i, "idempotent")
        eq(factors(t, i, k), {y for y in d if t[i][y] == k}, "factor-enumeration")
    for i, j, k, l in prod(d, repeat=4):
        eq(pair(t, (i, j), (k, l)), (t[i][k], t[l][j]), "composition")
    for a in (t, ot):
        ideals = [independently_generated(a, s, "lr") for s in d]
        rs = [independently_generated(a, s, "r") for s in d]
        ls = [independently_generated(a, s, "l") for s in d]
        for s in d:
            eq((two(a, s), right(a, s), left(a, s)), (ideals[s], rs[s], ls[s]), "ideals")
        for s, x in prod(old, repeat=2):
            z = stabilizers(a, s, x)
            sx = a[s][x]
            expected = {(i, j) for i, j in prod(d, repeat=2) if j in rs[x] and a[i][a[s][j]] == s}
            eq(z, expected, "stabilizer")
            eq(seeds(a, s, x), expected, "all-seeds")
            eq(bool(z), ideals[s] == ideals[sx], "J-witness-equivalence")
            if not z:
                continue
            counts[0] += 1
            sq = {p for p in z if pair(a, p, p) == p}
            eq(projections(a, z), sq, "projected-idempotents")
            eq(bool(sq), True, "finite-idempotent")
            for p, q in prod(z, repeat=2):
                pq = pair(a, p, q)
                eq(pq in z, True, "opposite-closure")
                counts[1] += 1
            for e, f in sq:
                eq(absorb(a, e, s, f), (s, s, s), "sandwich-absorption")
                for k in factors(a, x, f):
                    eq(recovery(a, s, x, k), s, "factor-lift")
                    for w in d:
                        eq(translate(a, s, x, k, w), a[s][w], "right-ideal-inclusion")
                counts[2] += 1
            eq(rs[sx], rs[s], "Green-right")
            eq(ideals[s], independently_generated(opposite(a), s, "lr"), "Green-dual-J")
            eq(rs[s], independently_generated(opposite(a), s, "l"), "Green-dual-RL")


def bicycle(p, q):
    i, j = p
    k, l = q
    c = min(j, k)  # m25
    left_exp = i + k - c  # m26
    right_exp = j + l - c  # m27
    return left_exp, right_exp  # m28


def apply_partial(p, n):
    i, j = p
    if n < j:  # m29
        return None
    return i + n - j  # m30


def partial_comp(p, q, n):
    m = apply_partial(q, n)  # m31
    return None if m is None else apply_partial(p, m)  # m32


def in_bicycle_right(p, value):
    return value[0] >= p[0]  # m33


def in_bicycle_left(p, value):
    return value[1] >= p[1]  # m34


def undone(p):
    i, j = p
    return (0, i), (j, 0)  # m35


def noncompact():
    d = list(prod(range(4), repeat=2))
    neutral = (0, 0)
    up = (1, 0)
    down = (0, 1)
    eq(bicycle(down, up), neutral, "down-up")
    eq(bicycle(up, down), (1, 1), "up-down")
    for p, q in prod(d, repeat=2):
        pq = bicycle(p, q)
        for n in range(12):
            img = None if n < q[1] else n - q[1] + q[0]
            oracle = None if img is None or img < p[1] else img - p[1] + p[0]
            eq(partial_comp(p, q, n), oracle, "shift-action")
            eq(apply_partial(pq, n), oracle, "normal-form")
        eq(in_bicycle_right(p, q), any(bicycle(p, w) == q for w in prod(range(7), repeat=2)), "right-shift")
        eq(in_bicycle_left(p, q), any(bicycle(w, p) == q for w in prod(range(7), repeat=2)), "left-shift")
        l, r = undone(p)
        eq(bicycle(bicycle(l, p), r), neutral, "bisimplicity")
    z = {(u, v) for u, v in prod(d, repeat=2) if bicycle(u, v) == neutral and in_bicycle_right(up, v)}
    eq(z, {((0, n), (n, 0)) for n in range(1, 4)}, "positive-stabilizer")
    for (u, v), (a, b) in prod(z, repeat=2):
        degree = u[1] + a[1]
        eq((bicycle(u, a), bicycle(b, v)), ((0, degree), (degree, 0)), "positive-addition")
        eq((bicycle(u, u), bicycle(v, v)) == (u, v), False, "no-bicycle-idempotent-in-T")
    eq(in_bicycle_right(up, neutral), False, "strict-right")
    eq(in_bicycle_left(down, neutral), False, "strict-left")


def models():
    yield ((0,),)
    for entries in prod(range(2), repeat=4):
        t = (entries[:2], entries[2:])
        if all(t[t[i][j]][k] == t[i][t[j][k]] for i, j, k in prod(range(2), repeat=3)):
            yield t
    constant = table(3, lambda i, j: 0)
    c4 = table(4, lambda i, j: (i + j) % 4)
    lzero = table(3, lambda i, j: i)
    rzero = table(3, lambda i, j: j)
    rect = table(4, lambda i, j: (i // 2) * 2 + j % 2)
    yield from (constant, c4, lzero, rzero, rect)
    for maps in (list(prod(range(2), repeat=2)), list(itertools.permutations(range(3)))):
        yield table(len(maps), lambda i, j: maps.index(tuple(maps[i][k] for k in maps[j])))


def audit():
    counts = [0, 0, 0]
    noncompact()
    for t in models():
        finite(t, counts)
    # S3 x S3^op at s=x=1: the stabilizer is the inverse graph.
    g = list(models())[-1]
    z = stabilizers(g, 0, 0)
    wrong = sum((g[a][c], g[b][d]) not in z for (a, b), (c, d) in prod(z, repeat=2))
    eq(wrong, 18, "wrong-order-negative-control")
    return counts


# Each edit addresses a different, tagged mathematical source line. Only the marked line changes.
EDITS = (
    ('and t[j][i] == j', 'or t[j][i] == j'),
    ('return t, i', 'return t, (i + 1) % n'),
    ('return j', 'return i'),
    ('return i', 'return j'),
    ('t[i][j]', 't[j][i]'),
    ('t[j][i]', 't[i][j]'),
    ('set(t[x])', '{row[x] for row in t}'),
    ('{row[x] for row in t}', 'set(t[x])'),
    ('for k in left(t, x)', 'for k in right(t, x)'),
    ('t[t[u][s]][v]', 't[t[s][u]][v]'),
    ('t[u][a]', 't[a][u]'),
    ('t[b][v]', 't[v][b]'),
    ('l, r', 'r, l'),
    ('v in right(t, x)', 'v in left(t, x)'),
    ('t[s][x]', 't[x][s]'),
    ('(a, t[x][b])', '(a, t[b][x])'),
    ('== i', '!= i'),
    ('and idem', 'or idem'),
    ('t[x][k] == f', 't[k][x] == f'),
    ('t[s][f]', 't[f][s]'),
    ('[f]', '[e]'),
    ('t[f][f]', 't[e][e]'),
    ('t[t[s][x]][k]', 't[t[x][s]][k]'),
    ('t[k][w]', 't[w][k]'),
    ('min(j, k)', 'max(j, k)'),
    ('i + k - c', 'i + j - c'),
    ('j + l - c', 'k + l - c'),
    ('left_exp, right_exp', 'right_exp, left_exp'),
    ('n < j', 'n <= j'),
    ('i + n - j', 'j + n - i'),
    ('apply_partial(q, n)', 'apply_partial(p, n)'),
    ('apply_partial(p, m)', 'apply_partial(q, m)'),
    ('value[0] >= p[0]', 'value[0] <= p[0]'),
    ('value[1] >= p[1]', 'value[1] <= p[1]'),
    ('(0, i), (j, 0)', '(0, j), (i, 0)'),
)


def flag_signature():
    return (sys.flags.optimize, sys.flags.no_site, sys.dont_write_bytecode)


def signature():
    return ",".join(str(int(i)) for i in flag_signature())


def mutate():
    lines = Path(__file__).read_bytes().decode("ascii").splitlines(True)
    flags = ["-B"] if sys.dont_write_bytecode else []
    flags += ["-S"] if sys.flags.no_site else []
    flags += ["-O"] * sys.flags.optimize
    labels = []
    with tempfile.TemporaryDirectory() as td:
        for idx, (before, after) in enumerate(EDITS, 1):
            marker = "  # m%02d\n" % idx
            row, = [n for n, line in enumerate(lines) if line.endswith(marker)]
            eq(lines[row].count(before), 1, "unique-edit")
            copy = lines[:]
            copy[row] = copy[row].replace(before, after)
            eq(sum(a != b for a, b in zip(copy, lines)), 1, "physical-line")
            src = "".join(copy)
            ast.parse(src)
            path = Path(td, "mutant_%02d.py" % idx)
            path.write_bytes(src.encode("ascii"))
            rc = subprocess.run([sys.executable, *flags, str(path), "--child", signature()], capture_output=True)
            eq(rc.returncode, 23, "survivor-or-crash-%02d" % idx)
            eq(rc.stderr, b"", "mutant-stderr")
            label = rc.stdout.decode("ascii").strip().split()
            eq(label[:1], ["KILL"], "not-mathematical")
            eq(len(label), 2, "bad-kill")
            labels.append("%02d:%s" % (idx, label[1]))
    print("Physical single-line kills %d/%d" % (len(labels), len(EDITS)))
    print("Kill signatures:", " ".join(labels))


def main():
    if sys.argv[1:2] == ["--child"]:
        if sys.argv[2:] != [signature()]:
            return 97
        try:
            audit()
        except Mismatch as e:
            print("KILL", str(e))
            return 23
        return 0
    counts = audit()
    print("%d finite models, each orientation; strict infinite-shift controls checked" % len(list(models())))
    print("J cases %d; opposite-closure products %d; idempotent sandwich witnesses %d" % tuple(counts))
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    elif sys.argv[1:]:
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
