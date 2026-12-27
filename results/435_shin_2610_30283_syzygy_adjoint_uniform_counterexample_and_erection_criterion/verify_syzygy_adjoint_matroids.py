from __future__ import annotations

import ast
import itertools
import pathlib
import random
import subprocess
import sys
import tempfile
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(value, name):
    if not value:
        raise ValueError("audit: " + name)


def pc(x):
    return bin(x).count("1")


def bits(x):
    while x:
        b = x & -x
        yield b
        x ^= b


def inside(a, b):
    return (a & b) == a


def subsets(n, size):
    return [sum(t) for t in itertools.combinations([1 << i for i in range(n)], size)]


def join(items):
    value = 0
    for t in items:
        value |= t
    return value


def rank2_circuits(parts):
    classes, start = [], 0
    for p in parts:
        classes.append(((1 << p) - 1) << start)
        start += p
    res = []
    for size in (2, 3):
        for z in subsets(start, size):
            groups = sum(bool(z & c) for c in classes)
            if (size, groups) in ((2, 1), (3, 3)):
                res.append(z)
    return tuple(sorted(res))


def gaussian(circuits):
    @lru_cache(None)
    def floor(z):
        return join(c for c in circuits if inside(c, z))

    @lru_cache(None)
    def possible(rows, goal):
        if goal in rows:
            return True
        if len(rows) < 2:
            return False
        if not inside(goal, join(rows)):
            return False
        for p in rows:
            for b in bits(p & ~goal):
                w = tuple(sorted({floor((x | p) ^ b) if x & b else x for x in rows if x != p}))
                if possible(w, goal):
                    return True
        return False

    def rounds(rows):
        a = tuple(sorted(rows))
        sizes = [len(a)]
        while True:
            w = tuple(c for c in circuits if possible(a, c))
            if w == a:
                return sizes, w
            need(set(a) < set(w), "extensivity")
            a = w
            sizes.append(len(a))

    return rounds, possible, floor


def connected(rows):
    if not rows:
        return False
    a = rows[0]
    while True:
        b = join(x for x in rows if x & a)
        if a == b:
            return all(x & a for x in rows)
        a = b


def phi(d, n, m):
    cap = [x for x in range(1 << n) if pc(x) <= m]
    ext = set(d)
    for a, b in itertools.combinations(d, 2):
        i = a & b
        if i in d or pc(a | b) > m + 1:
            continue
        for p in bits(i):
            ext.add((a | b) ^ p)
    return {x for x in cap if any(inside(a, x) for a in ext)}


def full_rank(seed, n):
    d = set(seed)
    while True:
        e = phi(d, n, n)
        if e == d:
            return max(pc(x) for x in range(1 << n) if x not in d)
        d = e


def blocks(seed, n, s):
    if s <= 1:
        return True, 0
    j = s - 1
    e = (1 << n) - 1
    d = {x for x in seed if pc(x) <= s}
    rounds = 0
    while True:
        nxt = phi(d, n, s)
        if all(x in d or pc(x) > j for x in nxt):
            break
        d = nxt
        rounds += 1
    ind = [x for x in range(e + 1) if pc(x) <= j and x not in d]
    rr = [max(pc(b) for b in ind if inside(b, x)) for x in range(e + 1)]
    if rr[e] < j:
        return False, rounds
    pieces = {x for x in ind if pc(x) == j}
    pieces.update(x for x in d if pc(x) == s and rr[x] == j)
    closure = [join(b for b in bits(e) if rr[x | b] == rr[x]) for x in range(e + 1)]
    while True:
        if e in pieces:
            return False, rounds
        new = set()
        for p in pieces:
            q = p | join(closure[x] for x in ind if pc(x) < j and inside(x, p))
            new.add(q)
        if new != pieces:
            pieces = new
            continue
        pair = next(((a, b) for a, b in itertools.combinations(pieces, 2) if rr[a & b] == j), None)
        if pair is None:
            return True, rounds
        a, b = pair
        pieces = (pieces - {a, b}) | {a | b}


def abstract_sample(n, rules):
    e = (1 << n) - 1
    spans = []
    for a in range(e + 1):
        t = a
        while True:
            u = t | join(b for x, b in rules if inside(x, t))
            if u == t:
                break
            t = u
        spans.append(t)
    sizes = [min(pc(i) for i, z in enumerate(spans) if inside(x, z)) for x in range(e + 1)]
    d = {x for x in range(e + 1) if sizes[x] < pc(x)}
    return sizes[e], d


def trace_table(cc, seed, base, paths):
    a = tuple(sorted(seed))
    _, _, floor = gaussian(cc)
    for t, pivots in paths:
        w = a
        for z, b in pivots:
            need(t not in w and z in w and b & z and not (b & t), "trace pivot")
            w = tuple(sorted({floor((y | z) ^ b) if b & y else y for y in w if y != z}))
        need(t in w, "trace target")
        a = tuple(sorted(set(a) | {t}))
    need(pc(base) == 2 and base not in cc, "base")
    for e in bits(63 ^ base):
        f = [c for c in cc if inside(c, base | e)]
        need(len(f) == 1 and f[0] in a, "fundamental")


def forest_states(rows):
    initial = tuple((i, 1 << i, row) for i, row in enumerate(rows))

    @lru_cache(None)
    def inspect(active, previous):
        for i, family, row in active:
            u = join(rows[b.bit_length() - 1] for b in bits(family))
            need(inside(row, u) and pc(u) >= 2 * pc(family) + 1, "tree support")
            for c in bits(u ^ row):
                need(any(c == q and (family & (1 << k)) for q, k in previous), "pivot injection")
            need(pc(u ^ row) < pc(family) and (pc(row) > 3 or row == rows[i]), "private survivor")
        if len(active) < 2:
            return
        for i, g, p in active:
            for c in bits(p):
                kept = {}
                for k, f, x in active:
                    if k != i:
                        val = ((x | p) ^ c) if x & c else x
                        fam = (f | g) if x & c else f
                        kept.setdefault(val, (k, fam, val))
                inspect(tuple(sorted(kept.values())), previous + ((c, i),))

    inspect(initial, ())


def main(verbose=True):
    need(pc(15) == 4 and pc(0) == 0, "weight")
    need(tuple(bits(25)) == (1, 8, 16), "singletons")
    need(inside(3, 7) and not inside(5, 3), "subset")
    need(subsets(4, 3) == [7, 11, 13, 14], "triples")
    need(join([3, 5, 7]) == 7, "union")
    need(connected([7, 28, 112]) and not connected([7, 56]), "components")
    tests = [
        ((3, 2, 1), (11, 13, 22), 10),
        ((3, 1, 1, 1), (11, 13, 22), 13),
        ((2, 2, 2), (15, 21, 26), 11),
        ((2, 2, 1, 1), (7, 13, 26), 14),
        ((2, 1, 1, 1, 1), (7, 13, 26), 17),
        ((1,) * 6, (7, 11, 28), 20),
    ]
    a1 = [(6, [(41, 1), (50, 16)]), (3, [(41, 32), (27, 8), (6, 4)])]
    a2 = [(26, [(37, 1), (50, 32)]), (3, [(37, 32), (23, 4), (26, 8)]),
          (22, [(3, 1), (26, 8), (38, 32)])]
    certs = [(18, a1 + [(24, [(3, 1), (6, 2), (44, 4)])]),
             (18, a1 + [(26, [(3, 1), (6, 4), (42, 32)])]),
             (5, [(21, [(37, 32)]), (3, [(42, 32), (15, 4), (26, 8)]),
                  (12, [(3, 1), (22, 2), (48, 16)])]),
             (18, a2), (18, a2),
             (20, [(28, [(35, 1), (52, 32)]), (21, [(35, 32), (23, 2), (28, 8)]),
                   (22, [(21, 1), (28, 8), (52, 32)])])]
    rowsout = []
    for parts, hs, cnt in tests:
        cc = rank2_circuits(parts)
        need(len(cc) == cnt, "partition")
        seed = tuple(sorted(63 ^ x for x in hs))
        need(all(c in cc for c in seed), "dual complements")
        rounds, possible, floor = gaussian(cc)
        need(floor(63) == 63 and floor(1) == 0, "cyclic core")
        need(possible((seed[0],), seed[0]), "base success")
        need(not possible((), seed[0]), "empty failure")
        hist, final = rounds(seed)
        need(final == cc, "six-point cover")
        base, paths = certs[len(rowsout)]
        trace_table(cc, seed, base, paths)
        rowsout.append(hist)
    cc = rank2_circuits((1,) * 6)
    rounds, ok, floor = gaussian(cc)
    hist, final = rounds((7, 11, 49))
    need(final == cc and hist[0] == 3 and hist[-1] == 20, "uniform six")
    need(floor(15) == 15 and floor(3) == 0, "multicircuit core")
    seed = (7, 11, 14, 49)
    need(ok(seed, 28) and ok(seed, 44), "two new points separately")
    cc7 = rank2_circuits((1,) * 7)
    rounds7, ok7, unused_floor = gaussian(cc7)
    tallies = [0, 0]
    for a in itertools.combinations(cc7, 3):
        if join(a) != 127 or not connected(a):
            continue
        ds = sorted(sum(bool(c & t) for c in a) for t in bits(127))
        tag = 0 if ds[-1] == 3 else 1
        need(not any(ok7(a, c) for c in cc7 if c not in a), "tight tree fixed")
        tallies[tag] += 1
    need(tallies == [105, 630], "all seven-point trees")
    need(any(ok7((7, 11), c) for c in (13, 14)), "pencil")
    for n in range(6, 13):
        pieces = subsets(n, 6)
        seen = {pieces[0]}
        todo = [pieces[0]]
        while todo:
            x = todo.pop()
            for y in pieces:
                if y not in seen and pc(x & y) == 5:
                    seen.add(y)
                    todo.append(y)
        need(len(seen) == len(pieces), "Johnson connectivity")
        need(all(any(inside(c, q) for q in pieces) for c in subsets(n, 3)), "six cover")
    for loose in ((7, 25, 97, 385), (7, 28, 112, 448), (7, 25, 104, 400)):
        forest_states(loose)
    for d in (2, 3, 4, 5):
        core = (1 << (d - 2)) - 1
        attach = lambda x: (x << (d - 2)) | core
        first = tuple(attach(x) for x in (7, 11, 14, 49))
        family = tuple(subsets(d + 4, d + 1))
        _, lift_ok, _ = gaussian(family)
        need(all(lift_ok(first, attach(c)) for c in (28, 44)), "core lift")
    need(phi({3, 6}, 3, 3) == {3, 5, 6, 7}, "elimination")
    need(phi({2, 3, 6, 7}, 3, 3) == {2, 3, 6, 7}, "guard")
    base = [(5, []), (6, [(3, 12), (48, 12)]), (5, [(3, 4), (12, 16)])]
    rng = random.Random(50063)
    for i in range(200):
        n = 5 + i % 2
        rules = [(rng.choice(subsets(n, rng.choice((2, 3)))), 1 << rng.randrange(n))
                 for _ in range(2 + i % 10)]
        base.append((n, rules))
    stats = [0, 0, 0]
    for n, rules in base:
        s, d = abstract_sample(n, rules)
        eq, k = blocks(d, n, s)
        r = full_rank(d, n)
        need(eq == (r == s), "partition versus independent full iteration")
        stats[eq] += 1
        stats[2] += k
    need(all(stats), "mixed blocking outcomes")
    if verbose:
        print("six-point Gaussian round sizes:", rowsout)
        print("uniform six-point construction:", hist)
        print("tight triples on seven points, star/path:", tallies)
        print("six-subset covers and overlap connectivity: n=6..12")
        print("six minimality certificates; three ancestry-tree shapes; uniform lifts d=2..5")
        print("independent full-set comparison, strict/equal/warmup-rounds:", stats)


# Mutation catalogue
CASES = [
    ('bin(x).count("1")', 'bin(x).count("0")'),
    ('yield b\n', 'yield x\n'),
    ('(a & b) == a', '(a & b) == b'),
    ('range(n)], size)', 'range(n - 1)], size)'),
    ('value |= t', 'value ^= t'),
    ('start += p', 'start += 1'),
    ('((2, 1), (3, 3))', '((2, 2), (3, 3))'),
    ('(1 << p) - 1', '(1 << p)'),
    ('if inside(c, z)', 'if inside(z, c)'),
    ('if goal in rows:', 'if goal not in rows:'),
    ('if len(rows) < 2:', 'if len(rows) < 3:'),
    ('if not inside(goal, join(rows)):', 'if inside(goal, join(rows)):'),
    ('for b in bits(p & ~goal):', 'for b in bits(p & goal):'),
    ('floor((x | p) ^ b)', 'floor((x & p) ^ b)'),
    ('if x & b else x', 'if not (x & b) else x'),
    ('for x in rows if x != p', 'for x in rows if x == p'),
    ('if possible(w, goal):', 'if not possible(w, goal):'),
    ('for c in circuits if possible(a, c)', 'for c in circuits if c in a'),
    ('if not rows:', 'if rows:'),
    ('return all(x & a for x in rows)', 'return any(x & a for x in rows)'),
    ('if i in d or pc(a | b) > m + 1:', 'if i not in d or pc(a | b) > m + 1:'),
    ('ext.add((a | b) ^ p)', 'ext.add(a | b)'),
    ('if any(inside(a, x) for a in ext)', 'if all(inside(a, x) for a in ext)'),
    ('return max(pc(x) for x in range(1 << n) if x not in d)',
     'return min(pc(x) for x in range(1 << n) if x not in d)'),
    ('j = s - 1', 'j = s'),
    ('if rr[e] < j:', 'if rr[e] <= j:'),
    ('if e in pieces:', 'if e not in pieces:'),
    ('if pair is None:\n            return True', 'if pair is None:\n            return False'),
    ('if rr[a & b] == j', 'if rr[a & b] > j'),
    ('return sizes[e], d', 'return sizes[0], d'),
    ('if sizes[x] < pc(x)', 'if sizes[x] > pc(x)'),
    ('if pc(x) <= j and x not in d', 'if pc(x) < j and x not in d'),
]


def mutations():
    path = pathlib.Path(__file__)
    whole = path.read_text(encoding="ascii")
    head, tail = whole.split("# Mutation catalogue", 1)
    with tempfile.TemporaryDirectory() as out:
        for i, (old, new) in enumerate(CASES, 1):
            need(head.count(old) == 1, "nonunique mutant " + str(i))
            data = head.replace(old, new, 1) + "# Mutation catalogue" + tail
            ast.parse(data)
            dst = pathlib.Path(out, "change_" + str(i) + ".py")
            dst.write_bytes(data.encode("ascii"))
            cmd = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                cmd.append("-O")
            proc = subprocess.run(cmd + [str(dst)], capture_output=True, timeout=12)
            need(proc.returncode != 0 and b"audit:" in proc.stderr, "surviving or invalid mutant " + str(i))
    print("single-site physical mutants killed:", len(CASES), "survivors: 0")


if __name__ == "__main__":
    main()
    if sys.argv[1:] == ["--mutate"]:
        mutations()
    else:
        need(not sys.argv[1:], "unexpected arguments")
