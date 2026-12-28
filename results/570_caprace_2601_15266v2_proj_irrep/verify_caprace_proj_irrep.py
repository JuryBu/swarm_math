import sys
sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

import itertools
import os
import subprocess
import tempfile


class Numerical(Exception):
    pass


def eq(x, y, tag):
    if x != y:
        raise Numerical(tag)


def dmul(x, y):
    i = x % 4  # @01
    k = y % 4  # @02
    j = x // 4  # @03
    l = y // 4  # @04
    sign = 1 - 2 * j  # @05
    return (i + sign * k) % 4 + 4 * (j ^ l)  # @06


def prod(x, y):
    lo = dmul(x % 8, y % 8)  # @07
    hi = dmul(x // 8, y // 8)  # @08
    return lo + 8 * hi  # @09


def factchar(t, x):
    if t == 4:
        return (2, 0, -2, 0, 0, 0, 0, 0)[x]  # @10
    phase = (t % 2) * (x % 4) + (t // 2) * (x // 4)  # @11
    return (-1) ** (phase % 2)  # @12


def closure(seed, tab):
    s = set(seed) | {0}
    q = list(s)
    for g in q:
        for h in seed:
            z = tab[g][h]
            if z not in s:
                s.add(z)
                q.append(z)
    return frozenset(s)


def solve():
    d = [[dmul(x, y) for y in range(8)] for x in range(8)]
    eq(d[0], list(range(8)), "left unit")
    eq([r[0] for r in d], list(range(8)), "right unit")
    eq([d[1][1], d[4][4], d[4][1], d[1][4]], [2, 0, 7, 5], "generators")
    e = [[prod(x, y) for y in range(64)] for x in range(64)]
    for x in range(64):
        eq(e[0][x], x, "left")
        eq(e[x][0], x, "right")
        eq(e[1][x] % 8, d[1][x % 8], "first")
        eq(e[8][x] // 8, d[1][x // 8], "second")
    eq(all(e[e[x][y]][z] == e[x][e[y][z]] for x, y, z in itertools.product(range(64), repeat=3)), True, "assoc")
    for a, b in itertools.product(range(5), repeat=2):
        eq(sum(factchar(a, i) * factchar(b, i) for i in range(8)), 8 * (a == b), "orth")
    eq([factchar(t, 0) for t in range(5)], [1, 1, 1, 1, 2], "degrees")
    eq([factchar(t, 1) for t in range(5)], [1, -1, 1, -1, 0], "rot chars")
    eq([factchar(t, 4) for t in range(5)], [1, 1, -1, -1, 0], "flip chars")
    t = 18  # @13
    reps = sorted(set(min(x, e[x][t]) for x in range(64)))  # @14
    eq(len(reps), 32, "quotient size")
    eq(reps, list(range(16)) + list(range(32, 48)), "coset labels")
    idx = {v: i for i, v in enumerate(reps)}
    proj = [idx[min(x, e[x][t])] for x in range(64)]
    gtab = [[proj[e[x][y]] for y in reps] for x in reps]
    zset = {x for x in range(64) if all(e[x][y] == e[y][x] for y in range(64))}  # @15
    eq(zset, {0, 2, 16, 18}, "center")
    pre_h = {x for x in range(64) if x // 8 < 4}  # @34
    hset = frozenset(proj[x] for x in pre_h)
    eq(len(hset), 16, "relative subgroup")
    root_phase = lambda x: (x // 8) % 4  # @35
    eq(root_phase(t), 2, "weight extends to preimage")
    eq(all((root_phase(x) + root_phase(y) - root_phase(e[x][y])) % 4 == 0
           for x in pre_h for y in pre_h), True, "weight multiplicative")
    hk = {x for x in pre_h if (x % 8, root_phase(x)) in ((0, 0), (2, 2))}  # @36
    eq(hk, {0, t}, "faithful linear restriction")
    zq = frozenset(proj[x] for x in zset)  # @16
    eq(zq, frozenset((0, 2)), "regular center")
    inv = [row.index(0) for row in e]
    comm = [[e[e[x][y]][e[inv[x]][inv[y]]] for y in range(64)] for x in range(64)]  # @17
    eq(set(comm[1]), {0, 2}, "comm rot")
    eq(set(comm[8]), {0, 16}, "comm rot second")
    eq(set(comm[9]), zset, "comm both")
    normals = [frozenset((0,))]
    ns = set(normals)
    atoms = []
    for i, x in enumerate(reps):
        lift = {proj[c] for c in comm[x]}  # @18
        atoms.append(closure(lift | {i}, gtab))
    for n in normals:
        for a in atoms:
            if not a <= n:
                v = closure(n | a, gtab)
                if v not in ns:
                    ns.add(v)
                    normals.append(v)
    eq(all(all(proj[e[e[h][reps[x]]][inv[h]]] in n for h in (1, 4, 8, 32) for x in n) for n in ns),
       True, "normality")
    invorder = sorted(ns, key=len, reverse=True)
    totals = []
    for w in (0, 1):
        levels = {}
        for a, b in itertools.product(range(5), repeat=2):
            deg = factchar(a, 0) * factchar(b, 0)  # @19
            value = factchar(a, t % 8) * factchar(b, t // 8)  # @20
            if value != (-1) ** w * deg:  # @21
                continue
            ker = frozenset(i for i, x in enumerate(reps) if
                            abs(factchar(a, x % 8) * factchar(b, x // 8)) == deg)  # @22
            levels[ker] = levels.get(ker, 0) + deg * deg  # @23
        eq(sum(levels.values()), 32, "sector size")
        eq(levels.get(zq, 0), 0 if w else 16, "CP mass")
        if w:
            eq(set.intersection(*map(set, levels)), set(zq), "common kernel")
        relmass = sum(v for n, v in levels.items() if n & hset <= zq)  # @37
        eq(relmass, 0 if w else 16, "fixed-class relative obstruction")
        exact = {}
        for n in invorder:
            p = [i for i in range(64) if proj[i] in n]  # @24
            der = closure({u for i in p for u in comm[i]}, e)
            blocked = w and t in der  # @25
            tau = len(p) // len(der | {e[z][t] for z in der})  # @26
            mass = 0 if blocked else tau * (32 // len(n))  # @27
            exact[n] = mass - sum(v for k, v in exact.items() if n < k)  # @28
            eq(exact[n], levels.get(n, 0), "independent inversion")
        totals.append(sum(v for k, v in exact.items() if k <= zq))
    eq(totals, [16, 0], "exact CP split")
    return len(ns)


def odd_test():
    p = 3
    hist = {}
    for a, b, c in itertools.product(range(p), repeat=3):
        vs = list(itertools.product(range(p), repeat=3))
        def rows(v):
            x, y, z = v
            return (-a * y - b * z, a * x - c * z, b * x + c * y)  # @29
        eq(all(sum(s * h for s, h in zip(rows(v), v)) % p == 0 for v in vs), True, "alternation")
        rad = [v for v in vs if not any(s % p for s in rows(v))]  # @30
        sizes = []
        for lam in vs:
            ker = [v for v in rad if sum(x * y for x, y in zip(lam, v)) % p == 0]  # @31
            sizes.append(len(ker))
        best = min(sizes)  # @32
        eq(best, 9 if (a, b, c) == (0, 0, 0) else 1, "rank-three defect")
        hist[best] = hist.get(best, 0) + 1
    eq(hist, {9: 1, 1: 26}, "defect law")
    # Nonsplit scalar kernels: Q[C3] and the quadratic and cubic powers below.
    roots = [x for x in range(-4, 5) if x ** 3 == 1]  # @33
    eq(roots, [1], "rational roots")
    eq([x for x in range(7) if x ** 3 % 7 == 1], [1, 2, 4], "split roots")


EDITS = [
    ("x % 4", "x % 2"), ("y % 4", "y % 2"), ("x // 4", "0"), ("y // 4", "0"),
    ("1 - 2 * j", "1"), ("j ^ l", "j & l"), ("x % 8, y % 8", "y % 8, x % 8"),
    ("x // 8, y // 8", "y // 8, x // 8"), ("lo + 8 * hi", "hi + 8 * lo"),
    ("2, 0, -2, 0", "2, 0, 2, 0"), ("(t % 2)", "(t // 2)"), ("phase % 2", "phase % 1"),
    ("18", "2"), ("min(x,", "max(x,"), ("== e[y][x]", "!= e[y][x]"), ("proj[x]", "0"),
    ("e[inv[x]][inv[y]]", "e[inv[y]][inv[x]]"), ("proj[c]", "0"),
    ("factchar(b, 0)", "factchar(b, 1)"), ("t // 8", "0"), ("!=", "=="),
    ("== deg", "!= deg"), ("deg * deg", "deg"), ("proj[i] in n", "proj[i] not in n"),
    ("t in der", "t not in der"), ("len(p) //", "len(n) //"), ("32 //", "16 //"),
    ("if n < k", "if k < n"), ("a * x - c * z", "a * x + c * z"),
    ("not any", "not all"), ("== 0", "!= 0"), ("min(sizes)", "max(sizes)"), ("== 1", "== -1"),
    ("x // 8 < 4", "x // 8 < 2"), ("(x // 8) % 4", "(x // 8) % 2"),
    ("(2, 2)", "(2, 0)"), ("n & hset <= zq", "not n & hset <= zq"),
]


def mutate():
    with open(__file__, "r", encoding="ascii", newline="") as fp:
        lines = fp.readlines()
    opts = [sys.executable]
    if sys.flags.dont_write_bytecode:
        opts.append("-B")
    if sys.flags.no_site:
        opts.append("-S")
    opts.extend(["-O"] * sys.flags.optimize)
    expected = ",".join(map(str, (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)))
    with tempfile.TemporaryDirectory() as temp:
        dest = os.path.join(temp, "changed.py")
        for i, (old, new) in enumerate(EDITS, 1):
            src = list(lines)
            tag = "# @%02d" % i
            j, = [j for j, line in enumerate(src) if line.rstrip().endswith(tag)]
            eq(src[j].count(old), 1, "unique mutation")
            src[j] = src[j].replace(old, new)
            with open(dest, "wb") as fp:
                fp.write("".join(src).encode("ascii"))
            r = subprocess.run(opts + [dest, "--child", expected], capture_output=True, timeout=30)
            if r.returncode != 7 or not r.stdout.startswith(b"NUMERIC:") or r.stderr:
                raise ValueError("survived or nonnumeric: %02d %s %s" % (i, r.stdout, r.stderr))
    print("Physical single-line mathematical mutants numerically rejected: %d" % len(EDITS))


if __name__ == "__main__":
    if "--child" in sys.argv:
        actual = ",".join(map(str, (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)))
        if actual != sys.argv[-1]:
            sys.exit(10)
    try:
        k = solve()
        odd_test()
    except Numerical as err:
        print("NUMERIC:", err)
        sys.exit(7)
    print("D8 x D8: 64 lifts, 32 quotient elements, %d normal subgroups." % k)
    print("Direct tensor rows and scalar-kernel inversion agree on both sectors; CP masses 16 and 0.")
    print("Order-16 subgroup: trivial restriction of multiplier, faithful linear row, relative masses 16/0.")
    print("Inversion on (C3)^3: 27 forms, least defects 9:1 and 1:26. Root checks passed.")
    if "--mutate" in sys.argv:
        mutate()
