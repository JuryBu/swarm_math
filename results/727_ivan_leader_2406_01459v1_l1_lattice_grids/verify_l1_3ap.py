"""Offline exact checks for affine tables and monochromatic Manhattan grids."""

import ast
import collections
import itertools
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

C = collections.Counter


def demand(cond, msg):
    if not cond:
        raise ValueError(msg)


def neat(d):
    return {k: v for k, v in d.items() if v}


def weights(r, m):
    # Rational Lagrange interpolation: evaluate p(1) for p(0)=0, deg(p)<=r.
    nodes = [i * i * m * m for i in range(1, r + 1)]
    out = []
    for u in nodes:
        w = Fraction(1, u)
        for v in nodes:
            if v != u:
                w *= Fraction(1 - v, u - v)
        out.append(w)
    return out


def difference(r, m):
    w = weights(r, m)
    den = math.lcm(*(f.denominator for f in w))
    d = C({1: den, -1: den, 0: -2 * den})
    for i, f in enumerate(w, 1):
        k = int(f * den)
        d[i * m] -= k
        d[-i * m] -= k
        d[0] += 2 * k
    return neat(d)


def divide_once(poly):
    lo, hi = min(poly), max(poly)
    run = 0
    ans = {}
    for j in range(lo, hi):
        run -= poly.get(j, 0)
        ans[j] = run
    demand(run == poly.get(hi, 0), "not divisible at one")
    return neat(ans)


def ghost(r, m):
    d = difference(r, m)
    p = d
    for _ in range(2 * r + 1):
        p = divide_once(p)
    f = {(0, j): a for j, a in p.items()}
    for j in range(-r, r + 1):
        nxt = C()
        for (x, v), a in f.items():
            nxt[x, v + 1] += a
            nxt[x + j, v] -= a
        f = neat(nxt)
    return f


def slope(f):
    out = C()
    for (x, v), a in f.items():
        out[v] += a
    return neat(out)


def projection(f, j):
    out = C()
    for (x, v), a in f.items():
        out[x + j * v] += a
    return neat(out)


def costs(f):
    pos = sum(abs(v) * a for (_, v), a in f.items() if a > 0)
    neg = sum(abs(v) * (-a) for (_, v), a in f.items() if a < 0)
    return neg, pos


def tent(m):
    low, high = C(), C()
    for x in range(1 - m, m):
        w = m - abs(x)
        high[x, -1] += w
        high[x, 1] += w
        low[x, 0] += 2 * w
    low[0, 0] -= 2
    low[0, -m] += 1
    low[0, m] += 1
    return neat(low), neat(high)


def smooth(f, length):
    # Exact arbitrary length by a sweep of piecewise-constant X-slices.
    events = {}
    for (x, v), a in f.items():
        events.setdefault(x, C())[v] += a
        events.setdefault(x + length, C())[v] -= a
    prev = min(events)
    slab = C()
    low, high = 0, 0
    for x in sorted(events):
        a, b = costs({(0, v): n for v, n in slab.items()})
        low += (x - prev) * a
        high += (x - prev) * b
        slab.update(events[x])
        prev = x
    demand(not neat(slab), "open last slice")
    return low, high


def switch(h, q, a, b):
    copies = b - a
    changed = (h - q) * a
    demand(0 <= changed <= q * copies, "not enough slots")
    return (q * copies - changed) * a + changed * b


def grids(dim, side, d, parity):
    points = [p for p in itertools.product(range(side), repeat=dim) if sum(p) % 2 == parity]
    idx = {p: i for i, p in enumerate(points)}
    steps = [v for v in itertools.product(range(-d, d + 1), repeat=dim)
             if sum(map(abs, v)) == d and v > (0,) * dim]
    triples = []
    for x in points:
        for v in steps:
            u = tuple(s - t for s, t in zip(x, v))
            w = tuple(s + t for s, t in zip(x, v))
            if u in idx and w in idx:
                triples.append((idx[u], idx[x], idx[w]))
    return len(points), triples


def sat(n, es):
    # Not-all-equal triples. Pin one vertex using color symmetry.
    masks = [sum(1 << i for i in e) for e in es]
    full = (1 << n) - 1

    def visit(red, blue):
        while True:
            before = (red, blue)
            for e in masks:
                if not (blue & e):
                    z = e & ~red
                    if not z:
                        return None
                    if not (z & (z - 1)):
                        blue |= z
                if not (red & e):
                    z = e & ~blue
                    if not z:
                        return None
                    if not (z & (z - 1)):
                        red |= z
            if before == (red, blue):
                break
        unset = full & ~(red | blue)
        if not unset:
            return red
        score = {}
        for e in masks:
            if red & e and blue & e:
                continue
            z = e & unset
            weight = 3 if e & ~unset else 1
            while z:
                bit = z & -z
                score[bit] = score.get(bit, 0) + weight
                z -= bit
        bit = max(score, key=score.get) if score else unset & -unset
        hit = visit(red | bit, blue)
        return hit if hit is not None else visit(red, blue | bit)

    return visit(1, 0)


def plain_witness(mask, es):
    return mask is not None and all(len({(mask >> i) & 1 for i in e}) == 2 for e in es)


def grids_test():
    for side, parity, count, edges, possible in [(4, 0, 32, 48, True), (4, 1, 32, 48, True),
                                                 (5, 0, 63, 177, False)]:
        n, es = grids(3, side, 2, parity)
        demand((n, len(es)) == (count, edges), "grid inventory")
        ans = sat(n, es)
        demand((ans is not None) == possible, "finite grid decision")
        if possible:
            demand(plain_witness(ans, es), "invalid coloring certificate")
    # Independent oracle for every 3-uniform hypergraph on five vertices.
    ks = list(itertools.combinations(range(5), 3))
    for sub in range(1 << len(ks)):
        es = [e for i, e in enumerate(ks) if (sub >> i) & 1]
        possible = any(plain_witness(w, es) for w in range(1, 32, 2))
        demand((sat(5, es) is not None) == possible, "solver oracle")


def obstruction_test():
    color = lambda z: (z // 4) % 2
    for u, v in itertools.product(range(-2, 3), repeat=2):
        if abs(u) + abs(v) == 2:
            s = 3 * u + v
            for x in range(8):
                demand(len({color(x - s), color(x), color(x + s)}) > 1, "planar strip")
    for v in itertools.product(range(-2, 3), repeat=3):
        d = sum(map(abs, v))
        if d % 2:
            demand(sum(v) % 2 == 1, "parity")
        for x in [(-1, 0, 2), (1, 2, -3)]:
            q = lambda s: sum((a + s * b) ** 2 for a, b in zip(x, v))
            demand(q(1) + q(-1) - 2 * q(0) == 2 * sum(i * i for i in v), "quadratic")
    # For fixed squared step S, floor(Q/S) mod 4 rejects the progression.
    for s in range(1, 14):
        for q0 in range(4 * s):
            for cross in range(4 * s):
                cols = {((q0 + t * cross + t * t * s) // s) % 4 for t in (-1, 0, 1)}
                demand(len(cols) > 1, "fixed Euclidean step")


def exact_tests():
    demand(weights(2, 2) == [Fraction(5, 16), Fraction(-1, 64)], "interpolation example")
    for r in (1, 2, 3):
        for m in (3, 5, 9):
            d = difference(r, m)
            demand(all(sum(a * (v ** h) for v, a in d.items()) == 0 for h in range(2 * r + 1)), "moments")
            f = ghost(r, m)
            demand(slope(f) == d, "lifted slope marginal")
            demand(all(not projection(f, j) for j in range(-r, r + 1)), "evaluation histogram")
            for length in (1, 4, 11):
                brute = C()
                for (x, v), a in f.items():
                    for h in range(length):
                        brute[x + h, v] += a
                demand(smooth(f, length) == costs(brute), "sweep oracle")
            a, b = smooth(f, 10 ** 20)
            demand(0 < a < b and (m < 9 or b > 4 * a), "cost separation")
            demand(switch(2, 1, a, b) == 2 * (b - a) * a if b >= 2 * a else True, "switch")
    for m in range(2, 15):
        low, high = tent(m)
        demand(sum(low.values()) == sum(high.values()) == 2 * m * m, "tent rows")
        demand(costs(low)[1] == 2 * m and costs(high)[1] == 2 * m * m, "tent costs")
        for j in (-1, 0, 1):
            demand(projection(low, j) == projection(high, j), "tent marginal")
        for q in range(1, m + 1):
            demand(switch(m, q, 2 * m, 2 * m * m) == m * (2 * m * m - 2 * m) * 2 * m, "slot count")
    product_test()
    obstruction_test()
    grids_test()
    print("PASS: slope lifts r=1..3, nine exact high-ratio tables, thirteen tent pairs.")
    print("PASS: scaling and switches; planar obstruction; three-dimensional cube side threshold 5 (d=k=2).")
    print("PASS: both side-4 parity certificates; side-5 even slice UNSAT; 1024 exhaustive solver oracles.")


def product_test():
    # Explicit three-generator independent swaps, followed by a two-copy affine map.
    h, m, t = 3, 4, 3
    lo, hi = tent(m)
    pairs = [[p for p in f for _ in range(f[p])] for f in (lo, hi)]
    a, b = 2 * m, 2 * m * m
    for q in (1, 2, 3):
        rows, orig = [], []
        for l in range(t):
            for i in range(h):
                for copy in range(b - a):
                    active = i < q
                    chosen = active and i * (b - a) + copy < (h - q) * a
                    for table, dest in [(pairs[int(chosen)], rows), (pairs[0], orig)]:
                        for x, v in table:
                            dest.append((x, v if active else 0, l))
        for z in itertools.product((-1, 0, 1), repeat=t):
            switched = [x + v * z[l] for x, v, l in rows]
            before = [x + v * z[l] for x, v, l in orig]
            demand(C(switched) == C(before), "full word orbit")
        gens = [[v if lab == l else 0 for _, v, lab in rows] for l in range(t)]
        gens = [g + list(reversed(g)) + [0] * len(g) for g in gens]
        demand(all(sum(map(abs, g)) == 2 * h * (b - a) * a for g in gens), "replicated mesh")
        demand(all(sum(v != 0 for v in col) <= 1 for col in zip(*gens)), "disjoint supports")


# Substrings are changed only in the executable prefix, never in this list.
MUTANTS = [
    ("i * i * m * m for i", "i * m * m for i"),
    ("Fraction(1, u)", "Fraction(2, u)"),
    ("Fraction(1 - v, u - v)", "Fraction(2 - v, u - v)"),
    ("0: -2 * den", "0: -den"),
    ("d[i * m] -= k", "d[i * m] += k"),
    ("d[-i * m] -= k", "d[-i * m] += k"),
    ("d[0] += 2 * k", "d[0] += k"),
    ("run -= poly.get(j, 0)", "run += poly.get(j, 0)"),
    ("ans[j] = run", "ans[j] = -run"),
    ("range(2 * r + 1):", "range(2 * r):"),
    ("nxt[x, v + 1] += a", "nxt[x, v + 2] += a"),
    ("nxt[x + j, v] -= a", "nxt[x + j, v] += a"),
    ("out[v] += a", "out[v + 1] += a"),
    ("out[x + j * v] += a", "out[x + (j + 1) * v] += a"),
    ("return neg, pos", "return pos, neg"),
    ("w = m - abs(x)", "w = m + abs(x)"),
    ("high[x, -1] += w", "high[x, -2] += w"),
    ("low[x, 0] += 2 * w", "low[x, 0] += w"),
    ("low[0, 0] -= 2", "low[0, 0] -= 1"),
    ("low[0, -m] += 1", "low[0, -m] += 2"),
    ("x + length, C()", "x + length + 1, C()"),
    ("low += (x - prev) * a", "low += (x - prev) * b"),
    ("high += (x - prev) * b", "high += (x - prev) * a"),
    ("copies = b - a", "copies = b + a"),
    ("changed = (h - q) * a", "changed = (h - q) * b"),
    ("sum(p) % 2 == parity", "sum(p) % 2 != parity"),
    ("sum(map(abs, v)) == d and", "sum(map(abs, v)) < d and"),
    ("idx[u], idx[x], idx[w]", "idx[u], idx[u], idx[w]"),
    ("return visit(1, 0)", "return 0"),
    ("if not unset:", "if unset:"),
    ("s = 3 * u + v", "s = u + v"),
    ("(z // 4) % 2", "(z // 8) % 2"),
    ("int(chosen)", "int(not chosen)"),
    ("g + list(reversed(g))", "g + list(reversed([0] * len(g)))"),
]


def mutate():
    with open(__file__, "r", encoding="ascii") as inp:
        src = inp.read()
    head, tail = src.split("\nMUTANTS = ", 1)
    with tempfile.TemporaryDirectory() as tmp:
        for number, (old, new) in enumerate(MUTANTS, 1):
            demand(head.count(old) == 1 and old != new, "ambiguous replacement " + old)
            altered = head.replace(old, new) + "\nMUTANTS = " + tail
            demand(sum(u != v for u, v in zip(src.splitlines(), altered.splitlines())) == 1, "line scope")
            ast.parse(altered)
            path = os.path.join(tmp, "case_%02d.py" % number)
            with open(path, "wb") as out:
                out.write(altered.encode("ascii"))
            proc = subprocess.run([sys.executable, "-B", "-S", path, "--child"], capture_output=True, timeout=60)
            demand(proc.returncode != 0 and b"ValueError" in proc.stderr, "surviving or invalid mutant " + old)
            demand(b"ValueError: source width" not in proc.stderr, "nonsemantic kill " + old)
    print("PASS: %d/%d compiled single-line on-disk mutants detected." % (len(MUTANTS), len(MUTANTS)))


def main():
    with open(__file__, "rb") as inp:
        src = inp.read()
    code = src.decode("ascii")
    demand(b"\r" not in src and src.endswith(b"\n") and not src.startswith(b"#!"), "source format")
    demand(max(map(len, code.splitlines())) <= 115, "source width")
    for node in ast.walk(ast.parse(code)):
        demand(type(node).__name__ not in {"Div", "Assert"}, "forbidden syntax")
        if isinstance(node, ast.Constant):
            demand(type(node.value).__name__ != "float", "inexact constant")
    demand(sys.argv[1:] in ([], ["--mutate"], ["--child"]), "unexpected arguments")
    exact_tests()
    if sys.argv[1:] == ["--mutate"]:
        mutate()


if __name__ == "__main__":
    main()
