"""Independent exact arithmetic checks for a flag formula for ordinary resurgence."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial, gcd
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failed(Exception):
    pass


def check(ok, label):
    if not ok:
        raise Failed(label)


def bits(s):
    return tuple(i for i in range(s.bit_length()) if (s >> i) & 1)


def weight(s):
    return len(bits(s))  # m01


def sub(s, t):
    return (s & t) == s  # m02


def dot(a, s):
    return sum(a[i] for i in bits(s))  # m03


def inc(s, n):
    return tuple((s >> i) & 1 for i in range(n))  # m04


def exchange(bs):
    family = set(bs)
    for a, b in product(bs, repeat=2):
        for i in bits(a & ~b):
            if not any((a ^ (1 << i) ^ (1 << j)) in family for j in bits(b & ~a)):  # m05
                return False
    return True


def blocker(bs, n):
    hits = [s for s in range(1 << n) if all(s & b for b in bs)]  # m06
    return tuple(s for s in hits if not any(t != s and sub(t, s) for t in hits))  # m07


def ranks(bs, n):
    return [max(weight(s & b) for b in bs) for s in range(1 << n)]  # m08


def close(s, rk, n):
    return sum(1 << i for i in range(n) if rk[s | (1 << i)] == rk[s])  # m09


def sigma(a, bs):
    return min(dot(a, b) for b in bs)  # m10


def coheight(s, rk):
    return rk[-1] - rk[(len(rk) - 1) ^ s]  # m11


def flags(a, rk):
    n = len(a)
    full = (1 << n) - 1
    out, sym, last = [0] * n, 0, 0
    for h in sorted(set(a) - {0}):
        s = sum(1 << i for i, v in enumerate(a) if v >= h)  # m12
        t = full ^ close(full ^ s, rk, n)
        step = h - last  # m13
        sym += step * coheight(t, rk)
        for i in bits(t):
            out[i] += step
        last = h
    return sym, tuple(out)


def addv(a, b):
    return tuple(x + y for x, y in zip(a, b))


def lev(a, b):
    return all(x <= y for x, y in zip(a, b))  # m14


def integer_oracle(edges):
    @lru_cache(None)
    def solve(a):
        best = 0
        for s in edges:
            if all(a[i] >= 1 for i in bits(s)):  # m15
                smaller = tuple(x - ((s >> i) & 1) for i, x in enumerate(a))
                best = max(best, 1 + solve(smaller))  # m16
        return best
    return solve


def powers(edges, bound):
    """Forward multiplication of ideals, distinct from integer_oracle's subtractions."""
    n = len(bound)
    layer = {(0,) * n}
    generators = [inc(h, n) for h in edges]
    all_layers = []
    while layer:
        all_layers.append(layer)
        nxt = {addv(a, g) for a in layer for g in generators}
        layer = {v for v in nxt if lev(v, bound)}
    return all_layers


def packing(columns, capacity):
    """Maximize sum with 0-1 columns. Exact primal simplex with Bland tie-breaking."""
    n, k = len(capacity), len(columns)
    rows = []
    for i in range(n):
        line = [Q((s >> i) & 1) for s in columns]
        rows.append(line + [Q(i == j) for j in range(n)] + [Q(capacity[i])])
    obj = [Q(-1)] * k + [Q(0)] * (n + 1)
    basis = list(range(k, k + n))
    while True:
        entering = [j for j, x in enumerate(obj[:-1]) if x < 0]
        if not entering:
            break
        j = min(entering)
        choices = [(Q(row[-1], row[j]), basis[i], i) for i, row in enumerate(rows) if row[j] > 0]
        check(bool(choices), "finite packing ray")
        p = min(choices)[2]
        pv = rows[p][j]
        rows[p] = [Q(x, pv) for x in rows[p]]
        for i in range(n):
            if i != p:
                q = rows[i][j]
                rows[i] = [x - q * y for x, y in zip(rows[i], rows[p])]
        q = obj[j]
        obj = [x - q * y for x, y in zip(obj, rows[p])]
        basis[p] = j
    primal = [Q(0)] * k
    for i, j in enumerate(basis):
        if j < k:
            primal[j] = rows[i][-1]
    dual = obj[k:-1]
    used = [sum(z for s, z in zip(columns, primal) if s & (1 << i)) for i in range(n)]
    check(all(z >= 0 for z in primal + dual), "LP certificate signs")
    check(lev(used, capacity), "LP primal feasibility")
    check(all(dot(dual, s) >= 1 for s in columns), "LP dual coverage")
    check(sum(primal) == obj[-1] == sum(c * y for c, y in zip(capacity, dual)), "LP strong duality")
    return obj[-1], primal  # m17


def period(z):
    d = 1
    for x in z:
        v = x.denominator
        d = d * v // gcd(d, v)  # m18
    return d


def det_period(n):
    d = 1
    for i in range(1, factorial(n) + 1):  # m19
        d = d * i // gcd(i, d)
    return d


def labeled(n):
    for r in range(n + 1):
        candidates = [s for s in range(1 << n) if weight(s) == r]
        for l in range(1, len(candidates) + 1):
            for bs in combinations(candidates, l):
                if exchange(bs):
                    yield bs


def indicators(bs, n, unit=0):
    e, rk, edges = (1 << n) - 1, ranks(bs, n), blocker(bs, n)
    order = integer_oracle(edges)
    parts = []
    for f in range(e):
        if close(f, rk, n) != f:
            continue
        s, k = e ^ f, coheight(e ^ f, rk)
        supported = [h for h in edges if sub(h, s)]  # m20
        lp, z = packing(supported, inc(s, n))
        d = unit or period(z)
        scaled = tuple(d * v for v in inc(s, n))
        check(order(scaled) == d * lp, "period integral equality")
        parts.append((s, k, lp, d))
    return parts, order


def invariants(bs, n, unit=0):
    parts, order = indicators(bs, n, unit)
    slope = max(Q(k, p) for s, k, p, d in parts)  # m21
    wald = min(Q(weight(s), k) for s, k, p, d in parts)  # m22
    residual = Q(0)
    todo = [(s, k, d) for s, k, p, d in parts if d > 1]
    for gaps in product(*(range(d) for s, k, d in todo)):  # m23
        active = [(s, g) for (s, k, d), g in zip(todo, gaps) if g]
        if any(not (sub(s, t) or sub(t, s)) for (s, _), (t, _) in combinations(active, 2)):
            continue
        cap = tuple(sum(g for s, g in active if s & (1 << i)) for i in range(n))
        sym = sum(g * k for (s, k, d), g in zip(todo, gaps))  # m24
        check(sym == sigma(cap, bs), "chain simultaneous minimum")
        ratio = Q(sym, 1 + order(cap))  # m25
        residual = max(residual, ratio)
    return slope, max(residual, slope), wald, residual  # m26


def coloring(edges, n):
    """Dual of fractional coloring: one variable per vertex; constraints maximal independent sets."""
    full = (1 << n) - 1
    indep = [s for s in range(1 << n) if not any(sub(h, s) for h in edges)]
    maxi = [s for s in indep if not any(s != t and sub(s, t) for t in indep)]
    if any(not any(s & (1 << i) for s in maxi) for i in range(n)):
        return None
    cols = [sum(1 << j for j, s in enumerate(maxi) if s & (1 << i)) for i in bits(full)]
    return packing(cols, [1] * len(maxi))[0]  # m27


def fano_bases():
    return tuple(sum(1 << (i - 1) for i in v) for v in combinations(range(1, 8), 3) if v[0] ^ v[1] ^ v[2])


def feasible_picks(picks, generators, a):
    return all(sum((generators[j] >> i) & 1 for j in picks) <= v for i, v in enumerate(a))  # m28


def triangle_v(a):
    x, y, z = sorted(a)
    return min(x + y, (x + y + z) // 2)  # m29


def triangle_s(v):
    return (4 * v + 2) // 3  # m30


def blocks(k):
    ans = Q(0)
    for residues in product(range(3), repeat=k):
        s = sum(triangle_s(i) for i in residues)
        ans = max(ans, Q(s, 1 + sum(residues)))  # m31
    return max(Q(4, 3), ans)  # m32


def fano():
    bs = fano_bases()
    check(len(bs) == 28 and exchange(bs), "binary Fano bases")
    n, full, edges = 7, 127, blocker(bs, 7)
    lines = [sum(1 << (int(c) - 1) for c in s) for s in ("167", "257", "347", "356", "246", "145", "123")]
    gens = tuple(full ^ l for l in lines)  # m33
    check(set(gens) == set(edges) and len(gens) == 7, "Fano quartics not cubics")
    check(all(weight(x & y) == 1 for x, y in combinations(lines, 2)), "line intersections")
    r = ranks(bs, n)
    flats = [s for s in range(128) if close(s, r, n) == s]
    check(sorted(weight(s) for s in flats) == [0] + [1] * 7 + [3] * 7 + [7], "Fano flats")
    lp, z = packing(list(edges), (1,) * 7)
    check(lp == Q(7, 4) and period(z) == 4, "full Fano LP")
    check(packing(list(bs), (1,) * 7)[0] == Q(7, 3), "fractional base packing")
    check(coloring(edges, 7) == Q(7, 4), "Fano fractional chromatic")
    certs = [(), (1,), (1,), (1, 6, 7), (1, 2, 3), (1, 1, 2, 3), (1, 1, 2, 3), (1, 1, 2, 3, 6, 7)]
    exact = []
    for (t, u), cert in zip(product(range(4), range(2)), certs):
        a = (t,) + (t + u,) * 6  # m34
        check(feasible_picks(tuple(j - 1 for j in cert), gens, a), "printed packing")
        v = integer_oracle(edges)(a)
        exact.append(v)
        check(sigma(a, bs) == 3 * t + 2 * u, "Fano symbolic layer")
        check(Q(sigma(a, bs), 1 + v) <= Q(9, 5), "Fano residual bound")
    check(exact == [0, 1, 1, 3, 3, 4, 4, 6], "exact Fano residuals")
    five = list(combinations_with_replacement(range(7), 5))  # m35
    check(len(five) == 462 and not any(feasible_picks(v, gens, (3,) * 7) for v in five), "quintuple hole")
    check(feasible_picks(tuple(range(7)) * 5, gens, (21,) * 7), "seventh power closure")
    parts, order = indicators(bs, 7)
    profiles = sorted((k, p, d) for s, k, p, d in parts)
    check(profiles == [(1, 1, 1)] * 7 + [(2, Q(3, 2), 2)] * 7 + [(3, Q(7, 4), 4)], "Fano periods")
    target = (Q(12, 7), Q(9, 5), Q(7, 3), Q(9, 5))
    check(invariants(bs, n) == target, "Fano exact and asymptotic")
    # Nontrivial dilation: ordinary order need not be floor(P) at small capacity.
    for j in (1, 2):
        check(order((4 * j,) * 7) == 7 * j, "period repetition")
    return exact


def examples():
    check(weight(13) == 3 and weight(0) == 0, "cardinality")
    check(sub(2, 6) and not sub(3, 6) and sub(7, 7), "inclusion")
    check(dot((4, 0, 2), 5) == 6 and inc(6, 3) == (0, 1, 1), "indicator cost")
    check(not exchange((3, 12)) and exchange((3, 5, 6)), "exchange positive and negative")
    tri = (3, 5, 6)
    rk = ranks(tri, 3)
    check(blocker(tri, 3) == tri and rk == [0, 1, 1, 2, 1, 2, 2, 2], "blocker and restrictions")
    check(close(3, rk, 3) == 7 and close(1, rk, 3) == 1, "closure")
    check(sigma((1, 3, 8), tri) == 4 and coheight(1, rk) == 0, "orders from bases")
    check(flags((2, 4, 1), rk) == (3, (2, 2, 1)), "compression of irregular levels")
    check(lev((1, 2), (1, 2)) and not lev((2, 0), (1, 9)), "capacity domination")
    check(integer_oracle(tri)((1, 1, 1)) == 1, "squarefree integer matching")
    check(packing(tri, [1, 1, 1])[0] == Q(3, 2), "triangle LP")
    check(period([Q(1, 2), Q(1, 3)]) == 6 and det_period(3) == 60, "determinantal denominators")
    check(invariants(tri, 3) == (Q(4, 3), Q(4, 3), Q(3, 2), Q(1)), "triangle flags")
    check(coloring(tri, 3) == 3, "fractional chromatic dual")
    check(coloring((1,), 1) is None, "singleton cannot be colored")
    check(not feasible_picks((0, 1), tri, (1, 1, 1)), "capacity obstruction")
    check(triangle_v((2, 2, 2)) == 3 and triangle_v((1, 2, 9)) == 3, "triangle matching formula")
    check([triangle_s(v) for v in range(5)] == [0, 2, 3, 4, 6], "triangle inverse")
    check([blocks(k) for k in range(1, 5)] == [Q(4, 3), Q(4, 3), Q(3, 2), Q(8, 5)], "triangle sums")
    # One coloop. Differentiate the two LPs and the GHV quotient.
    co = tuple(b | 8 for b in tri)
    check(invariants(co, 4)[:3] == (Q(4, 3), Q(4, 3), 1), "triangle and coloop")
    tau = integer_oracle(tri)
    best = {}
    for a in product(range(10), repeat=3):
        v = tau(a)
        check(v == triangle_v(a), "all triangle packings in cube")
        best[v] = max(best.get(v, 0), sigma(a, tri))
    check(all(best[i] == triangle_s(i) for i in range(11)), "triangle envelope")
    for k in range(1, 8):
        check(blocks(k) == max(Q(4, 3), Q(2 * k, k + 1)), "many triangles")


def catalogue():
    counts, capcount, colorcount, flatcount = [], 0, 0, 0
    for n in range(1, 5):
        allbs = list(labeled(n))
        counts.append(len(allbs))
        for bs in allbs:
            rk, edges = ranks(bs, n), blocker(bs, n)
            if rk[-1] == 0:
                check(edges == () and bs == (0,), "zero ideal")
                continue
            nflat = [(1 << n) - 1 - s for s in range(1 << n) if close(s, rk, n) == s]
            check(set(edges) == {s for s in nflat if coheight(s, rk) == 1}, "all hyperplane complements")
            flatcount += len(nflat) - 1
            irr = integer_oracle(edges)
            layers = powers(edges, (2,) * n)
            l, rho, wald, rem = invariants(bs, n)
            check(1 <= l <= rho <= rk[-1], "resurgence height bounds")
            check(wald == packing(bs, (1,) * n)[0], "Waldschmidt base LP")
            cf = coloring(edges, n)
            if cf is not None:
                check(cf > 1 and wald == Q(cf, cf - 1), "Bocci fractional chromatic identity")
                colorcount += 1
            if n <= 2:
                check(invariants(bs, n, det_period(n))[:3] == (l, rho, wald), "universal and local periods")
            if len(bs) == len(list(combinations(range(n), rk[-1]))):
                check(rho == l == Q(rk[-1] * (n + 1 - rk[-1]), n), "uniform closed form")
            for a in product(range(3), repeat=n):
                v = irr(a)
                s = sigma(a, bs)
                h, b = flags(a, rk)
                check(h == s == sigma(b, bs) and lev(b, a) and irr(b) <= v, "coflat compression")
                direct = max(i for i, layer in enumerate(layers) if any(lev(z, a) for z in layer))
                check(v == direct and Q(s, v + 1) <= rho, "ordinary ideal products and upper bound")
                capcount += 1
    check(counts == [2, 5, 16, 68], "labelled matroid counts")
    return counts, capcount, colorcount, flatcount


# Each keyed change rewrites one computational expression in a new file; no changed oracle answers.
CHANGES = [
    ("len(bits(s))", "len(bits(s)) + 1"),
    ("== s", "== t"),
    ("sum(a[i] for i in bits(s))", "sum(a)"),
    ("(s >> i) & 1", "(s >> (i + 1)) & 1"),
    ("^ (1 << j)", "| (1 << i)"),
    ("all(s & b for b in bs)", "any(s & b for b in bs)"),
    ("sub(t, s)", "sub(s, t)"),
    ("max(weight", "min(weight"),
    ("== rk[s]", ">= rk[s]"),
    ("min(dot", "max(dot"),
    ("rk[(len(rk) - 1) ^ s]", "rk[s]"),
    ("v >= h", "v > h"),
    ("h - last", "h"),
    ("x <= y", "x < y"),
    ("a[i] >= 1", "a[i] > 1"),
    ("1 + solve(smaller)", "2 + solve(smaller)"),
    ("obj[-1], primal", "obj[-1] + 1, primal"),
    ("d * v // gcd(d, v)", "max(d, v)"),
    ("factorial(n) + 1", "n + 1"),
    ("sub(h, s)", "sub(s, h)"),
    ("max(Q(k, p)", "min(Q(k, p)"),
    ("min(Q(weight(s), k)", "max(Q(weight(s), k)"),
    ("range(d)", "range(max(1, d - 1))"),
    ("g * k", "g * (k + 1)"),
    ("1 + order(cap)", "2 + order(cap)"),
    ("max(residual, slope)", "slope"),
    ("[0]", "[0] - 1"),
    ("<= v", "< v"),
    ("(x + y + z) // 2", "(x + y + z + 1) // 2"),
    ("4 * v + 2", "4 * v + 1"),
    ("1 + sum(residues)", "2 + sum(residues)"),
    ("max(Q(4, 3), ans)", "ans"),
    ("full ^ l", "l"),
    ("a = (t,)", "a = (t + u,)"),
    ("combinations_with_replacement", "combinations"),
]


def mutate():
    base = Path(__file__).read_text(encoding="ascii")
    orig = base.splitlines(keepends=True)
    with tempfile.TemporaryDirectory() as directory:
        for i, (old, new) in enumerate(CHANGES, 1):
            suffix = "  # m%02d" % i
            matches = [j for j, line in enumerate(orig) if line.rstrip().endswith(suffix)]
            check(len(matches) == 1, "mutation location")
            j = matches[0]
            check(orig[j].count(old) == 1, "mutation unique subexpression")
            src = list(orig)
            src[j] = orig[j].replace(old, new)
            file = Path(directory, "mutant_%02d.py" % i)
            file.write_bytes("".join(src).encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [str(file)]
            run = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=240, check=False)
            ok = run.returncode == 2 and not run.stderr and run.stdout.startswith(b"MATH_FAIL: ")
            check(ok and run.stdout.count(b"\n") == 1, "mutant %02d not killed by a named math check" % i)
            print("M%02d %s" % (i, run.stdout.decode("ascii").strip()))
    print("mutation kills=%d, each fresh process, zero child stderr" % len(CHANGES))


def main():
    if sys.argv[1:] == ["--mutations"]:
        mutate()
    elif not sys.argv[1:]:
        examples()
        exact = fano()
        counts, caps, colors, flatcount = catalogue()
        print("Fano N residues:", *exact)
        print("Fano rho=9/5 rhohat=12/7 Wald=7/3 chi_f=7/4 forbidden five-packs=462")
        print("n=1..4 labelled counts:", *counts)
        print("capacity vectors=%d colorable cases=%d proper flats=%d" % (caps, colors, flatcount))
        print("PASS")
    else:
        return 1
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Failed as exc:
        print("MATH_FAIL:", exc)
        sys.exit(2)
