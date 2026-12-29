"""Exact finite checks for the bottom-row ASEP formula, in the CMW convention."""
import itertools
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from math import prod
from pathlib import Path


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def check(test, name):
    if not test:
        raise Mismatch(name)


def beta(comp):
    sites = [i for i, h in enumerate(comp) if h > 0]
    groups = [tuple(i for i in sites if comp[i] == h) for h in sorted(set(comp), reverse=True) if h]
    return sorted(sum(x, ()) for x in itertools.product(*(itertools.permutations(g) for g in groups)))


def triples(a, b, c):
    return not (a <= b < c or c < a <= b or b < c < a)


def top_sorted(heights, tops):
    return not any(a == b and u >= v for a, b, u, v in zip(heights, heights[1:], tops, tops[1:]))


def tabterms(comp):
    # Bottom-up row enumeration; no matching procedure is used here.
    n = len(comp)
    heights = sorted((v for v in comp if v), reverse=True)
    bottom = beta(comp)
    levels = [sum(h >= r for h in heights) for r in range(1, 1 + max(heights))]
    other = [tuple(itertools.permutations(range(n), k)) for k in levels[1:]]
    for rows in itertools.product(bottom, *other):
        tops = [rows[h - 1][j] for j, h in enumerate(heights)]
        if not top_sorted(heights, tops):
            continue
        if any(a in lo[j + 1:] for lo, hi in zip(rows, rows[1:]) for j, a in enumerate(hi)):
            continue
        mon = tuple(sum(x in row for row in rows) for x in range(n))
        maj, coin, den = 0, 0, []
        for r, (lo, hi) in enumerate(zip(rows, rows[1:]), 2):
            for j, a in enumerate(hi):
                b = lo[j]
                exp = heights[j] - r + 1
                maj += exp * (a > b)
                coin += sum(triples(a, b, c) for c in lo[j + 1:])
                if a != b:
                    den.append((exp, len(lo) - j))
        yield mon, maj, coin, tuple(sorted(den))


def arcs(n, a, b, c):
    return 0 < (c - a) % n < (b - a) % n


def cmw_layer(n, r, upper, free, desired):
    # Independent site-based expansion. Preassign vertical owners of the current class.
    labels = sorted(set(upper.values()), reverse=True)

    def classes(k, unused, current, maj, skips, den):
        if k == len(labels):
            out = dict(current)
            out.update((s, r - 1) for s in unused)
            if desired is None or out == desired:
                yield out, maj, skips, den
            return
        label = labels[k]
        origins = sorted((s for s in upper if upper[s] == label), reverse=True)
        vertical = set(origins).intersection(unused)
        if desired is not None and any(desired[s] != label for s in vertical):
            return
        cur = dict(current)
        cur.update((s, label) for s in vertical)
        todo = [s for s in origins if s not in vertical]

        def assign(i, avail, state, m, c, d):
            if i == len(todo):
                yield from classes(k + 1, avail, state, m, c, d)
                return
            a = todo[i]
            power = label - r + 1
            for b in sorted(avail):
                if desired is not None and desired[b] != label:
                    continue
                s = sum(arcs(n, a, b, v) for v in avail)
                nex = dict(state)
                nex[b] = label
                newm = m + power * (b < a)
                yield from assign(i + 1, avail - {b}, nex, newm, c + s, d + ((power, len(avail)),))

        yield from assign(0, unused - vertical, cur, maj, skips, den)

    yield from classes(0, set(free), {}, 0, 0, ())


def cmwterms(comp):
    n = len(comp)
    L = max(comp)
    bottom = tuple(i for i, v in enumerate(comp) if v)
    want = {i: v for i, v in enumerate(comp) if v}
    widths = [sum(v >= r for v in comp) for r in range(2, L + 1)]
    for higher in itertools.product(*(itertools.combinations(range(n), k) for k in widths)):
        rows = (bottom,) + higher
        mon = tuple(sum(i in row for row in rows) for i in range(n))
        state = [({i: L for i in rows[-1]}, 0, 0, ())]
        for r in range(L, 1, -1):
            nxt = []
            for up, m, c, d in state:
                for out, m1, c1, d1 in cmw_layer(n, r, up, rows[r - 2], want if r == 2 else None):
                    nxt.append((out, m + m1, c + c1, d + d1))
            state = nxt
        for out, m, c, d in state:
            if out == want:
                yield mon, m, c, tuple(sorted(d))


def add(poly, key, val):
    v = poly.get(key, 0) + val
    if v:
        poly[key] = v
    else:
        poly.pop(key, None)


def cleared(terms, allf):
    # Monomials are indexed by (x-exponent tuple, q-degree, t-degree).
    # Every raw denominator divides the common product, with multiplicities.
    @lru_cache(None)
    def base(d):
        rem = list(allf)
        for fact in d:
            rem.remove(fact)
        factors = rem + [(0, 1)] * len(d)
        p = {(0, 0): 1}
        for i, j in factors:
            new = dict(p)
            for (a, b), c in p.items():
                add(new, (a + i, b + j), -c)
            p = new
        return p
    ans = {}
    for (e, m, s, d), mult in terms.items():
        for (i, j), c in base(d).items():
            add(ans, (e, m + i, s + j), c * mult)
    return ans


def actual(terms, values, q, t):
    total = Fraction(0)
    for (e, m, c, d), mult in terms.items():
        x = prod(u ** v for u, v in zip(values, e))
        denom = prod(1 - q ** a * t ** b for a, b in d)
        total += mult * x * q ** m * t ** c * Fraction((1 - t) ** len(d), denom)
    return total


def pair(e, i, a, b):
    return e[:i] + (a, b) + e[i + 2:]


def hecke(poly, i):
    ans = {}
    for (e, q, t), c in poly.items():
        a, b = e[i:i + 2]
        add(ans, (e, q, t + 1), c)
        sign = (a > b) - (a < b)
        for k in range(abs(a - b)):
            u, v = max(a, b) - 1 - k, min(a, b) + k
            add(ans, (pair(e, i, u + 1, v), q, t + 1), -sign * c)
            add(ans, (pair(e, i, u, v + 1), q, t), sign * c)
    return ans


def rot(comp):
    return comp[-1:] + comp[:-1]


def shape(lam, single=None):
    orbit = [single] if single else sorted(set(itertools.permutations(lam)))
    tt = {a: Counter(tabterms(a)) for a in orbit}
    seed = Counter(cmwterms(lam))
    rng = Counter()
    for terms in [seed] + list(tt.values()):
        for e, m, s, d in terms:
            rng |= Counter(d)
    common = tuple(sorted(rng.elements()))
    g = {a: cleared(terms, common) for a, terms in tt.items()}
    f = {lam: cleared(seed, common)}

    def via_hecke(a):
        if a not in f:
            i = next(j for j in range(len(a) - 1) if a[j] < a[j + 1])
            parent = pair(a, i, a[i + 1], a[i])
            f[a] = hecke(via_hecke(parent), i)
        return f[a]

    checks = 0
    for a in orbit:
        check(via_hecke(a) == g[a], "CMW seed / Hecke vs sorted tableaux")
        x = tuple(range(2, 2 + len(a)))
        q, t = Fraction(2, 7), Fraction(3, 5)
        w = actual(Counter(cmwterms(a)), x, q, t)
        check(w == actual(tt[a], x, q, t), "direct CMW vs tableau Fraction")
        numerator = sum(v * q ** j * t ** k * prod(u ** i for u, i in zip(x, e))
                        for (e, j, k), v in g[a].items())
        denominator = prod(1 - q ** j * t ** k for j, k in common)
        check(numerator == w * denominator, "integer-polynomial clearing vs Fraction")
        if single:
            continue
        for i in range(len(a) - 1):
            if a[i] < a[i + 1]:
                continue
            other = g[pair(a, i, a[i + 1], a[i])]
            if a[i] == a[i + 1]:
                other = {(e, q, t + 1): c for (e, q, t), c in other.items()}
            check(hecke(g[a], i) == other, "exchange or equal-species")
            checks += 1
        left = {(e, q + a[-1], t): c for (e, q, t), c in g[a].items()}
        right = {(e[1:] + e[:1], q + e[0], t): c for (e, q, t), c in g[rot(a)].items()}
        check(left == right, "cyclic")
        checks += 1
    return len(orbit), sum(sum(c.values()) for c in tt.values()), checks, sum(map(len, g.values()))


def kernel(n, free, a, z, t):
    if a in free:
        return {a: Fraction(1)}
    vals = {}
    for b in free:
        num = (1 - t) * t ** sum(arcs(n, a, b, s) for s in free)
        num *= z ** int(b < a)
        vals[b] = Fraction(num, 1 - z * t ** len(free))
    return vals


def two(n, free, a, b, z, t):
    result = defaultdict(Fraction)
    for c, x in kernel(n, free, a, z, t).items():
        for d, y in kernel(n, free - {c}, b, z, t).items():
            result[tuple(sorted((c, d)))] += x * y
    return result


def jack_chain():
    # A complete 3-site prefix tree: the first two cells form the bottom row.
    x, kap = (2, 3, 5), Fraction(3, 2)
    root = ()
    masses = {root: Fraction(1)}
    flux = defaultdict(Fraction)
    leaves = defaultdict(Fraction)
    edges = 0
    for ell in range(3):
        for p in list(masses):
            if len(p) != ell:
                continue
            for a in range(3):
                if ell == 1 and a == p[0] or ell == 2 and a == p[1]:
                    continue
                edge = x[a]
                skip = 0
                if ell == 2:
                    skip = int(triples(a, p[0], p[1]))
                    if a != p[0]:
                        edge = Fraction(edge, kap + 2)
                v = p + (a,)
                down = Fraction(1, 1 + skip)
                up = down * edge
                masses[v] = masses[p] * edge
                flux[p] += masses[v] * down - masses[p] * up
                flux[v] += masses[p] * up - masses[v] * down
                edges += 1
                if len(v) == 3:
                    key = tuple(2 * (i == p[0]) + (i == p[1]) for i in range(3))
                    leaves[key] += masses[v]
    check(all(v == 0 for v in flux.values()), "Jack prefix stationarity")
    for comp, mass in leaves.items():
        ref = Fraction(0)
        for e, m, c, d in tabterms(comp):
            ref += Fraction(prod(u ** i for u, i in zip(x, e)), prod(kap * j + k for j, k in d))
        check(mass == ref, "Jack bottom component")
    check(len(leaves) == 6 and edges == 21, "Jack tree")
    proposal = defaultdict(Fraction)
    for left, right, top in itertools.product(range(3), repeat=3):
        if left == right or top == right:
            continue
        code = tuple(2 * (i == left) + (i == right) for i in range(3))
        keep = Fraction(1) if top == left else Fraction(1, kap + 2)
        proposal[code] += Fraction(x[left] * x[right] * x[top], sum(x) ** 3) * keep
    fluxes = 0
    for a in leaves:
        check(proposal[a] * sum(x) ** 3 == leaves[a], "ring acceptance")
        for i in range(3):
            b = list(a)
            j = (i + 1) % 3
            b[i], b[j] = b[j], b[i]
            b = tuple(b)
            check(leaves[a] * proposal[b] == leaves[b] * proposal[a], "Jack ring bond flux")
            fluxes += 1
    print("Jack prefix edges / stationary composition masses / bond fluxes:", edges, len(leaves), fluxes)


def tests(local_only=False):
    check(top_sorted((2, 2), (0, 1)) and not top_sorted((2, 2), (1, 0)), "top representative")
    ex = (0, 2, 3, 1, 0, 2, 1)
    exwords = [(3, 2, 6, 4, 7), (3, 6, 2, 4, 7), (3, 2, 6, 7, 4), (3, 6, 2, 7, 4)]
    check(beta(ex) == sorted(tuple(v - 1 for v in b) for b in exwords), "Example 5.7")
    t, z = Fraction(2, 5), Fraction(3, 7)
    check(kernel(4, {0, 2}, 2, z, t) == {2: 1}, "forced")
    check(kernel(4, {0, 2}, 1, z, t)[0] == Fraction(18, 163), "wrapped skip")
    check(kernel(4, {0, 2}, 1, z, t)[2] == Fraction(105, 163), "nonwrapped")
    checks = 0
    for n in range(3, 7):
        for k in range(2, n + 1):
            for f in itertools.combinations(range(n), k):
                for a, b in itertools.combinations(range(n), 2):
                    free = set(f)
                    check(two(n, free, a, b, z, t) == two(n, free, b, a, z, t), "two-origin fiber")
                    checks += 1
    print("two-origin exact Fraction fibers:", checks)
    shapes = ((2, 1, 0), (2, 1, 1), (2, 2, 0), (3, 1, 0), (3, 2, 1),
              (2, 1, 1, 0), (2, 2, 1, 0), (3, 1, 1, 0), (3, 3, 1, 0))
    for lam in shapes:
        print("shape", lam, "compositions, tableaux, qKZ checks, cleared terms:", shape(lam))
    if not local_only:
        print("Example 5.7 complete symbolic component:", shape(tuple(sorted(ex, reverse=True)), ex))
    jack_chain()


# Every substitution below modifies exactly one line of the mathematical implementation.
CHANGES = [
    ("if h > 0]", "if h > 1]"),
    ("for g in groups", "for g in groups[::-1]"),
    ("a <= b < c or", "a < b < c or"),
    ("c < a <= b or", "c < a < b or"),
    ("or b < c < a)", "or c < b < a)"),
    ("a == b and u >= v", "a == b and u <= v"),
    ("if any(a in lo[j + 1:]", "if any(a in lo[j:]"),
    ("sum(x in row for row in rows)", "sum(x in row for row in rows[1:])"),
    ("exp = heights[j] - r + 1", "exp = heights[j] - r + 2"),
    ("maj += exp * (a > b)", "maj += exp * (a < b)"),
    ("triples(a, b, c) for c in lo[j + 1:]", "triples(a, c, b) for c in lo[j + 1:]"),
    ("if a != b:", "if a == b:"),
    ("den.append((exp, len(lo) - j))", "den.append((exp, len(lo) - j + 1))"),
    ("0 < (c - a) % n < (b - a) % n", "0 < (c - a) % n <= (b - a) % n"),
    ("labels = sorted(set(upper.values()), reverse=True)", "labels = sorted(set(upper.values()))"),
    ("out.update((s, r - 1)", "out.update((s, r)"),
    ("set(origins).intersection(unused)", "set()"),
    ("power = label - r + 1", "power = label - r + 2"),
    ("s = sum(arcs(n, a, b, v) for v in avail)", "s = sum(arcs(n, b, a, v) for v in avail)"),
    ("newm = m + power * (b < a)", "newm = m + power * (b > a)"),
    ("d + ((power, len(avail)),)", "d + ((power, len(avail) + 1),)"),
    ("factors = rem + [(0, 1)] * len(d)", "factors = rem + [(1, 0)] * len(d)"),
    ("(a + i, b + j), -c)", "(a + i, b + j), c)"),
    ("(e, m + i, s + j), c * mult", "(e, m + i, s + j), c"),
    ("add(ans, (e, q, t + 1), c)", "add(ans, (e, q, t), c)"),
    ("sign = (a > b) - (a < b)", "sign = (a < b) - (a > b)"),
    ("max(a, b) - 1 - k, min(a, b) + k", "max(a, b) - k, min(a, b) + k"),
    ("q, t + 1), -sign * c)", "q, t + 1), sign * c)"),
    ("v + 1), q, t), sign * c)", "v + 1), q, t), -sign * c)"),
    ("q + a[-1], t): c", "q + a[0], t): c"),
    ("q + e[0], t): c", "q + e[-1], t): c"),
    ("return {a: Fraction(1)}", "return {a: Fraction(2)}"),
    ("num = (1 - t) * t **", "num = (1 + t) * t **"),
    ("num *= z ** int(b < a)", "num *= z ** int(a < b)"),
    ("1 - z * t ** len(free))", "1 - z * t ** (1 + len(free)))"),
]


def modes():
    opt = sys.flags.optimize
    return int(sys.dont_write_bytecode), int(sys.flags.no_site), opt


def mutant_run():
    raw = Path(__file__).read_bytes()
    data = raw.decode("ascii")
    prefix, rest = data.split("\nCHANGES = ", 1)
    flags = ["-B"] * int(sys.dont_write_bytecode) + ["-S"] * int(sys.flags.no_site)
    flags += ["-O"] * sys.flags.optimize
    with tempfile.TemporaryDirectory() as td:
        for idx, (old, new) in enumerate(CHANGES, 1):
            check(prefix.count(old) == 1, "mutation target " + str(idx))
            patched = prefix.replace(old, new)
            check(sum(a != b for a, b in zip(prefix.splitlines(), patched.splitlines())) == 1, "one line")
            file = Path(td, "m%02d.py" % idx)
            file.write_bytes((patched + "\nCHANGES = " + rest).encode("ascii"))
            args = [sys.executable] + flags + [str(file), "--child"]
            child = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            signal = ("KILLED %s %s %s " % modes()).encode("ascii")
            check(child.returncode == 37 and signal in child.stdout and not child.stderr, "survivor " + str(idx))
    print("single-line mathematical mutants killed in mode-matched subprocesses:", len(CHANGES))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutate"]:
            tests()
            mutant_run()
        elif sys.argv[1:] in ([], ["--child"]):
            tests()
        else:
            raise SystemExit("Usage: python verify_coquinv_asep.py [--mutate]")
    except Mismatch as exc:
        if sys.argv[1:] == ["--child"]:
            print("KILLED %s %s %s" % modes(), exc)
            raise SystemExit(37)
        raise
