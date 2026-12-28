"""Independent exact checks. Run with Python 3.9; --audit runs the physical mutants."""
import ast
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Fault(Exception):
    pass


def demand(ok, reason):
    if not ok:
        raise Fault(reason)


def members(mask, n):
    return [i for i in range(n) if mask & (1 << i)]


def cyclic(a, b, n):
    return (a + b) % n


def dihedral(a, b, m):
    x, s = a % m, a // m
    y, t = b % m, b // m
    return (x + (1 - 2 * s) * y) % m + m * (s ^ t)


def bits(images):
    out = 0
    for i in images:
        out |= 1 << i
    return out


def table(n, times):
    el = [members(i, n) for i in range(1 << n)]
    return [[bits(times[i][j] for i in a for j in b) for b in el] for a in el]


def kernel(tab, anchors):
    # Refine by the two ordered multiplication relations, then search bijections
    # within cells, propagating products in both orders. No cardinality coloring.
    N = len(tab)
    xs = range(1, N)
    color = [x if x in anchors else -1 for x in range(N)]
    while True:
        ids = {}
        new = [None]
        for x in xs:
            c = Counter((color[y], color[tab[x][y]], color[tab[y][x]]) for y in xs)
            sig = (color[x], tuple(sorted(c.items())))
            new.append(ids.setdefault(sig, len(ids)))
        if len(set(new[1:])) == len(set(color[1:])):
            color = new
            break
        color = new
    cells = {c: [y for y in xs if color[y] == c] for c in set(color[1:])}

    def visit(f, fi, todo):
        while todo:
            x, y = todo.pop()
            if x in f or y in fi:
                if f.get(x) != y:
                    return
                continue
            if color[x] != color[y]:
                return
            f[x], fi[y] = y, x
            for a, b in f.items():
                for u, v in ((tab[x][a], tab[y][b]), (tab[a][x], tab[b][y])):
                    if u in f:
                        if f[u] != v:
                            return
                    else:
                        todo.append((u, v))
        if len(f) == N - 1:
            yield [0] + [f[i] for i in xs]
            return
        x = min((i for i in xs if i not in f), key=lambda i: len(cells[color[i]]))
        for y in cells[color[x]]:
            if y not in fi:
                yield from visit(f.copy(), fi.copy(), [(x, y)])

    fixed = [(v[0], v[0]) for v in cells.values() if len(v) == 1]
    return list(visit({}, {}, fixed))


def group(name, n, mul):
    times = [[mul(a, b) for b in range(n)] for a in range(n)]
    e = set(range(n))
    demand(all(set(row) == e for row in times), "left cancellation")
    demand(all(set(row) == e for row in zip(*times)), "right cancellation")
    demand(times[0] == list(range(n)) and all(times[a][0] == a for a in e), "identity")
    demand(all(times[times[a][b]][c] == times[a][times[b][c]] for a in e for b in e for c in e), "assoc")
    t = table(n, times)
    subsets = range(1, 1 << n)
    units = {a for a in subsets if any(t[a][b] == t[b][a] == 1 for b in subsets)}
    demand(units == {1 << a for a in e}, "units")
    group_aut = []
    for tail in itertools.permutations(range(1, n)):
        g = (0,) + tail
        if all(g[times[a][b]] == times[g[a]][g[b]] for a in e for b in e):
            group_aut.append([bits(g[i] for i in members(x, n)) for x in range(1 << n)])
    ker = kernel(t, units)
    stab = 0
    for f in ker:
        demand(all(f[t[a][b]] == t[f[a]][f[b]] for a in subsets for b in subsets), "product")
        for g in group_aut:
            phi = [g[z] for z in f]
            st = all((x & 1) == (phi[x] & 1) for x in subsets)
            demand(st == (phi == g), "stabilizer")
            inv = [next(b for b in e if times[b][a] == 0) for a in e]
            demand(all(bool(t[1 << inv[a]][x] & 1) == bool(x & (1 << a)) for a in e for x in subsets),
                   "translated identity")
            stab += int(st)
    if name == "C3":
        def rotate(x):
            return t[2][x] if len(members(x, n)) == 2 else x
        demand([0] + [rotate(i) for i in subsets] in ker, "explicit shift")
        demand(rotate(3) == 6 and rotate(rotate(rotate(3))) == 3, "C3 orbit")
    return len(group_aut) * len(ker), stab


def endpoint(x, n, z):
    return z in x or z >= min(x) + n


def shifted_target(x, off):
    return x - off


def increment(d, a):
    return a + d


def mate(x, a):
    return x - a


def compatible(u, v, a, b, holes):
    return not ({a + y for y in v} | {x + b for x in u}) & holes


def l12():
    count = 0
    for mask in range(1, 128):
        x = {i - 3 for i in members(mask, 7)}
        for sign in (-1, 1):
            s = {sign * a for a in x}
            a = min(s)
            for n in range(1, 9):
                zset = range(-12, 13)
                raw = [any(z - i == 0 or z - i >= n for i in s) for z in zset]
                demand(raw == [endpoint(s, n, z) for z in zset], "equalizer profile")
                eq = all(endpoint(s, n, z) == endpoint(s, n + 1, z) for z in zset)
                demand(eq == (a + n in s), "equalizer membership")
                count += 1
    stages = 0
    for d in range(1, 5):
        for mask in range(1, 1 << d):
            residues = set(members(mask, d))
            for err in range(8):
                holes = {i - 1 for i in members(err, 3) if (i - 1) % d in residues}
                good = lambda n: n % d in residues and n not in holes
                off = next(n for n in range(2 * d + 3) if good(n))
                anchored = lambda n: good(n + off)
                F = {shifted_target(i, off) for i in holes}
                u, v, seen = {0}, {0}, {0}
                for raw in range(-9, 10):
                    if not good(raw):
                        continue
                    x = shifted_target(raw, off)
                    a = d * (1 + max(0, x) // d)
                    for attempt in range(300):
                        b = mate(x, a)
                        if compatible(u, v, a, b, F):
                            break
                        a = increment(d, a)
                    else:
                        raise Fault("diagonal finite obstruction")
                    u.add(a)
                    v.add(b)
                    seen.add(x)
                    rect = {i + j for i in u for j in v}
                    demand(all(i >= 0 and i % d == 0 for i in u) and max(v) == 0, "factor domains")
                    demand(all(anchored(z) for z in rect) and seen <= rect and raw - off in rect, "factor sums")
                    stages += 1
    return count, stages


def in_w(e, t, b):
    return not e(b) and e(b - t)


def sided(b, sign):
    return b * sign >= 0


def square(z):
    return z >= 0 and math.isqrt(z) ** 2 == z


def l3():
    cases = 0
    for sign in (-1, 1):
        for period in range(1, 5):
            # E = signed, scaled nonzero squares. Its selected tail is irregular.
            e = lambda x: sign * x > 0 and x % period == 0 and square(sign * x // period)
            for k in (-4, 0, 6):
                x = lambda a: e(k - a)
                B = lambda b: sided(b, sign) and not e(b)
                for t in range(-15, 16):
                    if not t:
                        continue
                    # Direct witness independent of the W predicate.
                    b = sign * period * 21 ** 2 + t
                    demand(B(b) and x(k + t - b) and in_w(e, t, b), "irregular signed witness")
                    demand(not (x(k - b) and B(b)), "missing sum")
                    cases += 1
                for a in range(-12, 13):
                    demand(x(k - a) == e(a), "singleton fills exactly")
                    for t in range(-12, 13):
                        direct = any(x(k + t - b) for b in range(-1800, 1801) if B(b) or b == a)
                        demand(direct == (t != 0 or x(k - a)), "singleton fill and old sums")
    return cases


def ray(n, r, p, mode, floor):
    return n % p == r and (mode == 2 or (mode == 1 and n >= floor))


def base_point(r, p, i):
    return r - p * i * i


def l4():
    total = 0
    for p in range(1, 5):
        for modes in itertools.product(range(3), repeat=p):
            if 2 not in modes:
                continue
            for shift in (-2, 0, 1):
                floor = [r + p * (r + shift) for r in range(p)]
                Y = {floor[r] for r in range(p) if modes[r] == 1}
                Y.update(base_point(r, p, i) for r in range(p) if modes[r] == 2 for i in range(1, 12))
                X = lambda z: ray(z, z % p, p, modes[z % p], floor[z % p])
                if X(0):
                    Y.add(0)
                demand(all(X(y) for y in Y) and max(Y) <= max([p] + floor), "bounded factor")
                for sign in (-1, 1):
                    for n in range(-60, 61):
                        rep = any(sign * (n - sign * y) >= 0 and (n - sign * y) % p == 0 for y in Y)
                        demand(rep == X(sign * n), "one-sided period")
                total += 1
    return total


def profile(b, p, m, left, right, core):
    if b < -m:
        return b % p in left
    if b > m:
        return b % p in right
    return b in core


def same(mask, p, t):
    return {(i + t) % p for i in mask} == mask


def strip(t, m, r, p):
    return [i for i in range(t + m + 1, -m) if i % p == r]


def near(t, m, p):
    return -t <= 2 * m + 2 * p


def distant(t, m, h):
    return abs(t) > m + abs(h)


def sparse(b, p, r, start):
    v = (r - b) // p - start
    return (r - b) % p == 0 and v >= 4 and square(v)


def witnesses(e, p, m, t):
    # Outside these bounds both entries are in stable tails. Include a full
    # period on each side; this finite test decides whether W_t is empty.
    lo = min(-m, t - m) - p
    hi = max(m, t + m) + p
    return [b for b in range(lo, hi + 1) if in_w(e, t, b)]


def l5():
    seen = Counter()
    for p in (1, 2, 3):
        m = 1
        for i, j, c in itertools.product(range(1 << p), range(1 << p), range(4)):
            L, R = set(members(i, p)), set(members(j, p))
            core = {n for z, n in enumerate((-1, 1)) if c & (1 << z)}
            # A reflection changes the masks' positions AND residue signs.
            if L != R and not R - L:
                L, R = {(-r) % p for r in R}, {(-r) % p for r in L}
                core = {-b for b in core}
                direction = "-"
            else:
                direction = "+"
            e = lambda b: profile(b, p, m, L, R, core)
            stab = lambda t: same(L, p, t) and same(R, p, t)
            T = 2 * m + 3 * p + 2
            shifts = [t for t in range(-T, T + 1) if t]
            # Once the two exceptional windows separate, only the middle strip
            # grows; after a whole period fits, existence is constant by t mod p.
            W = {t: witnesses(e, p, m, t) for t in shifts}
            if not all(W.values()):
                continue
            keep = {0}
            r = None
            holes = [b for b in range(-m, m + 1) if b % p in R and not e(b)]
            if L != R:
                key = "different" + direction
                r = min(R - L)
                for t in shifts:
                    if t < 0 and stab(t) and near(t, m, p):
                        keep.add(W[t][0])
            elif not holes:
                key = "subset"
            elif len(R) == p:
                key = "full"
            else:
                key = "hole"
                h = min(holes)
                keep.add(h)
                r = min(set(range(p)) - R)
                for t in shifts:
                    if stab(t) and not distant(t, m, h):
                        keep.add(W[t][0])
            start = max(abs(b) for b in keep) + m + 5
            erased = lambda b: r is not None and sparse(b, p, r, start)
            B = lambda b: not e(b) and not erased(b)
            demand(all(B(b) for b in keep), "reserved witness")
            if r is not None:
                dels = [r - p * (start + n * n) for n in range(2, 8)]
                demand(all(erased(b) and not e(b) and b < -m for b in dels), "sparse points")
                demand(all(not erased(b + p) and not erased(b - p) for b in dels), "no adjacent deletions")
            for t in shifts + [sgn * (23 * p + q) for sgn in (-1, 1) for q in range(p)]:
                if not stab(t):
                    # Independent witness far in a mismatching tail.
                    far = abs(t) + p * (start + 80)
                    candidates = list(range(far, far + 3 * p)) + list(range(-far - 3 * p, -far))
                    demand(any(B(b) and in_w(e, t, b) for b in candidates), "half progression")
                if key.startswith("different") and stab(t):
                    if t > 0:
                        demand(all(b >= -m for b in witnesses(e, p, m, t)), "protected positive shifts")
                    elif not near(t, m, p):
                        v = strip(t, m, r, p)
                        demand(len(v) >= 2 and v[1] - v[0] == p, "open strip length")
                        demand(all(in_w(e, t, b) for b in v) and any(B(b) for b in v), "strip survives")
                if key == "hole" and stab(t) and distant(t, m, h):
                    demand(B(h) and in_w(e, t, h), "common witness")
                ws = witnesses(e, p, m, t)
                # Include neighbor periods in case the representative was deleted.
                demand(any(B(b) and in_w(e, t, b) for x in ws for b in (x, x - p, x + p)), "covered shift")
            seen[key] += 1
    demand(set(seen) == {"different+", "different-", "subset", "full", "hole"}, "all branches")
    return sorted(seen.items())


def small_monoids():
    counts = []
    for n in range(1, 4):
        tally = 0
        for fill in itertools.product(range(n), repeat=(n - 1) ** 2):
            law = [[(a or b) if a * b == 0 else fill[(a - 1) * (n - 1) + b - 1]
                    for b in range(n)] for a in range(n)]
            triples = itertools.product(range(n), repeat=3)
            if not all(law[law[a][b]][c] == law[a][law[b][c]] for a, b, c in triples):
                continue
            t = table(n, law)
            xs = list(range(1, 1 << n))
            gs = [a for a in range(n) if any(law[a][b] == law[b][a] == 0 for b in range(n))]
            for f in kernel(t, {1}):
                demand(all(f[t[a][b]] == t[f[a]][f[b]] for a in xs for b in xs), "small monoid map")
                ok = all(bool(x & 1) == bool(f[x] & 1) for x in xs)
                trace = all(bits(members(f[x], n)) & bits(gs) == bits(i for a in gs if x & (1 << a)
                            for i in members(f[1 << a], n)) for x in xs)
                demand(ok == trace, "unit traces")
                if len(gs) == 1:
                    for x in xs:
                        demand((t[x][xs[-1]] == xs[-1]) == bool(x & 1), "finite trivial units")
            tally += 1
        counts.append(tally)
    return counts


def main_suite():
    print("endpoint and factorization", l12())
    print("irregular probes", l3())
    print("one-sided models", l4())
    print("tail dossiers", l5())
    print("labelled monoids orders 1,2,3", small_monoids())
    wanted = [(1, 1), (1, 1), (6, 2), (8, 2), (8, 4), (2, 2), (6, 6), (24, 6)]
    for i in range(1, 8):
        ans = group("C" + str(i), i, lambda a, b: cyclic(a, b, i))
        demand(ans == wanted[i - 1], "cyclic order/stabilizer")
        print("C" + str(i), ans)
    v = group("V4", 4, lambda a, b: a ^ b)
    demand(v == wanted[-1], "Klein order/stabilizer")
    print("V4", v)
    for name, m, exp in (("S3", 3, 6), ("D4", 4, 8)):
        ans = group(name, 2 * m, lambda a, b: dihedral(a, b, m))
        demand(ans[1] == exp, "nonabelian stabilizer")
        print(name, ans)


def boundaries():
    # Exercise sharp inequalities separately, without inferring necessity of a sufficient bound.
    demand(not near(-9, 2, 2) and near(-8, 2, 2), "open threshold")
    demand(distant(-7, 3, -3) and not distant(6, 3, -3), "tail threshold")
    demand(strip(-8, 2, 0, 2) == [-4], "open strip endpoints")
    demand(not sparse(-7, 2, 0, 0) and sparse(-8, 2, 0, 0), "sparse residue")
    demand(same({1, 3}, 4, 2) and not same({1, 3}, 4, 1), "period class")
    demand(sided(0, -1), "anchor included")
    demand(in_w(lambda u: u == -2, 5, 3) and not in_w(lambda u: u == 3, 5, 3), "difference direction")
    demand(compatible({0, 2}, {0, -5}, 8, -7, {1}), "admissible crosses")
    demand(not compatible({0, 2}, {0, -5}, 8, -7, {-5}), "negative cross")
    demand(not compatible({0, 2}, {0, -5}, 8, -7, {3}), "positive cross")
    demand(increment(5, 8) == 13 and shifted_target(-2, 7) == -9 and mate(9, 15) == -6, "anchor math")
    demand(ray(-1, 1, 2, 2, 3) and not ray(-1, 1, 2, 1, 3) and not ray(3, 0, 2, 2, 0), "ray types")
    demand(base_point(2, 3, 4) == -46, "square ray")
    demand(not square(-1) and square(0) and not square(8), "integer square")
    demand(endpoint({-3, 0}, 5, 2) and not endpoint({-3, 0}, 5, 1), "endpoint boundary")
    demand(cyclic(3, 4, 5) == 2 and dihedral(4, 1, 4) == 7, "directed operation")
    demand(bits([2, 2, 0]) == 5 and members(5, 4) == [0, 2], "support")
    demand(profile(-2, 3, 1, {1}, set(), set()), "left mask")
    demand(profile(2, 3, 1, set(), {2}, set()), "right mask")
    demand(profile(-1, 3, 1, set(), set(), {-1}), "left endpoint")
    demand(profile(1, 3, 1, set(), set(), {1}), "right endpoint")
    demand(not profile(0, 3, 1, {0}, {0}, set()), "central exception")
    demand(witnesses(lambda x: x == -2, 1, 1, 3) == [1], "finite difference witness")
    demand(members(0, 3) == [], "empty mask")


# The first matching fragment in the mathematical program above, not in these data,
# is edited on exactly one source line. Multiple edits of the same formula probe
# different mathematical errors. Failing a mathematical check is required.
MUTATIONS = [
    ("mask & (1 << i)", "mask & (2 << i)"),
    ("(a + b) % n", "(a - b) % n"),
    ("1 - 2 * s", "1 - s"),
    ("out |= 1 << i", "out ^= 1 << i"),
    ("z >= min(x) + n", "z > min(x) + n"),
    ("return x - off", "return x + off"),
    ("return a + d", "return a - d"),
    ("return x - a", "return x + a"),
    ("{a + y for y in v}", "{a - y for y in v}"),
    ("{x + b for x in u}", "{x - b for x in u}"),
    ("not e(b) and e(b - t)", "not e(b) and e(b + t)"),
    ("not e(b) and e(b - t)", "e(b) and not e(b - t)"),
    ("return b * sign >= 0", "return b * sign > 0"),
    ("math.isqrt(z) ** 2 == z", "math.isqrt(z) == z"),
    ("mode == 2 or", "mode == 0 or"),
    ("n % p == r and", "n % p != r and"),
    ("r - p * i * i", "r - p * i"),
    ("if b < -m:", "if b <= -m:"),
    ("if b > m:", "if b >= m:"),
    ("return b % p in left", "return b % p in right"),
    ("return b % p in right", "return b % p in left"),
    ("return b in core", "return b not in core"),
    ("(i + t) % p for i in mask", "i % p for i in mask"),
    ("t + m + 1, -m", "t + m, -m"),
    ("t + m + 1, -m", "t + m + 1, -m + 1"),
    ("-t <= 2 * m + 2 * p", "-t < 2 * m + 2 * p"),
    ("abs(t) > m + abs(h)", "abs(t) >= m + abs(h)"),
    ("v >= 4 and square(v)", "v >= 9 and square(v)"),
    ("(r - b) % p == 0 and v", "(r - b) % p != 0 and v"),
    ("t[2][x] if len", "t[4][x] if len"),
]


def audit():
    demand(sys.implementation.name == "cpython" and sys.version_info[:2] == (3, 9), "requires CPython 3.9")
    here = pathlib.Path(__file__).resolve()
    data = here.read_bytes()
    source = data.decode("ascii")
    demand(b"\r" not in data and data.endswith(b"\n"), "LF")
    demand(not data.startswith(b"#!") and max(map(len, data.splitlines())) <= 115, "layout")
    demand("bit_" + "count" not in source and "as" + "sert" not in source, "source constraints")
    forbidden = (getattr(ast, "D" + "iv"), getattr(ast, "As" + "sert"))
    demand(all(not isinstance(n, forbidden) and not isinstance(getattr(n, "value", None), float)
               for n in ast.walk(ast.parse(source))), "exact arithmetic")
    cutoff = source.index("MUTATIONS = [")
    front, back = source[:cutoff], source[cutoff:]
    mode_out = []
    for opt in ([], ["-O"]):
        command = [sys.executable, "-B", "-S"] + opt
        def run(path):
            return subprocess.run(command + [str(path)], capture_output=True, timeout=150)
        clean = run(here)
        demand(clean.returncode == 0 and clean.stderr == b"", "clean execution")
        failures = []
        with tempfile.TemporaryDirectory() as td:
            for i, (before, after) in enumerate(MUTATIONS, 1):
                demand(front.count(before) == 1, "ambiguous mutant %d" % i)
                edited = front.replace(before, after, 1) + back
                delta = sum(x != y for x, y in zip(edited.splitlines(), source.splitlines()))
                demand(delta == 1 and len(edited.splitlines()) == len(source.splitlines()), "physical edit")
                path = pathlib.Path(td).joinpath("altered_%02d.py" % i)
                path.write_bytes(edited.encode("ascii"))
                res = run(path)
                demand(res.returncode == 17 and b"REFUTED " in res.stdout and not res.stderr, "survivor %d" % i)
                failures.append(res.stdout)
        mode_out.append((clean.stdout, failures))
    demand(mode_out[0] == mode_out[1], "mode drift")
    sys.stdout.buffer.write(mode_out[0][0])
    sys.stdout.buffer.flush()
    print("physical single-line mutants killed in both modes:", len(MUTATIONS))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--audit"]:
            audit()
        elif sys.argv[1:]:
            raise Fault("unknown option")
        else:
            boundaries()
            main_suite()
    except Fault as exc:
        print("REFUTED", exc)
        sys.exit(17)
