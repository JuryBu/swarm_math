"""Exact finite certificates for the genus-one degeneracy question. Offline, standard library only."""
import ast
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile


class Failure(Exception):
    pass


def need(test, message):
    if not test:
        raise Failure(message)


def size(x):
    return bin(x).count("1")


def full(n):
    return (1 << n) - 1


def rep(a, m):
    return min(a, m ^ a)


def deg(d, a, m):
    return (d >> rep(a, m)) & 1


def parts(m):
    for a in range(m + 1):
        rem = m ^ a
        b = rem
        while True:
            c = rem ^ b
            if a <= b <= c:
                yield a, b, c
            if not b:
                break
            b = (b - 1) & rem


def defects(r):
    return ((1, 2), (1,), (), (0,))[r]


def orig(n, d, g):
    """Test f=-g DIRECTLY against all of (8.46)-(8.49), including repeated empty parts."""
    m = full(n)
    if len(g) != m + 1 or g[0] != 0:
        return False
    for a in range(m + 1):
        e = g[m] - g[a] - g[m ^ a]
        if e != 1 - deg(d, a, m):
            return False
    for a, b, c in parts(m):
        r = deg(d, a, m) + deg(d, b, m) + deg(d, c, m)
        v = g[m] - g[a] - g[b] - g[c]
        if v not in defects(r):
            return False
    return True


def all_systems(n):
    """Membership bits for proper complement pairs. A genuine partition forbids exactly two true."""
    m = full(n)
    rset = {tuple(sorted(rep(t, m) for t in tri)) for tri in parts(m) if tri[0] > 0}
    adj = {1 << i: [] for i in range(1, m // 2 + 1)}
    for tri in sorted(rset):
        a, b, c = [1 << i for i in tri]
        for t, j, k in ((a, b, c), (b, a, c), (c, a, b)):
            adj[t].append((j, k))
    domain = (1 << (m // 2 + 1)) - 1

    def rec(yes, no, work):
        while work:
            t, v = work.pop()
            if t & (yes | no):
                if bool(t & yes) != v:
                    return
                continue
            if v:
                yes |= t
            else:
                no |= t
            for j, k in adj[t]:
                if v:
                    if j & yes:
                        work.append((k, True))
                    elif k & yes:
                        work.append((j, True))
                    elif j & no:
                        work.append((k, False))
                    elif k & no:
                        work.append((j, False))
                elif j & yes:
                    work.append((k, False))
                elif k & yes:
                    work.append((j, False))
        left = domain ^ (yes | no)
        if not left:
            yield yes
            return
        t = left & -left
        yield from rec(yes, no, [(t, False)])
        yield from rec(yes, no, [(t, True)])

    return set(rec(1, 0, []))


def renamed(a, p):
    return sum(1 << j for i, j in enumerate(p) if a & (1 << i))


def orbit_tables(n):
    m = full(n)
    return [[1 << rep(renamed(a, p), m) for a in range(m // 2 + 1)]
            for p in itertools.permutations(range(n))]


def orbit(d, m, tables):
    support = [a for a in range(m // 2 + 1) if d & (1 << a)]
    return {sum(p[a] for a in support) for p in tables}


def orbits(n):
    m = full(n)
    unseen = all_systems(n)
    tables = orbit_tables(n)
    while unseen:
        d = min(unseen)
        images = orbit(d, m, tables)
        need(images <= unseen, "incomplete orbit")
        yield d, len(images)
        unseen -= images


def bounds(da, db, dz):
    hi = int(not (da or db))
    return hi * dz, hi


def rows(n, d):
    m = full(n)
    ds = [deg(d, a, m) for a in range(m + 1)]
    for a in range(1, m):
        for b in range(a + 1, m):
            if not (a & b):
                c = a | b
                lo, hi = bounds(ds[a], ds[b], ds[c])
                yield a, b, c, lo, hi


def parity_conflict(n, d):
    pivots = {}
    for a, b, c, lo, hi in rows(n, d):
        if lo != hi:
            continue
        vec = (1 << a) ^ (1 << b) ^ (1 << c) ^ lo
        while vec > 1:
            k = vec.bit_length()
            if k not in pivots:
                pivots[k] = vec
                break
            vec ^= pivots[k]
        if vec == 1:
            return True
    return False


def at_six(n, omit=False):
    """Zero-sum pattern, with optional deletion of the two opposite transversals."""
    m = full(n)
    labels = (1, 1, 2, 2, 3, 3)
    vals = []
    for a in range(m + 1):
        s = 0
        for i, v in enumerate(labels):
            if (a >> i) & 1:
                s ^= v
        keep = s == 0 and (not omit or (a & 63) not in (21, 42))
        vals.append(keep)
    need(all(vals[a] == vals[m ^ a] for a in range(m + 1)), "not self-complementary")
    need(all(sum(vals[t] for t in tri) != 2 for tri in parts(m)), "not Dynkin")
    return sum(1 << a for a in range(m // 2 + 1) if vals[a])


def cube_check(omit):
    d = at_six(6, omit)
    blocks = (3, 12, 48)
    tr = {a for a in range(64) if size(a) == 3 and deg(d, a, 63)}
    need(len(tr) == 8 - 2 * omit, "transversals")
    todo = [min(tr)]
    seen = set(todo)
    while todo:
        a = todo.pop()
        for b in tr - seen:
            if size(a & b) == 2:
                meet = a & b
                need(not deg(d, meet, 63), "mixed pair")
                need(bounds(0, 0, deg(d, a, 63)) == (1, 1), "transversal defect")
                seen.add(b)
                todo.append(b)
    need(seen == tr and (63 ^ min(tr)) in tr, "transversal complement not connected")
    need(all(bounds(0, 0, deg(d, p, 63)) == (1, 1) for p in blocks), "pair defect")
    need(all(deg(d, p, 63) for p in (blocks[0] | blocks[1], 63)), "block sums")
    need(sum(1 for p in blocks) % 2 == 1, "odd block count")
    return d


def small_functions(n, d):
    m = full(n)
    halves = sorted({min((a, m ^ a), key=lambda x: (size(x), x)) for a in range(1, m)})
    eqs = sorted(rows(n, d), key=lambda t: t[4] - t[3])
    for total in range(n):
        options = []
        for a in halves:
            e = 1 - deg(d, a, m)
            low = max(0, total - e - size(m ^ a) + 1)
            high = min(size(a) - 1, total - e)
            options.append(range(low, high + 1))
        for xs in itertools.product(*options):
            g = [0] * (m + 1)
            g[m] = total
            for a, x in zip(halves, xs):
                g[a] = x
                g[m ^ a] = total - (1 - deg(d, a, m)) - x
            if all(l <= g[c] - g[a] - g[b] <= h for a, b, c, l, h in eqs):
                need(orig(n, d, g), "difference and tripartition checks disagree")
                yield tuple(g)


def classical(n, q):
    m = full(n)
    for ww in itertools.combinations_with_replacement(range(q), n):
        if sum(ww) % q:
            continue
        for w in set(itertools.permutations(ww)):
            s = [0] * (m + 1)
            for a in range(1, m + 1):
                bit = a & -a
                s[a] = s[a ^ bit] + w[bit.bit_length() - 1]
            yield tuple(v // q for v in s)


def example():
    m = full(6)
    g = tuple(-(2 if size(a) > 3 or a == 7 else int(bool(a))) for a in range(m + 1))
    d = sum(1 << a for a in range(32) if a == 0 or (size(a) == 3 or size(63 ^ a) == 3) and a != 7)
    need(orig(6, d, g), "example 8.35")
    proper = {a for a in range(1, 63) if deg(d, a, 63)}
    need(len(proper) == 18 and 7 not in proper and 56 not in proper, "broken triple complement")
    for u, v in itertools.combinations((1, 2, 4, 8, 16, 32), 2):
        need(any(not (p & (u | v)) and size(p) == 2 and p | u in proper and p | v in proper
                 for p in range(64)), "classical residues not forced equal")


# Exact positive witnesses in the order of ordinary subset bitmasks; g=-f has singleton values zero.
CERT = {
    0x1: "0000000000000000000000000000000000000000000000000000000000000001",
    0x3: "0000000000000000000000000000000000000000000000000000000000000011",
    0x9: "0001000100010001000101110111011100010001000101110111011101111112",
    0xf: "0000000000000000000000000000000000000000000000000000000000001111",
    0x29: "0001010100010101000101110101011100010101000101110101011101111112",
    0x69: "0001011100010111000101110001011100010111000101110001011101111112",
    0x81: "0000000100000001000001110111111100000001000111110111111111111112",
    0x99: "0001000100010001000100010111011100010001011101110111011111121112",
    0xff: "0000000000000000000000000000000000000000000000000000000011111111",
    0x229: "0001010101010101000101010101011100010101010101110101011101111112",
    0x281: "0000000101010101000001010111111100000001010111110101011111111112",
    0x681: "0000000101110111000000010111111100000001011111110001011111111112",
    0x881: "0000000100010001000001110111111100000001000111110111111111111112",
    0xaa5: "0000010101011111000001010101111100000101010111110000111111111212",
    0x1681: "0000000101111111000000010111111100000001011111110001011111111112",
    0x1881: "0000000100011111000001110111111100000001000111110001111111111112",
    0x2881: "0000000100010101000001110111111100000001000111110111111111111112",
    0x3cc3: "0000001100111111000000110011111100000011001111110011111111111122",
    0x6881: "0000000100010111000001110111111100000001000111110111111111111112",
    0x8241: "0000001101111112011111121122222200000011011111121111112212222223",
    0x8661: "0000011101111112011111121112222200000111011111121111122212222223",
    0x9669: "0001011101111112011111121112122200010111011111121112122212222223",
    0x9999: "0001000100010001011101110111011100010001000100011112111211121112",
    0xffff: "0000000000000000000000000000000000000000000000001111111111111111",
    0x20229: "0001010101010101010101010101011100010101010101110101011101111112",
    0x20881: "0000000100010001010101110111111100000001000101110111111111111112",
    0x22881: "0000000100010101010101110111111100000001000101110111111111111112",
    0x60881: "0000000100010001011101110111111100000001000101110111111111111112",
    0x82081: "0000000100000101000101110111111100000001000111110111111111111112",
    0x82481: "0000000100110111000100110111111100000001001111110011011111111112",
    0x82881: "0000000100010101000101110111111100000001000111110111111111111112",
    0x86881: "0000000100010111000101110111111100000001000111110111111111111112",
    0x88241: "0001011101010112011212121112122200010111010111121112122212121223",
    0x88661: "0001011101110112011211121112122200010111011111121112122212221223",
    0xa0aa5: "0000010101010101010101010101111100000101010111110101111111111212",
    0x186081: "0000000100000111000111110111111100000001000111110111111111111112",
    0x282801: "0000000000010101000101110111111100000001001111110111111111111112",
    0x282841: "0000001100010111000101110011111100000011001111110011111101111112",
    0x282881: "0000000100010101000101110111111100000001001111110111111111111112",
    0x284881: "0000000100010011000101110111111100000001001111110111111111111112",
    0x286881: "0000000100010111000101110111111100000001001111110111111111111112",
    0x288241: "0001011101010112011212121112122200010111011111121112122212121223",
    0x686801: "0000000000010111000101110111111100000001011111110111111111111112",
    0x686881: "0000000100010111000101110111111100000001011111110111111111111112",
    0xaaaa55: "0000000001010101010101011111111100000000111111111111111112121212",
    0x1168001: "0000000000000001011111111111111100000001000101111111111111111112",
    0x1186001: "0000000000000111000111111111111100000001000111110111111111111112",
    0x1286801: "0000000000010111000101111111111100000001001111110111111111111112",
    0x1686801: "0000000000010111000101111111111100000001011111110111111111111112",
    0x2406881: "0000000100010111000001110111111100000011010111110111111111111112",
    0x2409429: "0001011100111112001111220111112200111122011111221112122211222223",
    0x2486881: "0000000100010111000101110111111100000011010111110111111111111112",
    0x2686881: "0000000100010111000101110111111100000011011111110111111111111112",
    0x33cc003: "0000000000000011001111111111111100000011001111111111111111111122",
    0x6686881: "0000000100010111000101110111111100000111011111110111111111111112",
    0x8868661: "0001011101110112011101120112111201111112111212221112122212221223",
    0xff0f00f: "0000000000001111000011111111111100001111111111111111111111112222",
    0x16686881: "0000000100010111000101110111111100010111011111110111111111111112",
    0x18868661: "0000011101111112011111121112222200011111111112221111122212222223",
    0x69969669: "0001011101111112011111121112122201111112111212221112122212222223",
    0xffffffff: "0000000000000000000000000000000000000000000000000000000000000000",
}


def independent(rows_in):
    piv = []
    basis = []
    for v in rows_in:
        x = v[:]
        for j, y in piv:
            b, c = x[j], y[j]
            x = [c * u - b * z for u, z in zip(x, y)]
            h = math.gcd(*x)
            if h:
                x = [u // h for u in x]
        if any(x):
            j = next(i for i, a in enumerate(x) if a)
            piv.append((j, x))
            basis.append(v)
    return basis


def determinant(rows_in):
    if not rows_in:
        return 1
    return sum((-1) ** j * a * determinant([v[:j] + v[j + 1:] for v in rows_in[1:]])
               for j, a in enumerate(rows_in[0]) if a)


def torus_class(n, d):
    m = full(n)
    vec = [tuple((a >> i) & 1 for i in range(n)) for a in range(m + 1)]
    pos = [vec[a] for a in range(1, m + 1) if deg(d, a, m)]
    basis = independent(pos)
    r = len(basis)
    minors = [(abs(determinant([[v[j] for j in idx] for v in basis])), idx)
              for idx in itertools.combinations(range(n), r)]
    den, idx = min(z for z in minors if z[0])
    fixed = [vec[a] for a in range(1, m) if not deg(d, a, m) and len(independent(basis + [vec[a]])) == r]
    eq = [tuple(v[j] for j in idx) for v in pos]
    ne = [tuple(v[j] for j in idx) for v in fixed]
    # In this section a torus representative has zero free coordinates and pivot coordinates in (1/den)Z.
    for u in itertools.product(range(den), repeat=r):
        def residue(v):
            return sum(x * y for x, y in zip(u, v)) % den
        if not any(map(residue, eq)) and all(map(residue, ne)):
            return True
    return False


def torus_checks():
    rr = dict(orbits(6))
    cl = {d for d in rr if torus_class(6, d)}
    need(cl <= set(CERT), "classical failed original axioms")
    need(len(cl) == 47 and sum(rr[d] for d in cl) == 2321, "torus census")
    need(0x1 in cl and 0x6609009 not in cl, "torus controls")


def small_checks():
    expected = [(1, 1, 1, 1), (2, 2, 2, 2), (5, 3, 6, 3), (19, 7, 44, 5), (137, 13, 1100, 9)]
    for n, (systems, groups, functions, qmax) in enumerate(expected, 1):
        rr = list(orbits(n))
        need((sum(i for _, i in rr), len(rr)) == (systems, groups), "small system counts")
        wanted = set()
        tot = 0
        for d, k in rr:
            gg = set(small_functions(n, d))
            need(bool(gg), "empty small fiber")
            tot += len(gg) * k
            wanted.update(gg)
        need(tot == functions, "normalized function count")
        for q in range(1, qmax + 1):
            wanted.difference_update(classical(n, q))
        need(not wanted, "missing classical witness")


def six_checks():
    m = full(6)
    tables = orbit_tables(6)
    bad = [min(orbit(cube_check(x), m, tables)) for x in (False, True)]
    need(bad == [0x6609009, 0x2488421], "wrong forbidden types")
    rr = dict(orbits(6))
    need((sum(rr.values()), len(rr)) == (3708, 63), "size-six census")
    need(set(rr) == set(CERT) | set(bad) and not set(CERT) & set(bad), "coverage")
    for d, s in CERT.items():
        g = tuple(map(int, s))
        need(orig(6, d, g), "positive witness " + hex(d))
        need(not parity_conflict(6, d), "false negative parity test")
    for d in bad:
        need(parity_conflict(6, d), "missing parity contradiction")
    need([rr[d] for d in bad] == [15, 60], "bad orbit sizes")
    for n in (7, 8, 9, 10):
        for omit in (False, True):
            d = at_six(n, omit)
            need(parity_conflict(n, d), "higher parity obstruction")


def math_checks():
    need(all(full(n) == sum(1 << j for j in range(n)) for n in range(1, 11)), "ground set")
    need(tuple(defects(i) for i in range(4)) == ((1, 2), (1,), (), (0,)), "source defects")
    need([len(list(parts(full(n)))) for n in range(1, 7)] == [1, 2, 5, 14, 41, 122], "partition counts")
    need([bounds(*x) for x in [(1, 0, 0), (1, 1, 1), (0, 0, 1), (0, 0, 0)]]
         == [(0, 0), (0, 0), (1, 1), (0, 1)], "carry table")
    example()
    six_checks()
    small_checks()


# Physical mutations: each change is applied to a copy of an actual mathematical source line.
MUTATIONS = [
    ('return (1 << n) - 1', 'return (1 << n) - 2'),
    ('if a <= b <= c:', 'if a < b <= c:'),
    ('return ((1, 2), (1,), (), (0,))[r]', 'return ((2,), (1,), (), (0,))[r]'),
    ('return ((1, 2), (1,), (), (0,))[r]', 'return ((1, 2), (0,), (), (0,))[r]'),
    ('e = g[m] - g[a] - g[m ^ a]', 'e = g[m] + g[a] - g[m ^ a]'),
    ('if e != 1 - deg(d, a, m):', 'if e != deg(d, a, m):'),
    ('v = g[m] - g[a] - g[b] - g[c]', 'v = g[m] - g[a] - g[b] + g[c]'),
    ('r = deg(d, a, m) + deg(d, b, m) + deg(d, c, m)', 'r = deg(d, a, m) + 2 * deg(d, b, m)'),
    ('g[m] = total','g[m] = total + 1'),
    ('yield from rec(yes, no, [(t, True)])', 'yield from ()'),
    ('hi = int(not (da or db))', 'hi = int(da != db)'),
    ('return hi * dz, hi', 'return hi * (1 - dz), hi'),
    ('if lo != hi:', 'if lo == hi:'),
    ('(1 << c) ^ lo', '(1 << c) ^ 0'),
    ('if vec == 1:', 'if vec == 0:'),
    ('labels = (1, 1, 2, 2, 3, 3)', 'labels = (1, 1, 2, 2, 2, 2)'),
    ('s ^= v', 's |= v'),
    ('not in (21, 42)', 'not in (21, 41)'),
    ('if size(a & b) == 2:', 'if size(a & b) == 3:'),
    ('low = max(0, total - e - size(m ^ a) + 1)', 'low = max(0, total - e - size(m ^ a) + 2)'),
    ('high = min(size(a) - 1, total - e)', 'high = min(size(a) - 1, total - e - 1)'),
    ('g[m ^ a] = total - (1 - deg(d, a, m)) - x', 'g[m ^ a] = total - deg(d, a, m) - x'),
    ('if sum(ww) % q:', 'if (1 + sum(ww)) % q:'),
    ('yield tuple(v // q for v in s)', 'yield tuple((v + q - 1) // q for v in s)'),
    ('size(a) > 3 or a == 7', 'size(a) >= 3 or a == 7'),
]


def source_checks(src):
    need(src.isascii() and src.endswith("\n") and "\r" not in src, "source encoding")
    need(max(map(len, src.splitlines())) <= 115 and not src.startswith("#!"), "source layout")
    tree = ast.parse(src)
    for t in ast.walk(tree):
        need(type(t).__name__ not in ("Div", "Assert"), "source syntax")
        need(not isinstance(t, ast.Constant) or type(t.value).__name__ != "float", "numeric literal")
        need(not isinstance(t, ast.Attribute) or t.attr != "bit_" + "count", "runtime compatibility")


def mutations(src):
    prefix, tail = src.split("\nMUTATIONS = [", 1)
    changes = list(MUTATIONS)
    # Sixteen different exact witnesses, interior entries (never endpoints or singletons).
    for i, (d, s) in enumerate(list(CERT.items())[::4]):
        a = (3, 5, 6, 9, 10, 12, 17, 18)[i % 8]
        t = s[:a] + str((int(s[a]) + 1) % 4) + s[a + 1:]
        changes.append(('%s: "%s"' % (hex(d), s), '%s: "%s"' % (hex(d), t)))
    flags = ["-B", "-S"] + ["-O"] * sys.flags.optimize
    expected_mode = str(sys.flags.optimize)
    with tempfile.TemporaryDirectory() as folder:
        for k, (before, after) in enumerate(changes):
            need(prefix.count(before) == 1 and "\n" not in before + after, "mutation site " + str(k))
            altered = prefix.replace(before, after) + "\nMUTATIONS = [" + tail
            need(sum(x != y for x, y in zip(src.splitlines(), altered.splitlines())) == 1, "line count")
            path = pathlib.Path(folder).joinpath("test_%02d.py" % k)
            path.write_bytes(altered.encode("ascii"))
            cmd = [sys.executable] + flags + [str(path), "--replay", expected_mode]
            p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=90)
            need(p.returncode == 3 and p.stderr.startswith(b"REJECT "), "mutant %d: %r" % (k, p.stderr[:150]))
    return len(changes)


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:2] == ["--replay"]:
        if not sys.flags.no_site or not sys.dont_write_bytecode or sys.flags.optimize != int(sys.argv[2]):
            sys.exit(4)
        try:
            math_checks()
        except Failure as err:
            print("REJECT", err, file=sys.stderr)
            sys.exit(3)
        return
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    source_checks(src)
    math_checks()
    torus_checks()
    count = mutations(src)
    print("n=1..5 normalized labelled V-functions: 1,2,6,44,1100; all classical")
    print("n=6: 3708 labelled, 63 orbits; positive 3633/61, impossible 75/2 (15+60)")
    print("six-point system classes classical/nonclassical-only/impossible: 2321/1312/75 (47/14/2 orbits)")
    print("n=7..10: both lifted families fail the exact parity equations; not a census")
    print("physical mathematical source mutations rejected:", count)


if __name__ == "__main__":
    main()
