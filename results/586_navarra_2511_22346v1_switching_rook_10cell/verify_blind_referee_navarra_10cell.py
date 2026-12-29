"""Independent exact referee verifier. No packages, external data, or network at runtime."""
import ast
import hashlib
import itertools
import math
import os
import subprocess
import sys
import tempfile
from collections import Counter
from functools import lru_cache
from pathlib import Path


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
CARD = ((0, 1), (1, 0), (0, -1), (-1, 0))
DIAG = tuple(itertools.product((-1, 1), repeat=2))
D4 = tuple(itertools.product((-1, 1), (-1, 1), (False, True)))
PR = tuple(i for i in range(2, 230) if all(i % d for d in range(2, math.isqrt(i) + 1)))
MEM = lru_cache(maxsize=None)


class Bad(Exception):
    pass


def need(test, label):
    if not test:
        raise Bad(label)


def board(n, perm):
    corners = {(x, y) for x in (0, n - 1) for y in (0, n - 1)}
    holes = {(j + 1, i + 1) for i, j in enumerate(perm)}
    return set(itertools.product(range(n), repeat=2)) - corners - holes


def verts(b):
    return {(x + u, y + v) for x, y in b for u, v in itertools.product(range(2), repeat=2)}


def rects(b):
    for x, y in sorted(b):
        for u, v in sorted(b):
            if u < x or v < y:
                continue
            if all((a, c) in b for a in range(x, u + 1) for c in range(y, v + 1)):
                yield x, y, u + 1, v + 1


def boundary(b, n):
    vv = verts(b)
    c = {(x, y) for x, y in vv if 0 < x < n and 0 < y < n}
    for x, y, u, v in rects(b):
        need(sum((x == 0, y == 0, u == n, v == n)) <= 1, "rectangle meets two sides")
        need(bool(c & {(x, y), (u, v)}) and bool(c & {(x, v), (u, y)}), "diagonal")
    return len(c), len(vv - c)


def degrees(m):
    e = []
    for p in PR:
        if m == 1:
            break
        d = 0
        while m % p == 0:
            d += 1
            m //= p
        e.append(d)
    need(m == 1, "undeclared variable")
    return tuple(e)


degrees = lru_cache(maxsize=20000)(degrees)


def oriented(a, b):
    return (a, b) if degrees(a) > degrees(b) else (b, a)


def quadrics(b):
    atoms = dict(zip(sorted(verts(b)), PR))
    return sorted(oriented(atoms[x, y] * atoms[u, v], atoms[x, v] * atoms[u, y]) for x, y, u, v in rects(b))


def normal(m, rules):
    while True:
        for a, b in rules:
            if m % a == 0:
                m = m // a * b
                break
        else:
            return m


def critical(f, g):
    a, b = f
    c, d = g
    h = math.gcd(a, c)
    return b * (c // h), d * (a // h)


def gb(b, strict=False):
    rules = quadrics(b)
    for j, f in enumerate(rules):
        for i in range(j):
            g = rules[i]
            if math.gcd(f[0], g[0]) == 1:
                continue
            a, c = critical(f, g)
            a, c = normal(a, rules), normal(c, rules)
            if a != c:
                rules.append(oriented(a, c))
    if strict:
        checked = 0
        for f, g in itertools.combinations(rules, 2):
            a, c = critical(f, g)
            need(normal(a, rules) == normal(c, rules), "nonzero S-pair")
            checked += 1
        need(checked == 666, "S-pair coverage")
        need(tuple(rules) == tuple(tuple(map(int, s.split(":"))) for s in CERT.split()), "printed basis")
    return rules


CERT = """26:33 34:55 51:65 111:155 203:253 329:473 481:527 533:589 697:703
1037:1121 1081:1247 1219:1333 1537:1457 2059:2077 2257:2419 3337:3551
3431:3953 3869:4189 1178:1353 1406:2255 2242:3355 3363:3965 14539:17963
7257:9455 24857:33583 27671:34529 90919:91031 96347:97309 682594:634557
1312102:1573495 1968153:1859585 4247067:5478715 3459178:5170055
5188767:6110065 11196813:14570155 5546613:6474845 11969007:15440015"""


def plus(a, b, k=0, s=1):
    c = list(a) + [0] * max(0, len(b) + k - len(a))
    for i, v in enumerate(b):
        c[i + k] += s * v
    while c and not c[-1]:
        c.pop()
    return tuple(c)


def strip(k):
    n = 0
    while k and sum(k) == 0:
        h = tuple(itertools.accumulate(k))[:-1]
        need(plus(h, h, 1, -1) == k, "division by 1-t")
        k = h
        n += 1
    return n, k


def pop(x):
    return bin(x).count("1")


def bits(x):
    while x:
        z = x & -x
        yield z
        x ^= z


def minimal(items):
    small = []
    for a in sorted(set(items)):
        if not any((a & g) == g for g in small):
            small.append(a)
    return tuple(small)


def polarized(rules):
    exps = [degrees(a) for a, b in rules]
    width = max(map(len, exps), default=0)
    start = [0]
    for i in range(width):
        start.append(start[-1] + max((m[i] for m in exps if len(m) > i), default=0))
    gens = [sum(((1 << e) - 1) << start[i] for i, e in enumerate(m)) for m in exps]
    return minimal(gens)


def split(g, z):
    return tuple(v for v in g if not v & z), minimal(v & ~z for v in g)


@MEM
def hilb(g):
    if not g:
        return (1,)
    if g == (0,):
        return ()
    # A generator's exact sequence, or a vertex's exact sequence, whichever is simpler.
    freq = Counter(z for a in g for z in bits(a))
    z = max(freq, key=freq.get)
    if freq[z] == 1:
        h = (1,)
        for a in g:
            h = plus(h, h, pop(a), -1)
        return h
    gd, gc = split(g, z)
    h = hilb(gd)
    return plus(plus(h, h, 1, -1), hilb(gc), 1)


@MEM
def bounds(g):
    if not g:
        return 0, 0
    singles = tuple(v for v in g if pop(v) == 1)
    if singles:
        r, p = bounds(tuple(v for v in g if v not in singles))
        return r, p + len(singles)
    freq = Counter(z for a in g for z in bits(a))
    zs = sorted(freq, key=lambda z: (freq[z], z), reverse=True)
    if freq[zs[0]] == 1:
        return sum(pop(a) - 1 for a in g), len(g)
    rr, pp = [], []
    for z in zs[:4]:
        d, c = split(g, z)
        rd, pd = bounds(d)
        rc, pc = bounds(c)
        rr.append(max(rd, rc + 1))
        pp.append(max(pd + 1, pc))
    return min(rr), min(pp)


def rooks(b):
    cells = sorted(b)
    edges, flip = [], []
    for x, y, u, v in rects(b):
        s, t = cells.index((x, y)), cells.index((u - 1, v - 1))
        if s == t:
            continue
        a = (1 << s) | (1 << t)
        if x == u - 1 or y == v - 1:
            edges.append(a)
        else:
            bpair = (1 << cells.index((x, v - 1))) | (1 << cells.index((u - 1, y)))
            flip.append((a, bpair))
    pool = {i for i in range(1 << len(b)) if not any((i & e) == e for e in edges)}
    count = Counter()
    while pool:
        i = pool.pop()
        count[pop(i)] += 1
        stack = [i]
        while stack:
            p = stack.pop()
            for a, v in flip:
                q = p ^ a ^ v
                if ((p & a) == a or (p & v) == v) and q in pool:
                    pool.remove(q)
                    stack.append(q)
    return tuple(count[k] for k in range(max(count) + 1))


def components(b, moves):
    rest = set(b)
    blocks = []
    while rest:
        stack = [rest.pop()]
        comp = set(stack)
        while stack:
            x, y = stack.pop()
            for a, c in moves:
                z = x + a, y + c
                if z in rest:
                    rest.remove(z)
                    stack.append(z)
                    comp.add(z)
        blocks.append(comp)
    return blocks


def family():
    for n in range(6, 16):
        k = n - 2
        f = [(i + k // 2) % k for i in range(k)]
        b = board(n, f)
        need(len(b) == n * n - n - 2, "family size")
        need(len(set(f)) == k, "permutation")
        need(all((u, v) in b for u in (1, k) for v in (1, k)), "four interior corners")
        need(len(components(b, CARD)) == 1, "family connectivity")
        for i, j in enumerate(f):
            need((j + 1, i + 1) not in b, "removed cell")
            need(all((j + 1 + a, i + 1 + c) in b for a, c in CARD), "isolated hole")
        iv, outer = boundary(b, n)
        need(iv <= (n - 1) ** 2 and len(b) - iv >= n - 3, "height defect")


def canonical(b):
    def norm(s):
        u = min(x for x, y in s)
        v = min(y for x, y in s)
        return tuple(sorted((x - u, y - v) for x, y in s))
    return min(norm([(i * (y if sw else x), j * (x if sw else y)) for x, y in b]) for i, j, sw in D4)


def shapes(prev):
    out = set()
    for p in prev:
        b = set(p)
        nb = {(x + i, y + j) for x, y in b for i, j in CARD + DIAG} - b
        out.update(canonical(b | {z}) for z in nb)
    return out


def core():
    b = board(4, [0, 1])
    need(len(b) == 10, "ten cells")
    need(len(verts(b)) == 21, "vertex count")
    need(boundary(b, 4) == (9, 12), "boundary quotient")
    need(len(quadrics(b)) == 18, "minor count")
    lines = ["".join("#" if (x, y) in b else "." for x in range(4)) for y in reversed(range(4))]
    need(lines == [".##.", "##.#", "#.##", ".##."], "ASCII witness")
    blocks = components(b, CARD)
    need(sorted(map(len, blocks)) == [5, 5], "pentominoes")
    need(set.intersection(*map(verts, blocks)) == {(1, 1), (2, 2), (3, 3)}, "contacts")
    rules = gb(b, True)
    need(len(rules) == 37, "basis length")
    need(all(max(degrees(a)) == 1 for a, v in rules), "squarefree leaders")
    g = polarized(rules)
    k = hilb(g)
    ht, h = strip(k)
    need(ht == 9 and h == (1, 9, 27, 25, -16, -33, -11, -1), "Hilbert series")
    need(len(k) == 17 and k[16] == 1, "Betti numerator sign")
    r = rooks(b)
    need(r == (1, 10, 37, 62, 46, 12, 1), "switch classes")
    need(rooks(set(itertools.product(range(2), repeat=2))) == (1, 4, 1), "positive switch")
    need(h == plus(plus(r, r, 1, -1), (1,), 5), "series splitting")
    ru, pu = bounds(g)
    need((ru, pu) == (6, 11), "homological bounds")
    evens = [i for i in range(pu + 1) if not i % 2 and 16 - i <= ru]
    need(evens == [10], "even Betti witness")
    return k


def holefree(b):
    xs, ys = zip(*b)
    box = set(itertools.product(range(min(xs) - 1, max(xs) + 2), range(min(ys) - 1, max(ys) + 2)))
    return len(components(box - b, CARD)) == 1


def indecomposable(b):
    cs = components(b, CARD)
    if len(cs) == 1:
        return True
    vs = [verts(q) for q in cs]
    for i, q in enumerate(cs):
        rest = set.union(*(t for j, t in enumerate(vs) if j != i))
        if len(vs[i] & rest) == 1 and holefree(q):
            return False
    return True


@MEM
def codim(g):
    if not g:
        return 0
    singles = tuple(v for v in g if pop(v) == 1)
    if singles:
        return len(singles) + codim(tuple(v for v in g if v not in singles))
    freq = Counter(z for g0 in g for z in bits(g0))
    z = max(freq, key=freq.get)
    if freq[z] == 1:
        return len(g)
    d, c = split(g, z)
    return min(1 + codim(d), codim(c))


@MEM
def pd_at_most(g, budget):
    if budget < 0:
        return False
    if not g:
        return True
    singles = tuple(a for a in g if pop(a) == 1)
    if codim(g) > budget:
        return False
    if singles:
        return pd_at_most(tuple(a for a in g if a not in singles), budget - len(singles))
    freq = Counter(z for a in g for z in bits(a))
    if max(freq.values()) == 1:
        return len(g) <= budget
    for z in sorted(freq, key=lambda v: (freq[v], v), reverse=True):
        d, c = split(g, z)
        if pd_at_most(d, budget - 1) and pd_at_most(c, budget):
            return True
    return False


def maximal(items):
    keep = []
    for x in sorted(set(items), key=lambda z: (-pop(z), z)):
        if not any(x & y == x for y in keep):
            keep.append(x)
    return tuple(sorted(keep))


def facets(g):
    universe = 0
    for a in g:
        universe |= a
    fs = (universe,)
    for a in g:
        survivors = []
        for f in fs:
            if f & a == a:
                survivors.extend(f ^ z for z in bits(a))
            else:
                survivors.append(f)
        fs = maximal(survivors)
    return fs


@MEM
def pure_vd(fs):
    if len(fs) == 1:
        return True
    if not fs or len({pop(f) for f in fs}) != 1:
        return False
    freq = Counter(z for f in fs for z in bits(f))
    for z in sorted(freq, key=lambda v: (freq[v], v)):
        if freq[z] == len(fs):
            continue
        link = tuple(sorted(f ^ z for f in fs if f & z))
        dele = tuple(f for f in fs if not f & z)
        if all(any(u & v == u for v in dele) for u in link):
            if pure_vd(link) and pure_vd(dele):
                return True
    return False


def verify_residual(b):
    rules = gb(b)
    g = polarized(rules)
    ht, h = strip(hilb(g))
    need(ht == len(b) and h == rooks(b), "small rook or height")
    need(pure_vd(facets(g)), "pure vertex-decomposition certificate")
    pure_vd.cache_clear()
    if len(b) <= 6:
        need(pd_at_most(g, ht), "small all-characteristic Cohen-Macaulay certificate")
    codim.cache_clear()
    pd_at_most.cache_clear()
    hilb.cache_clear()


COUNTS = (1, 2, 5, 22, 94, 524, 3031, 18770, 118133)
RESIDUAL = (1, 1, 2, 6, 14, 46, 151, 587, 2282)


# Independent public archive cross-check: SHA-256 of repr(sorted(canonical residual tuples)).
ARCHIVE_DIGEST = (
    "243f3527c2336db0128e3c97eafa9a441e314442da6a134c996960b11ceffcab",
    "36e0c38c39e07c3e822474b310434c0c3066b3e25ffdaf358544b58dff05924d",
    "860b4b135ce0785e444c55982cef9f3b0db8d38d95bedd9a9b403c7f66af8475",
    "df922645b8cf4b91d1884e7d7ed848200c811b51abdec5edb0a5681019c5a488",
    "61cf7d6ee2f78d643e94a71cd846e142bd5517d217ccc30d97884da2fbb52345",
    "5f785e63571b8a6776242696b76c3fcf09098ab245ba2b6168dc7be02b80af91",
    "346d57730d2df1f7783afa1f14a4d6718c0fc8f17a312e1466d75bc7c53cabe4",
    "d0f6f97393909f3321ed61e9110de2f49d809d7847c2ebab28bfa0dac90d9bb6",
    "42e72fab5d99302057790eb17c3bff325f7cfb46c8545278f22cc402d64f38b8",
)


def small(limit):
    level = {((0, 0),)}
    log = []
    for i in range(limit):
        if i:
            level = shapes(level)
        need(len(level) == COUNTS[i], "unbounded weak enumeration")
        residuals = []
        for p in level:
            b = set(p)
            if indecomposable(b):
                verify_residual(b)
                residuals.append(p)
        tested = len(residuals)
        digest = hashlib.sha256(repr(sorted(residuals)).encode("ascii")).hexdigest()
        need(digest == ARCHIVE_DIGEST[i], "public inputs versus independent growth")
        need(tested == RESIDUAL[i], "leaf reduction count")
        log.append((len(level), tested))
    return tuple(log)


def box4():
    # D4 on the fixed box, not normalized for translations.
    cells = tuple(itertools.product(range(4), repeat=2))
    perms = [[cells.index(((y if sw else x) if i == 1 else 3 - (y if sw else x),
                           (x if sw else y) if j == 1 else 3 - (x if sw else y)))
              for x, y in cells] for i, j, sw in D4]
    seen, exceptional = set(), []
    count = 0
    for m in range(1 << 16):
        if m in seen:
            continue
        seen.update(sum(1 << p[v] for v in range(16) if m & (1 << v)) for p in perms)
        b = {c for v, c in enumerate(cells) if m & (1 << v)}
        count += 1
        if not b:
            continue
        rules = gb(b)
        g = polarized(rules)
        ht, h = strip(hilb(g))
        rr = rooks(b)
        if h != rr:
            exceptional.append(canonical(b))
            need(canonical(b) == canonical(board(4, [0, 1])), "unexpected box witness")
        else:
            need(pure_vd(facets(g)), "box CM certification " + str(m))
        pure_vd.cache_clear()
        hilb.cache_clear()
    need(len(seen) == 65536 and count == 8548, "bounded orbits")
    need(exceptional == [canonical(board(4, [0, 1]))], "bounded exceptions")
    return count


def audit_source(src):
    need(src.isascii() and b"\r" not in src and src.endswith(b"\n"), "ASCII/LF")
    need(max(map(len, src.splitlines())) <= 115 and not src.startswith(b"#!"), "source width")
    need(b"bit_" + b"count" not in src, "source portability")
    for n in ast.walk(ast.parse(src)):
        need(not isinstance(n, (ast.Div, ast.Assert)), "arithmetic/control syntax")
        if isinstance(n, ast.Constant):
            need(not isinstance(n.value, float), "floating constant")


def execute(full=False):
    need(hilb(()) == (1,) and hilb((0,)) == (), "empty and unit ideals")
    k = core()
    family()
    s = small(9 if full else 6)
    return k, s


def mutations(path):
    text = path.read_text("ascii")
    algorithm, divider, table = text.partition("# Mutation specifications")
    need(bool(divider), "mutation section")
    with tempfile.TemporaryDirectory() as td:
        for i, (before, after) in enumerate(CHANGES):
            need(algorithm.count(before) == 1 and before != after, "mutation anchor " + str(i))
            mutated = algorithm.replace(before, after) + divider + table
            need(sum(a != b for a, b in zip(text.splitlines(), mutated.splitlines())) == 1, "physical change")
            child = Path(td).joinpath("case_" + str(i + 1) + ".py")
            child.write_bytes(mutated.encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            proc = subprocess.run(args + [str(child), "--child"], capture_output=True, timeout=120)
            if proc.returncode != 13 or proc.stdout or not proc.stderr.startswith(b"FAIL "):
                raise Bad("survived or unclean mutant " + str(i + 1) + ": " + repr(proc.stderr[:200]))
    return len(CHANGES)


def main():
    path = Path(__file__)
    args = sys.argv[1:]
    if args == ["--child"]:
        execute()
        return
    audit_source(path.read_bytes())
    if args == ["--mutate"]:
        count = mutations(path)
        print("MUTANTS {0}/{0} mathematical single-line substitutions rejected with exit 13".format(count))
    elif args == ["--box"]:
        print("BOX 65536 subsets;", box4(), "orbits; one exceptional switching polynomial")
    elif not args or args == ["--full"]:
        k, s = execute(bool(args))
        print("WITNESS V=21 interior=9 boundary=12 minors=18 lex=37 critical=666")
        print("AMBIENT K =", k)
        print("ROOK = (1, 10, 37, 62, 46, 12, 1); height=9; dimension=12; reg=6; pd<=11")
        print("FAMILY n=6..15 passes; SMALL (weak, residual):", s)
    else:
        raise Bad("unknown mode")


# Mutation specifications
CHANGES = (
    ("for x in (0, n - 1) for y in (0, n - 1)",
     "for x in (0,) for y in (0, n - 1)"),
    ("(j + 1, i + 1) for i, j in enumerate(perm)",
     "(j, i + 1) for i, j in enumerate(perm)"),
    ("for u, v in itertools.product(range(2), repeat=2)",
     "for u, v in ((0, 0), (1, 1))"),
    ("if u < x or v < y:",
     "if u <= x or v < y:"),
    ("if 0 < x < n and 0 < y < n",
     "if 0 < x < n - 1 and 0 < y < n"),
    ("range(2, 230)",
     "range(3, 230)"),
    ("degrees(a) > degrees(b)",
     "degrees(a) < degrees(b)"),
    ("atoms[x, v] * atoms[u, y]",
     "atoms[x, y] * atoms[u, y]"),
    ("return b * (c // h), d * (a // h)",
     "return b * (c // h), b * (c // h)"),
    ("for i in range(j):",
     "for i in range(0):"),
    ("if math.gcd(f[0], g[0]) == 1:",
     "if math.gcd(f[0], g[0]) >= 1:"),
    ("itertools.combinations(rules, 2)",
     "itertools.combinations(rules[1:], 2)"),
    ("CERT = \"\"\"26:33",
     "CERT = \"\"\"26:35"),
    ("5188767:6110065",
     "5188767:6110067"),
    ("return (1,)",
     "return (2,)"),
    ("h = plus(h, h, pop(a), -1)",
     "h = plus(h, h, pop(a), 1)"),
    ("hilb(gc), 1)",
     "hilb(gc), 2)"),
    ("h = tuple(itertools.accumulate(k))[:-1]",
     "h = tuple(itertools.accumulate(k))[1:]"),
    ("return bin(x).count(\"1\")",
     "return bin(x).count(\"1\") + 1"),
    ("& ~z for v in g",
     "& ~z for v in g if v & z"),
    ("flip.append((a, bpair))",
     "flip.append((a, a))"),
    ("range(1 << len(b))",
     "range(1, 1 << len(b))"),
    ("edges.append(a)",
     "edges.append(1 << s)"),
    ("rr.append(max(rd, rc + 1))",
     "rr.append(max(rd, rc + 2))"),
    ("pp.append(max(pd + 1, pc))",
     "pp.append(max(pd + 2, pc))"),
    ("sum(pop(a) - 1 for a in g)",
     "sum(pop(a) for a in g)"),
    ("if not i % 2 and 16 - i <= ru",
     "if i % 2 and 16 - i <= ru"),
    ("(i + k // 2) % k",
     "(i + 1) % k"),
    ("in CARD + DIAG} - b",
     "in CARD} - b"),
    ("(-1, 1), (-1, 1), (False, True)",
     "(-1, 1), (-1, 1), (False,)"),
    ("if budget < 0:",
     "if budget <= 0:"),
    ("if len(vs[i] & rest) == 1 and holefree(q):",
     "if len(vs[i] & rest) == 2 and holefree(q):"),
)


if __name__ == "__main__":
    try:
        main()
    except Bad as exc:
        print("FAIL " + str(exc), file=sys.stderr)
        sys.exit(13)
