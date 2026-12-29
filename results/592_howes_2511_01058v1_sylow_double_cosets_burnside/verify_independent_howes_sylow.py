"""Exact offline referee verifier. Compose permutations as functions, right argument first."""
import ast
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from math import comb, factorial as fac, prod
from pathlib import Path
import os
import subprocess
import sys
import tempfile

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


def eq(left, right):
    if left != right:
        raise SystemExit(13)


def identity(n):
    return bytes(range(n))


def table(a):
    return a.ljust(256, b"\0")


def inv(a):
    b = bytearray(len(a))
    for i, t in enumerate(a):
        b[t] = i
    return bytes(b)


def mul(a, b):
    return b.translate(table(a))


def conjugate(x, h):
    return mul(mul(x, h), inv(x))


def gens(n, p):
    d = p
    while d <= n:
        for start in range(0, n - d + 1, d):
            t = bytearray(range(n))
            for i in range(d):
                t[start + i] = start + (i + d // p) % d  # M01
            yield bytes(t)
        d *= p


@lru_cache(None)
def syl(n, p):
    ops = [table(t) for t in gens(n, p)]
    todo = [identity(n)]
    seen = set(todo)
    for x in todo:
        for g in ops:
            y = x.translate(g)
            if y not in seen:
                seen.add(y)
                todo.append(y)
    return seen


def cyc(a):
    seen = set()
    lens = []
    for i in range(len(a)):
        if i not in seen:
            j, k = i, 0
            while j not in seen:
                seen.add(j)
                j, k = a[j], k + 1
            lens.append(k)
    return tuple(sorted(lens))


def zeta(t):
    return prod(i ** m * fac(m) for i, m in Counter(t).items())  # M02


def union(t, u):
    return tuple(sorted(t + u))


def tensor(c, d):
    v = Counter()
    for t, a in c.items():
        for u, b in d.items():
            v[union(t, u)] += a * b  # M03
    return v


def wreath(c, p):
    order = sum(c.values())
    v = Counter({(): 1})
    for _ in range(p):
        v = tensor(v, c)
    for t, a in c.items():
        u = tuple(p * i for i in t)  # M04
        v[u] += (p - 1) * order ** (p - 1) * a  # M05
    return v


def index(n, p):
    out, component = Counter({(): 1}), Counter({(1,): 1})
    while n:
        for _ in range(n % p):
            out = tensor(out, component)
        n //= p
        if n:
            component = wreath(component, p)
    return out


def burn(c):
    size = sum(c.values())
    return F(sum(a * a * zeta(t) for t, a in c.items()), size ** 2)  # M06


def mean(c, n):
    return F(sum(a ** 2 * zeta(t) for t, a in c.items()), fac(n))  # M07


def intersection(x, group):
    return {h for h in group if conjugate(x, h) in group}  # M08


def census(n, p):
    h = syl(n, p)
    size = len(h)
    seen = set()
    bins = Counter()
    for a in permutations(range(n)):
        x = bytes(a)
        if x in seen:
            continue
        orbit = set()
        for b in h:
            tab = table(mul(b, x))  # M09
            orbit.update(t.translate(tab) for t in h)
        eq(bool(seen & orbit), False)
        seen.update(orbit)
        l = len(intersection(x, h))
        eq(l * len(orbit), size * size)
        bins[l] += 1
    eq(len(seen), fac(n))
    return bins


def swap(n, *pairs):
    t = bytearray(range(n))
    for i, j in pairs:
        t[i], t[j] = t[j], t[i]
    return bytes(t)


def direct_kernel(n, p, x):
    # Enumerate fixed-point fibers in S_n, not an appeal to a normalizer formula.
    h = syl(n, p)
    k = intersection(x, h)
    rows = Counter()
    universe = [bytes(t) for t in permutations(range(n))]
    for b in k:
        a = conjugate(x, b)
        fixed = [t for t in universe if mul(t, b) == mul(a, t)]
        eq(len(fixed), zeta(cyc(b)))
        for t in fixed:
            rows[t] += F(1, len(k) * len(fixed))  # M10
    eq(sum(rows.values()), 1)
    return sum(rows[t] for t in h)


def transporter(x, h, normal):
    k = intersection(x, h)
    total = F()
    for b in k:
        a = conjugate(x, b)
        f = sum(mul(t, b) == mul(a, t) for t in normal)
        total += F(f, zeta(cyc(b)) * len(k))  # M11
    return total


def binary7():
    n = 7
    x = swap(n, (3, 4))
    y = swap(n, (1, 2), (3, 6))
    h = syl(n, 2)
    eq(intersection(x, h), {identity(n), swap(n, (0, 1))})
    eq(intersection(y, h), {identity(n), swap(n, (4, 5))})
    for s, target in [(x, F(23, 1260)), (y, F(11, 315))]:
        eq(direct_kernel(n, 2, s), target)
        eq(transporter(s, h, h), target)


def square(p):
    points = list(product(range(p), repeat=2))
    x = bytes(p * ((i + j * j) % p) + j for i, j in points)  # M12
    w = bytes(p * (((2 if i == 0 else 1) * j) % p) + i for i, j in points)  # M13
    y = inv(w)  # M14
    u = bytes(p * ((i + 1) % p) + j for i, j in points)  # M15
    allu = {identity(p * p)}
    h = syl(p * p, p)
    for _ in range(p - 1):
        allu.update([mul(u, v) for v in allu])
    eq(len(allu), p)
    eq(intersection(x, h), allu)
    eq(intersection(y, h), allu)
    eq(conjugate(x, u), u)
    g = conjugate(y, u)
    eq(all(i // p == a // p for i, a in enumerate(g)), True)
    return u, g


def normal_square(p):
    # Preserving characteristic row base forces affine fiber maps. Conjugating row shift
    # forces common fiber multiplier, and induced row map normalizes the cyclic quotient.
    u, g = square(p)
    u_tab, g_tab = table(u), table(g)
    order = cc = trans = 0
    for a, c in product(range(1, p), repeat=2):
        # Encode the p translated affine fibers once per (a,c), not once per element.
        blocks = {(k, v): bytes(k * p + (c * j + v) % p for j in range(p))
                  for k, v in product(range(p), repeat=2)}
        for b in range(p):
            rows = [(a * i + b) % p for i in range(p)]
            for offsets in product(range(p), repeat=p):
                t = b"".join(blocks[k, v] for k, v in zip(rows, offsets))
                ut = t.translate(u_tab)
                gt = t.translate(g_tab)
                tu = u.translate(table(t))
                cc += tu == ut  # M16
                trans += tu == gt  # M17
                order += 1
    eq((order, cc, trans), (p ** (p + 1) * (p - 1) ** 2, p * p * (p - 1), 0))
    # All nonidentity powers generate U, so their centralizers and transporter tests coincide.
    ident = F(order, p * fac(p * p))
    gap = F((p - 1) * cc, p * zeta(cyc(u)))  # M18
    return ident + gap, ident, gap


def binary16(x, y):
    n = 16
    h = syl(n, 2)
    t = swap(n, (0, 1))
    v = swap(n, (4, 5))
    k = {identity(n), t, v, mul(t, v)}
    eq(len(h), 32768)
    eq(intersection(x, h), k)
    eq(intersection(y, h), k)
    eq(conjugate(x, t), t)
    eq(conjugate(x, v), v)
    eq(conjugate(y, t), t)
    eq(conjugate(y, v), swap(n, (8, 9)))
    q, r = transporter(x, h, h), transporter(y, h, h)
    c = sum(mul(t0, mul(t, v)) == mul(mul(t, v), t0) for t0 in h)
    eq(c, 4096)
    eq(q - r, F(c, 4 * zeta(cyc(mul(t, v)))))  # M19
    return q, r, q - r


def moment(n, j):
    m = n // 2
    return F(comb(m, j) ** 2 * fac(j) * 2 ** j * fac(n - 2 * j), fac(n))  # M20


def ratio(n, j):
    a = n // 2 - j + 1
    return F(a, 2 * a - 1 + 2 * (n % 2))  # M21


def matching(n):
    edges = {(2 * i, 2 * i + 1) for i in range(n // 2)}
    bins = Counter()
    for x in permutations(range(n)):
        w = len(edges & {tuple(sorted((x[a], x[b]))) for a, b in edges})
        bins[w] += 1
    for j in range(n // 2 + 1):
        tj = F(sum(comb(w, j) * v for w, v in bins.items() if w >= j), fac(n))
        eq(tj, moment(n, j))
        if j:
            eq(j * tj, ratio(n, j) * moment(n, j - 1))
    ts = [moment(n, j) for j in range(n // 2 + 1)]
    eq(sum((-1) ** j * t for j, t in enumerate(ts)), F(bins[0], fac(n)))  # M22
    eq(sum(ts), F(sum(2 ** w * v for w, v in bins.items()), fac(n)))  # M23


def oddterms(n, p):
    q = n // p
    a = F(q ** 2 * p * (p - 1) ** 2 * fac(n - p), fac(n))  # M24
    m = mean(index(n, p), n)
    rem = m - 1 - a  # M25
    lead = F(p, p - 1) * a  # M26
    return a, rem, lead


def observations(n, p, bins):
    size = len(syl(n, p))
    total = sum(bins.values())
    frac = F(bins[1], total)  # M27
    point = F(bins[1] * size ** 2, fac(n))  # M28
    exp = F(total * size ** 2, fac(n))  # M29
    eq(frac * exp, point)
    c = index(n, p)
    eq(Counter(cyc(a) for a in syl(n, p)), c)
    eq(mean(c, n), exp)
    eq(burn(c), total)
    orbit_mean_l = F(sum(l * k for l, k in bins.items()), total)
    point_second = sum(F(l * l * k * size ** 2, fac(n) * l) for l, k in bins.items())
    eq(point_second, orbit_mean_l * exp)
    eq(sum(F(k * size ** 2, l) for l, k in bins.items()), fac(n))
    return frac, point, exp


def checks_small():
    eq(len(syl(4, 2)), 8)
    eq(cyc(bytes([1, 0, 2])), (1, 2))
    eq(zeta((1, 2, 2)), 8)
    eq(index(4, 2), Counter({(1, 1, 1, 1): 1, (1, 1, 2): 2, (2, 2): 3, (4,): 2}))
    eq(wreath(Counter({(1,): 1}), 3), Counter({(1, 1, 1): 1, (3,): 2}))
    eq(burn(index(5, 2)), 4)
    eq(mean(index(5, 2), 5), F(32, 15))
    eq(census(5, 2), Counter({1: 1, 2: 1, 4: 1, 8: 1}))
    binary7()
    square(3)
    eq(normal_square(3)[2], F(2, 27))
    matching(6)
    matching(7)
    eq(oddterms(5, 3), (F(1, 5), 0, F(3, 10)))
    eq(observations(7, 2, Counter({16: 1, 8: 3, 4: 7, 2: 13, 1: 11})),
       (F(11, 35), F(176, 315), F(16, 9)))


def run():
    checks_small()
    for n, p in [(n, 2) for n in range(4, 9)] + [(9, 3)]:
        bins = census(n, p)
        f, t, m = observations(n, p, bins)
        print("census", n, p, sorted(bins.items()), "orbit", f, "point", t, "EL", m)
        om = F(sum(l * k for l, k in bins.items()), sum(bins.values()))
        print("mean-stabilizer orbit/point", om, m)
        if p == 3:
            a, r, lead = oddterms(n, p)
            eq(lead <= (1 - f) * m <= lead + 2 * r, True)
    for n in (4, 5, 8):
        matching(n)
    print("S7 transition: 23/1260 11/315")
    for p in (3, 5):
        probs = normal_square(p)
        print("square", p, *(str(x) for x in probs))
    print("S16", *(str(i) for i in binary16(X16, Y16)))
    for n, p in [(12, 2), (16, 2), (18, 3), (25, 5), (30, 3), (35, 7), (31, 31)]:
        c = index(n, p)
        val = burn(c)
        eq(val.denominator, 1)
        print("class-index", n, p, len(c), val)
    for p in (3, 5, 7, 11, 19, 31):
        for n in range(p, 2 * p):
            a, r, lead = oddterms(n, p)
            eq(r, 0)
            small = (p - 1) * fac(n - p)
            # For q=1, N has order p(p-1)(n-p)!, and each small coset has p points.
            total = burn(index(n, p))
            eq(F(small, 1) * (1 + a), total * lead)
    for n in (15, 16, 31, 64, 99, 128):
        for j in range(1, n // 2 + 1):
            tj = moment(n, j)
            eq(j * tj, ratio(n, j) * moment(n, j - 1))
            eq(tj * fac(j) <= 1, True)
            if 4 * j <= n:
                eq(abs(tj * fac(j) - F(1, 2 ** j)) <= F(2 * j, n), True)
    print("q=1 grids 6 primes; matching ratios 6 degrees PASS")
    print("PASS")


X16 = bytes([0, 1, 2, 12, 4, 5, 9, 13, 7, 8, 11, 14, 6, 10, 15, 3])
Y16 = bytes([0, 1, 10, 7, 8, 9, 13, 4, 5, 15, 11, 2, 14, 12, 3, 6])


# Substitute one arithmetic/group operation in the indicated source line. Each witness
# exercises real calculations; no changed oracle, flag, or "force fail" substitution.
EDITS = [
    ("i + d // p", "i + d"), ("i ** m", "i * m"), ("a * b", "a + b"),
    ("p * i", "p + i"), ("(p - 1) * order", "p * order"), ("size ** 2", "size"),
    ("a ** 2", "a"), ("conjugate(x, h)", "conjugate(h, x)"), ("mul(b, x)", "b"),
    ("len(k) * len(fixed)", "len(fixed)"), ("zeta(cyc(b)) * len(k)", "zeta(cyc(b))"),
    ("j * j", "j - j"), ("if i == 0", "if i < 0"), ("inv(w)", "w"),
    ("i + 1", "i"), ("tu == ut", "tu != ut"), ("tu == gt", "tu != gt"),
    ("(p - 1) * cc", "p * cc"), ("4 * zeta", "2 * zeta"), ("2 ** j", "1 ** j"),
    ("2 * (n % 2)", "(n % 2)"), ("(-1) ** j", "1 ** j"), ("2 ** w", "3 ** w"),
    ("(p - 1) ** 2", "(p - 1)"), ("m - 1 - a", "m - a"), ("F(p, p - 1)", "F(p - 1, p)"),
    ("bins[1], total", "bins[2], total"), ("size ** 2", "size"), ("total * size ** 2", "total * size"),
]


def selfcheck(raw):
    eq(raw.isascii(), True)
    eq(b"\r" in raw, False)
    eq(raw.endswith(b"\n"), True)
    eq(raw.startswith(b"#!"), False)
    eq(max(map(len, raw.splitlines())) <= 115, True)
    tree = ast.parse(raw)
    eq(any(isinstance(v, (ast.Div, ast.Assert)) for v in ast.walk(tree)), False)
    eq(any(isinstance(v, ast.Constant) and isinstance(v.value, float) for v in ast.walk(tree)), False)


def mutate():
    src = Path(__file__).read_bytes()
    selfcheck(src)
    lines = src.decode("ascii").splitlines(True)
    flags = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    options = (["-B"] if flags[0] else []) + (["-S"] if flags[1] else []) + ["-O"] * flags[2]
    signature = ",".join(map(str, map(int, flags)))
    with tempfile.TemporaryDirectory() as root:
        for j, (a, b) in enumerate(EDITS, 1):
            tag = "# M%02d" % j
            hits = [i for i, s in enumerate(lines) if s.rstrip().endswith(tag)]
            eq(len(hits), 1)
            i = hits[0]
            eq(lines[i].count(a), 1)
            copy = list(lines)
            copy[i] = copy[i].replace(a, b)
            file = Path(root, "m%02d.py" % j)
            file.write_bytes("".join(copy).encode("ascii"))
            proc = subprocess.run([sys.executable] + options + [os.fspath(file), "--child", signature, str(j)],
                                  stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=80)
            if (proc.returncode, proc.stdout, proc.stderr) != (13, b"FLAGS_OK\n", b""):
                print("failed mutant", j, proc.returncode, repr(proc.stdout), repr(proc.stderr))
                raise SystemExit(1)
    print("mutations %d/%d killed; physical processes; flags verified; rc=13; stderr=0" % (len(EDITS), len(EDITS)))


def main():
    if sys.argv[1:2] == ["--child"]:
        f = sys.flags
        sig = ",".join(map(str, map(int, (f.dont_write_bytecode, f.no_site, f.optimize))))
        if sig != sys.argv[2]:
            raise SystemExit(91)
        print("FLAGS_OK", flush=True)
        if int(sys.argv[3]) == 19:
            binary16(X16, Y16)
        else:
            checks_small()
        return
    selfcheck(Path(__file__).read_bytes())
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    elif not sys.argv[1:]:
        run()
    else:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
