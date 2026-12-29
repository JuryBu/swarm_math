"""Blind period audit. Run with no argument, or --mutate for a physical source campaign."""
import ast
import itertools as it
import math
import os
import subprocess
import sys
import tempfile
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path


def check(value, label):
    if not value:
        raise ArithmeticError(label)


def eq(left, right, tag):
    check(left == right, (tag, left, right))


def ident(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def mm(a, b):
    return [[dot(row, col) for col in zip(*b)] for row in a]


def addrow(a, i, j, c):
    a[i] = [x + c * y for x, y in zip(a[i], a[j])]


def swaprow(a, i, j):
    a[i], a[j] = a[j], a[i]


def smith(rows, n):
    # U B V = S; W V = I. Column moves on V are inverse row moves on W.
    a = [list(row) for row in rows]
    m = len(a)
    u, v, w = ident(m), ident(n), ident(n)

    def rs(i, j):
        for obj in (a, u):
            swaprow(obj, i, j)

    def cs(i, j):
        for row in a + v:
            row[i], row[j] = row[j], row[i]
        swaprow(w, i, j)

    def ca(i, j, c):
        for row in a + v:
            row[i] += c * row[j]
        addrow(w, j, i, -c)

    k = 0
    while k < min(n, m):
        choices = [(abs(a[i][j]), i, j) for i in range(k, m) for j in range(k, n) if a[i][j]]
        if not choices:
            break
        _, ii, jj = min(choices)
        rs(k, ii)
        cs(k, jj)
        while True:
            if a[k][k] < 0:
                for obj in (a, u):
                    obj[k] = [-x for x in obj[k]]
            pivot = a[k][k]
            ii = next((i for i in range(k + 1, m) if a[i][k]), None)
            if ii is not None:
                c = -(a[ii][k] // pivot)
                for obj in (a, u):
                    addrow(obj, ii, k, c)
                if a[ii][k]:
                    rs(ii, k)
                continue
            jj = next((j for j in range(k + 1, n) if a[k][j]), None)
            if jj is not None:
                ca(jj, k, -(a[k][jj] // pivot))
                if a[k][jj]:
                    cs(jj, k)
                continue
            bad = next((i for i in range(k + 1, m) if any(x % pivot for x in a[i][k + 1:])), None)
            if bad is None:
                break
            for obj in (a, u):
                addrow(obj, k, bad, 1)
        k += 1
    s = tuple(a[i][i] for i in range(k))
    eq(a, mm(mm(u, rows), v), "Smith certificate")
    eq(mm(v, w), ident(n), "Smith inverse")
    check(all(not y % x for x, y in zip(s, s[1:])), "Smith divisibility")
    eq(a, [[s[i] if j == i and i < k else 0 for j in range(n)] for i in range(m)], "Smith diagonal")
    return s, v, w


def divs(n):
    return [j for j in range(1, n + 1) if not n % j]


def mob(n):
    sign, p = 1, 2
    while p * p <= n:
        if not n % p:
            n //= p
            if not n % p:
                return 0
            sign = -sign
        p += 1
    return -sign if n > 1 else sign


def exact_orders(s):
    e = s[-1] if s else 1
    return {d: sum(mob(d // c) * math.prod(math.gcd(c, a) for a in s) for c in divs(d)) for d in divs(e)}


def clean(a):
    return {key: val for key, val in a.items() if val}


def period(co):
    return math.lcm(*(d for k, d in clean(co)))


def inside(small, big):
    # Record (representative, tangent columns, primitive defining rows, character coordinates, order).
    pt, dirs = small[:2]
    w, vals = big[2:4]
    return all(dot(row, pt) % 1 == val and all(dot(row, d) == 0 for d in dirs) for row, val in zip(w, vals))


def calc(g, forms):
    n = len(g)
    base = [[x - int(i == j) for j, x in enumerate(row)] for i, row in enumerate(g)]
    sb, vb, wb = smith(base, n)
    bd = list(zip(*vb))[len(sb):]
    tests = [r for r in forms if all(dot(r, col) == 0 for col in bd)]
    C = defaultdict(int)
    raw = {(n - len(sb), sb[-1] if sb else 1)}
    layers = defaultdict(list)
    byorder = set()
    for ncut in range(len(forms) + 1):
        for cut in it.combinations(forms, ncut):
            s, v, w = smith(base + list(cut), n)
            u = len(s)
            e = s[-1] if s else 1
            dim = n - u
            raw.add((dim, e))
            for d, a in exact_orders(s).items():
                C[dim, d] += (-1)**ncut * a
            counts = defaultdict(int)
            dirs = tuple(list(zip(*v))[u:])
            for nums in it.product(*(range(x) for x in s)):
                vals = tuple(F(p, a) for p, a in zip(nums, s))
                order = math.lcm(*(x.denominator for x in vals))
                counts[order] += 1
                pt = tuple(dot(row[:u], vals) % 1 for row in v)
                if any(dot(row, pt) % 1 == 0 for row in tests):
                    continue
                byorder.add(order)
                layer = (pt, dirs, w[:u], vals, order)
                if not any(inside(layer, other) for other in layers[dim]):
                    layers[dim].append(layer)
            eq(clean(counts), clean(exact_orders(s)), "finite dual")
    mu = []
    L = defaultdict(int)
    for dim in sorted(layers, reverse=True):
        for layer in layers[dim]:
            supers = [val for upper, val, k in mu if k > dim and inside(layer, upper)]
            weight = -sum(supers) if supers else 1
            check(weight * (-1)**(len(bd) - dim) > 0, "strict sign")
            L[dim, layer[4]] += weight
            mu.append((layer, weight, dim))
    eq(clean(L), clean(C), "layer vs divisor")
    eq(math.lcm(*byorder), period(C), "surviving orders")
    return clean(L), clean(C), raw, (sb[-1] if sb else 1)


def evaluate(C, q):
    return sum(a * q**k for (k, d), a in C.items() if not q % d)


def maximal(S):
    return {e for e in S if not any(d != e and not d % e for d in S)}


def monicdiv(f, g):
    f = list(f)
    z = [0] * max(0, len(f) - len(g) + 1)
    while f and f[-1] == 0:
        f.pop()
    while len(f) >= len(g):
        k = len(f) - len(g)
        z[k] = f[-1]
        for j, a in enumerate(g):
            f[k + j] -= z[k] * a
        while f and f[-1] == 0:
            f.pop()
    while z and z[-1] == 0:
        z.pop()
    return z, f


def poles(C, N, n):
    # Also explicitly cancel cyclotomic factors of the GF numerator against (1-z^N)^(n+1).
    pol = {}
    hf = set()
    spectrum = {}
    for e in divs(N):
        start = [-1] + [0] * (e - 1) + [1]
        for d in divs(e)[:-1]:
            start, rem = monicdiv(start, pol[d])
            eq(rem, [], "cyclotomic")
        pol[e] = start
    bound = N * (n + 2)
    seq = [0] + [evaluate(C, q) for q in range(1, bound + 1)]
    numerator = [sum((-1)**i * math.comb(n + 1, i) * seq[j - i * N]
                     for i in range(min(n + 1, j // N) + 1)) for j in range(bound + 1)]
    eq(numerator[N * (n + 1) + 1:], [0] * N, "rational GF tail")
    for e, phi in pol.items():
        H = defaultdict(F)
        for (k, d), a in C.items():
            if not d % e:
                H[k] += F(a, d)
        spectrum[e] = clean(H)
        predicted = 1 + max(clean(H), default=-1)
        if predicted:
            hf.add(e)
        f = numerator[:]
        actual = n + 1
        while actual:
            f, rem = monicdiv(f, phi)
            if rem:
                break
            actual -= 1
        eq(predicted, actual, "pole order")
    for q in divs(N):
        for k in range(n + 1):
            val = 0
            for e, spec in spectrum.items():
                rs = sum(t * mob(e // t) for t in divs(math.gcd(q, e)))
                val += rs * spec.get(k, 0)
            eq(val, sum(a for (j, d), a in C.items() if j == k and not q % d), "Ramanujan reconstruction")
    eq(maximal(hf), maximal({d for k, d in clean(C)}), "maximal frequencies")
    eq(math.lcm(*hf), period(C), "Fourier period")


def mat(perm):
    n = len(perm)
    return [[(1 if a > 0 else -1) * int(j + 1 == abs(a)) for j in range(n)] for a in perm]


def gen(*perms):
    n = len(perms[0])
    group = [list(range(1, n + 1))]
    for p in group:
        for a in perms:
            h = [(1 if i > 0 else -1) * p[abs(i) - 1] for i in a]
            if h not in group:
                group.append(h)
    return group


def brute(G, rows, q):
    n = len(G[0])
    fixed = [0] * len(G)
    orbits = 0
    for pt in it.product(range(q), repeat=n):
        if any(dot(r, pt) % q == 0 for r in rows):
            continue
        images = [tuple(pt[i - 1] if i > 0 else -pt[-i - 1] % q for i in p) for p in G]
        for j, im in enumerate(images):
            fixed[j] += im == pt
        orbits += min(images) == pt
    return fixed, orbits


def hand(tag, p, q):
    n = len(p)
    g2, g4 = math.gcd(2, q), math.gcd(4, q)
    one = p == list(range(1, n + 1))
    if tag == "collapse":
        return (q - 1) * (q - 2) if one else 0
    if tag == "onecut":
        return q * (q - 1) if one else 2 * (g2 - 1)
    if tag == "quarter":
        return (q - 2) * (q*q - 2*q + g4) + q - g2 if one else (g2 - 1) * (q - 2)
    if tag.startswith("cycle"):
        a = math.gcd(p[0] - 1, n)
        h = n // a
        return q**a - q**(a - 1) * math.gcd(q, h)
    if tag.startswith("swap"):
        h = int(tag[4:])
        return q*q - 2*q + math.gcd(q, h) if one else q - math.gcd(q, h)
    if tag == "rotate":
        return q*q - 2*q + math.gcd(q, 5) if one else g2 - 1
    if tag == "product":
        return hand("collapse", p[:2], q) * hand("cycle3", [i - 2 for i in p[2:]], q)
    return None


def cases():
    G = gen((-1, -2))
    tril = [(1, 0), (0, 1), (1, -1)]
    yield "collapse", G, tril, 24, (1, 2, 2, 1, 1)
    yield "onecut", G, [(1, 0)], 24, (1, 2, 2, 2, 2)
    yield "quarter", gen((-1, -2, 3)), [(0, 1, 0), (1, 1, 0), (1, 0, 2), (-1, 0, 2)], 24, (4, 2, 4, 4, 4)
    for m in (2, 3, 4):
        Gm = gen(tuple(range(2, m + 1)) + (1,))
        yield "cycle" + str(m), Gm, [(1,) * m], 24 if m < 4 else 12, (1, 1, 1, m, m)
    for t in (1, 2, 4):
        h = 2*t + 1
        yield "swap" + str(h), gen((2, 1)), [(t + 1, t), (t, t + 1)], 24, (h, 1, h, h, 1)
    yield "rotate", gen((2, -1)), [(2, -1), (1, 2)], 24, (5, 2, 10, 10, 10)
    yield "product", gen((-1, -2, 3, 4, 5), (1, 2, 4, 5, 3)), [
        tuple(r) + (0, 0, 0) for r in tril] + [(0, 0, 1, 1, 1)], 8, (1, 2, 2, 3, 3)
    yield "mixed", gen((-1, 2, 3)), [(4, 0, 0), (0, 8, 0), (0, 0, 9)], 12, (72, 2, 72, 72, 72)
    yield "quotient", gen((-1, 2)), [(1, 0), (0, 1), (1, 1), (-1, 1)], 24, None
    yield "empty", gen((-1, 2)), [], 24, (1, 2, 2, 2, 2)
    yield "free4", gen((-1, -2, 3, 4)), [(1, 0, 0, 0), (0, 3, 0, 0)], 9, None


def skew(quick):
    # Nonorthogonal finite-order matrix: using g-transpose on points changes its fixed locus.
    n = 3
    g = [[-1, 2, 0], [0, 1, 0], [0, 0, 1]]
    eq(mm(g, g), ident(n), "involution")
    rows = [(1, -1, 0), (1, 0, 0), (-1, 2, 0), (0, 0, 3)]
    results = [calc(t, rows) for t in (ident(n), g)]
    B = defaultdict(F)
    for _, C, raw, _ in results:
        poles(C, math.lcm(*(e for k, e in raw)), n)
        for key, c in C.items():
            B[key] += F(c, 2)
    N = math.lcm(*(e for _, _, raw, _ in results for k, e in raw))
    poles(B, N, n)
    lim = 3 if quick else 16
    size = 0
    for q in range(1, lim + 1):
        count = fixed = orbit = 0
        for x, y, z in it.product(range(q), repeat=n):
            size += 1
            if (x-y) % q and x % q and (-x+2*y) % q and (3*z) % q:
                t = (-x + 2*y) % q
                count += 1
                fixed += x == t
                orbit += x <= t
        eq([evaluate(R[0], q) for R in results], [count, fixed], "skew coordinate convention")
        eq(evaluate(B, q), orbit, "skew orbits")
    return 3 * lim, size


def suite(quick):
    # A rectangular obstruction to the first diagonal entry dividing the remaining block.
    eq(smith([[6, 0, 0], [0, 10, 0]], 3)[0], (2, 30), "not merely diagonal")
    eq(smith([[4, 10], [6, 14], [0, 0]], 2)[0], (2, 2), "both operations")
    eq(exact_orders((2, 8)), {1: 1, 2: 3, 4: 4, 8: 8}, "mixed torsion")
    calcs, points = 0, 0
    for tag, G, rows, limit, expected in cases():
        n = len(G[0])
        result = [calc(mat(p), rows) for p in G]
        nga = math.lcm(*(a[3] for a in result))
        na = math.lcm(*(e for k, e in result[0][2]))
        N = math.lcm(*(e for _, _, raw, _ in result for k, e in raw))
        sums = defaultdict(F)
        for _, C, raw, _ in result:
            poles(C, math.lcm(*(e for k, e in raw)), n)
            for key, val in C.items():
                sums[key] += F(val, len(G))
        B = clean(sums)
        poles(B, N, n)
        nums = (na, nga, math.lcm(na, nga), math.lcm(*(period(C) for _, C, _, _ in result)), period(B))
        if expected:
            eq(nums, expected, tag)
        for q in range(1, 25):
            for p, (_, C, _, _) in zip(G, result):
                expected_value = hand(tag, p, q)
                if expected_value is not None:
                    eq(evaluate(C, q), expected_value, "closed form at every test residue")
        if tag == "quarter":
            L, C, raw, _ = result[1]
            check((0, 4) in raw and all(d != 4 for k, d in L), "lower-degree loss")
        for q in range(1, (min(3, limit) if quick else limit) + 1):
            v, b = brute(G, rows, q)
            eq(b, evaluate(B, q), "orbit representatives")
            eq(v, [evaluate(L, q) for L, _, _, _ in result], "direct fixed sets")
            form = [hand(tag, p, q) for p in G]
            if form[0] is not None:
                eq(v, form, tag)
            calcs += len(G) + 1
            points += q**n
        if not quick:
            print(tag, "baselines/minima", *nums, "q<=", limit)
    extra, tested = skew(quick)
    return calcs + extra, points + tested


def edits():
    return [
        ("return sum(x * y", "return 1 + sum(x * y"),
        ("e = s[-1] if s else 1\n    return", "e = s[0] if s else 1\n    return"),
        ("addrow(w, j, i, -c)", "addrow(w, j, i, c)"),
        ("swaprow(w, i, j)", "swaprow(w, i, i)"),
        ("return s, v, w", "return s, w, v"),
        ("return -sign if n > 1 else sign", "return -sign"),
        ("return -sign if n > 1 else sign", "return sign"),
        ("return 0", "return 1"),
        ("math.gcd(c, a) for a in s", "math.gcd(d, a) for a in s"),
        ("if val}", "if val > 0}"),
        ("math.lcm(*(d for k, d", "math.gcd(*(d for k, d"),
        ("x - int(i == j)", "x + int(i == j)"),
        ("if all(dot(r, col) == 0", "if any(dot(r, col) == 0"),
        ("(-1)**ncut * a", "a"),
        ("dim = n - u", "dim = n + u"),
        ("F(p, a) for p, a", "F(p, a + 1) for p, a"),
        ("math.lcm(*(x.denominator for x in vals))", "math.gcd(*(x.denominator for x in vals))"),
        ("dot(row[:u], vals) % 1", "0 * dot(row[:u], vals) % 1"),
        ("if any(dot(row, pt) % 1 == 0 for row in tests)", "if any(dot(row, pt) % 1 != 0 for row in tests)"),
        ("dot(row, pt) % 1 == val and", "dot(row, pt) % 1 != val and"),
        ("all(dot(row, d) == 0", "all(dot(row, d) != 0"),
        ("weight = -sum(supers)", "weight = sum(supers)"),
        ("L[dim, layer[4]] += weight", "L[dim, layer[4]] += abs(weight)"),
        ("q**k for (k, d)", "q**(k + 1) for (k, d)"),
        ("if not q % d)", "if q % d)"),
        ("if not d % e:", "if not e % d:"),
        ("F(a, d)", "F(a, d + 1)"),
        ("predicted = 1 + max", "predicted = 2 + max"),
        ("actual = n + 1", "actual = n"),
        ("(-1)**i * math.comb", "math.comb"),
        ("rs * spec.get(k, 0)", "-rs * spec.get(k, 0)"),
        ("F(val, len(G))", "F(val, len(G) + 1)"),
        ("orbits += min(images) == pt", "orbits += images[0] == pt"),
        ("fixed[j] += im == pt", "fixed[j] += im != pt"),
        ("dot(r, pt) % q == 0", "dot(r, pt) % q != 0"),
        ("2 * (g2 - 1)", "g2 - 1"),
        ("q*q - 2*q + g4", "q*q - 2*q + g2"),
        ("math.gcd(q, h) if one", "1 if one"),
        ("q**(a - 1) * math.gcd", "q**a * math.gcd"),
    ]


def mutate():
    path = Path(__file__)
    src = path.read_bytes().decode("ascii")
    core, rest = src.split("\ndef edits():", 1)
    opts = []
    if sys.flags.dont_write_bytecode:
        opts.append("-B")
    if sys.flags.no_site:
        opts.append("-S")
    if sys.flags.optimize:
        opts.append("-" + "O" * sys.flags.optimize)
    flags = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    expected = ",".join(str(int(x)) for x in flags)
    cnt = 0
    with tempfile.TemporaryDirectory() as tmp:
        for i, (a, b) in enumerate(edits(), 1):
            eq(core.count(a), 1, ("edit location", i, a))
            content = core.replace(a, b) + "\ndef edits():" + rest
            eq(sum(l != r for l, r in zip(src.splitlines(), content.splitlines())), 1, "physical difference")
            target = Path(tmp).joinpath("m%02d.py" % i)
            target.write_bytes(content.encode("ascii"))
            compile(content, str(target), "exec")
            child = subprocess.run([sys.executable] + opts + [str(target), "--child", expected],
                                   capture_output=True, timeout=50, check=False)
            eq((child.returncode, child.stdout, child.stderr), (41, b"MATH-REJECT\n", b""), ("mutant", i))
            cnt += 1
    print("physical single-line math rejections", cnt)


def main():
    check(sys.version_info >= (3, 9), "requires Python 3.9+")
    for s in (sys.stdout, sys.stderr):
        s.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:2] == ["--child"]:
        flags = [sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize]
        eq(",".join(str(int(x)) for x in flags), sys.argv[2], "child flags not inherited")
        try:
            suite(True)
        except ArithmeticError:
            print("MATH-REJECT")
            return 41
        return 0
    src = Path(__file__).read_bytes()
    check(src.isascii() and b"\r" not in src and max(map(len, src.splitlines())) <= 115, "source format")
    check(all(not isinstance(x, (ast.Div, ast.Assert)) for x in ast.walk(ast.parse(src))), "source syntax")
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    else:
        eq(sys.argv[1:], [], "options")
        print("fixed/orbit comparisons and ambient points", *suite(False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
