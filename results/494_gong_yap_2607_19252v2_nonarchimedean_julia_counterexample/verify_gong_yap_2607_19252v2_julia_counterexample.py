"""Exact certificates for a square quotient in characteristic three."""
import ast
import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def ck(b, msg):
    if not b:
        raise ValueError("FAIL: " + msg)


def coeff(a):
    v = []
    for _ in range(7):
        v.append(a % 3)
        a //= 3
    return v


def pack(c):
    return sum((x % 3) * 3 ** i for i, x in enumerate(c))


@lru_cache(None)
def add(a, b):
    return pack([x + y for x, y in zip(coeff(a), coeff(b))])


@lru_cache(None)
def neg(a):
    return pack([-x for x in coeff(a)])


@lru_cache(None)
def mul(a, b):
    x, y = coeff(a), coeff(b)
    z = [0] * 13
    for i in range(7):
        for j in range(7):
            z[i + j] += x[i] * y[j]
    for i in range(12, 6, -1):
        z[i - 7] += z[i]
        z[i - 5] -= z[i]
    return pack(z[:7])


@lru_cache(None)
def pw(x, n):
    r = 1
    while n:
        if n % 2:
            r = mul(r, x)
        x = mul(x, x)
        n //= 2
    return r


def rem(f, d):
    a = list(f)
    while len(a) >= len(d):
        c = a[-1]
        for j in range(1, len(d) + 1):
            a[-j] = (a[-j] - c * d[-j]) % 3
        a.pop()
    return a


U = 3
D = {add(i, mul(j, U)) for i, j in itertools.product(range(3), repeat=2)}
H = add(pw(U, 3), neg(U))
C = pw(H, 2)
E = pw(C, 2185)
B = neg(add(1, E))
N = 14


def lin(z):
    return add(z, add(mul(B, pw(z, 3)), mul(E, pw(z, 9))))


def sums(a, b):
    d = dict(a)
    for k, y in b.items():
        d[k] = add(d.get(k, 0), y)
        if not d[k]:
            del d[k]
    return d


def scale(a, c):
    return {k: mul(c, v) for k, v in a.items() if c and v}


def shift(a, s):
    return {k + s: v for k, v in a.items() if k + s < N}


def fr(a, e):
    return {k * e: pw(v, e) for k, v in a.items() if k * e < N}


def ps(a):
    return sums(a, sums(scale(fr(a, 3), B), scale(fr(a, 9), E)))


def inv(a):
    y = shift(a, 1)
    x = y
    for _ in range(4):
        x = sums(y, sums(scale(fr(x, 3), neg(B)), scale(fr(x, 9), neg(E))))
    return x


def pm(a, b):
    d = {}
    for (i, j), x in a.items():
        for (k, l), y in b.items():
            d = sums(d, {(i + k, j + l): mul(x, y)})
    return d


def up(a, i):
    return {(n + i, t): v for (n, t), v in a.items()}


def sub_x2(a):
    return {(2 * i, j): v for (i, j), v in a.items()}


def vp(n, p):
    if not n:
        return 999
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def hull(pairs):
    ans = []
    for x, y in pairs:
        while len(ans) > 1:
            a, b = ans[-2]
            c, d = ans[-1]
            if (d - b) * (x - c) < (y - d) * (c - a):
                break
            ans.pop()
        ans.append((x, y))
    return ans


def mainchecks():
    modulus = [2, 0, 1, 0, 0, 0, 0, 1]
    ck(rem([1, 2, 1], (1, 1)) == [0] and rem([2, 1], (1, 1)) == [1], "division")
    ds = [tuple(c) + (1,) for m in (1, 2, 3) for c in itertools.product(range(3), repeat=m)]
    ck(len(ds) == 39 and all(any(rem(modulus, d)) for d in ds), "irreducible")
    ck(add(pw(U, 7), add(pw(U, 2), 2)) == 0 and len(D) == 9, "field")
    ck(mul(C, E) == 1 and H and B, "linearized coefficient")
    ck({z for z in range(2187) if not lin(z)} == D, "full subspace polynomial kernel")
    ck({a for a in D if {mul(a, d) for d in D} == D} == {1, 2}, "digit scalars")
    span = {add(i, add(mul(j, U), mul(k, pw(U, 2)))) for i, j, k in itertools.product(range(3), repeat=3)}
    ck(len(span) == 27 and mul(B, H) not in span, "obstruction")
    ck(mul(mul(B, H), H) == neg(add(C, 1)), "pole identity")
    for alpha in (1, 2):
        for v in D:
            beta = add(v, neg(mul(B, alpha)))
            ck(add(mul(beta, U), mul(mul(B, alpha), pw(U, 3))) not in D, "two digit obstruction")
    digits = sorted(D)
    vals = {d: [] for d in digits}
    for d in digits:
        x = {0: d} if d else {}
        for n in range(1, 10):
            y = inv(x)
            ck(ps(y) == shift(x, 1), "inverse branch right inverse")
            exp = {n: d, n + 2: neg(mul(B, pw(d, 3)))} if d else {}
            ck({k: v for k, v in y.items() if k <= n + 2} == exp, "two jets")
            vals[d].append(y)
            x = y
    strings = set()
    for i, j, k in itertools.product(digits, repeat=3):
        s = sums({0: i} if i else {}, sums(vals[j][0], vals[k][1]))
        strings.add(tuple(sorted(s.items())))
        ck(set(shift(ps(s), -1)).issubset(range(N)), "no negative exponents")
    ck(len(strings) == 729, "three disjoint generations")
    ck(hull([(0, 1), (1, 0), (3, 0), (9, 0)]) == [(0, 1), (1, 0), (9, 0)], "Newton hull")
    ck(pm({(1, 2): 1}, {(3, -1): 2}) == {(4, 1): 2}, "Laurent product")
    maps = []
    for c in (0, 1):
        a = {(0, -1): 1, (1, -1): B, (4, -1): E}
        if c:
            a[(0, 0)] = c
        f = up(pm(a, a), 1)
        q = {(1, -1): 1, (3, -1): B, (9, -1): E}
        if c:
            q[(1, 0)] = c
        ck(pm(q, q) == sub_x2(f), "exact square semiconjugacy")
        ck(max(i for i, j in f) == 9 and min(i for i, j in f) == 1, "degree and origin")
        maps.append(f)
    f, g = maps
    ck(f[(9, -2)] == g[(9, -2)] and (1, 0) not in f and g[(1, 0)] == 1, "affine exclusion")
    ck({j: v for (i, j), v in g.items() if i == 1} == {-2: 1, -1: 2, 0: 1}, "derivative ratio")
    for n in range(1, 101):
        k = 3 ** vp(n, 3)
        ck((2 * n // k) % 3 != 0, "least positive term at unit multiplier")
    for m in (1, 2, 3, 4):
        r = 5 ** m
        for c in (0, 1):
            hist = [0] * r
            for x in range(5 * r):
                z = (x ** 5 - x) // 5 - c * x ** 2
                hist[z % r] += 1
                for h in (5, 25):
                    y = x + h
                    w = (y ** 5 - y) // 5 - c * y ** 2
                    ck(vp(w - z, 5) == vp(h, 5) - 1, "mixed-characteristic disk slope")
            ck(hist == [5] * r, "five mixed-characteristic inverse disks")
    residues = {0}
    for m in range(6):
        r = 5 ** m
        nxt = set()
        for x in range(5 * r):
            if (x * x - 1) % 5 == 0 and ((x * x - 1) // 5) % r in residues:
                nxt.add(x)
        ck(len(nxt) == 2 ** (m + 1), "tame binary levels")
        for y in residues:
            lifts = [x for x in nxt if ((x * x - 1) // 5) % r == y]
            ck(len(lifts) == 2 and {x % 5 for x in lifts} == {1, 4}, "tame binary inverse fiber")
        residues = nxt
    print("F3^7 degree=7 divisors=39 roots=9 digit-scalars=2 quotient-affines=1")
    print("inverse-jets=81 cylinders=729 Newton-lengths=1,8 quotient-degree=9 mixed-Q5-levels=4 tame-Q5-levels=6")


MUT = [
    ('v.append(a % 3)', 'v.append(a % 2)'),
    ('a //= 3', 'a //= 4'),
    ('(x % 3) * 3 ** i', '(x % 3) * 4 ** i'),
    ('pack([x + y', 'pack([x - y'),
    ('pack([-x for', 'pack([x for'),
    ('z[i + j] += x[i] * y[j]', 'z[i + j] += x[i] + y[j]'),
    ('z[i - 7] += z[i]', 'z[i - 7] -= z[i]'),
    ('z[i - 5] -= z[i]', 'z[i - 5] += z[i]'),
    ('return pack(z[:7])', 'return pack(z[:6])'),
    ('r = mul(r, x)', 'r = add(r, x)'),
    ('x = mul(x, x)', 'x = add(x, x)'),
    ('a[-j] - c * d[-j]', 'a[-j] + c * d[-j]'),
    ('U = 3', 'U = 1'),
    ('add(i, mul(j, U))', 'add(i, mul(j, 1))'),
    ('H = add(pw(U, 3), neg(U))', 'H = add(pw(U, 3), U)'),
    ('C = pw(H, 2)', 'C = pw(H, 3)'),
    ('E = pw(C, 2185)', 'E = pw(C, 2184)'),
    ('B = neg(add(1, E))', 'B = add(1, E)'),
    ('mul(B, pw(z, 3))', 'mul(B, pw(z, 2))'),
    ('mul(E, pw(z, 9))', 'mul(E, pw(z, 8))'),
    ('d[k] = add(d.get(k, 0), y)', 'd[k] = add(d.get(k, 0), neg(y))'),
    ('k: mul(c, v)', 'k: add(c, v)'),
    ('k + s: v for k', 'k - s: v for k'),
    ('k * e: pw(v, e)', 'k * e: pw(v, 1)'),
    ('scale(fr(a, 3), B)', 'scale(fr(a, 3), E)'),
    ('scale(fr(a, 9), E)', 'scale(fr(a, 9), B)'),
    ('y = shift(a, 1)', 'y = shift(a, 2)'),
    ('scale(fr(x, 3), neg(B))', 'scale(fr(x, 3), B)'),
    ('scale(fr(x, 9), neg(E))', 'scale(fr(x, 9), E)'),
    ('{(i + k, j + l): mul(x, y)}', '{(i + k, j - l): mul(x, y)}'),
    ('(n + i, t): v', '(n - i, t): v'),
    ('(2 * i, j): v', '(3 * i, j): v'),
    ('v += 1', 'v += 2'),
    ('(d - b) * (x - c) <', '(d - b) * (x - c) >'),
    ('modulus = [2, 0, 1', 'modulus = [0, 0, 1'),
    ('n + 2: neg(mul(B, pw(d, 3)))', 'n + 2: mul(B, pw(d, 3))'),
    ('vals[k][1]', 'vals[k][0]'),
    ('[(0, 1), (1, 0), (3, 0), (9, 0)]', '[(0, 1), (1, 0), (3, -2), (9, 0)]'),
    ('(4, -1): E', '(3, -1): E'),
    ('q[(1, 0)] = c', 'q[(1, 0)] = neg(c)'),
    ('f = up(pm(a, a), 1)', 'f = up(pm(a, a), 2)'),
    ('z = (x ** 5 - x) // 5', 'z = (x ** 5 - x) // 4'),
]


def verify_format(s):
    ck(s.isascii() and "\r" not in s and s.endswith("\n") and not s.startswith("#!"), "ASCII LF")
    ck(max(map(len, s.splitlines())) <= 115, "line length")
    tree = ast.parse(s)
    for a in ast.walk(tree):
        ck(not isinstance(a, (ast.Div, ast.Assert)), "forbidden syntax")
        ck(not isinstance(a, ast.Constant) or not isinstance(a.value, float), "no float")


def mutate():
    s = Path(__file__).read_bytes().decode("ascii")
    verify_format(s)
    code, sep, fixtures = s.partition("\nMUT = [")
    with tempfile.TemporaryDirectory() as d:
        for number, (old, new) in enumerate(MUT):
            ck(code.count(old) == 1, "ambiguous mutation " + old)
            src = code.replace(old, new, 1) + sep + fixtures
            ck(sum(x != y for x, y in zip(s.splitlines(), src.splitlines())) == 1, "physical")
            verify_format(src)
            p = Path(d).joinpath("m%02d.py" % number)
            p.write_bytes(src.encode("ascii"))
            for opt in ([], ["-O"]):
                run = subprocess.run([sys.executable, "-B", "-S"] + opt + [str(p), "--child"],
                                     stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=35)
                ck(run.returncode == 19 and not run.stderr, "survived or crashed: " + str(number))
    print("physical single-line mutants rejected in normal and optimized modes:", len(MUT))


if __name__ == "__main__":
    if sys.argv[1:] == ["--child"]:
        try:
            mainchecks()
        except ValueError as exc:
            if str(exc).startswith("FAIL: "):
                sys.exit(19)
            raise
    else:
        mainchecks()
        if sys.argv[1:] == ["--mutations"]:
            mutate()
