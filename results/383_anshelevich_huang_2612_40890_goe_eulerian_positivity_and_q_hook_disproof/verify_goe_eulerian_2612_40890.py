"""Exact arithmetic audit of GOE Eulerian numbers and doubled-diagram hook quotients."""
import ast
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from itertools import permutations
from math import comb, factorial as fac, prod
from pathlib import Path


def ck(condition, label):
    if not condition:
        raise SystemExit("CHECK " + label)


def v(z, p):
    z = abs(z)
    ck(z > 0 and p > 1, "valuation domain")
    ans = 0
    while z % p == 0:
        ans += 1
        z //= p
    return ans


def vf(z, p):
    return v(z.numerator, p) - v(z.denominator, p)


def base(n, j, x):
    return prod(x + 2 * k for k in range(1, n - j)) * prod(x - k for k in range(1, j + 1))


def interpolate(n, fn):
    row = []
    for i in range(n):
        x = i + 1
        d = base(n, i, x)
        row.append(F(fn(x) - sum(b * base(n, j, x) for j, b in enumerate(row)), d))
    return row


def norm(n, j):
    return prod(range(1, 2 * n, 2)) * 2 ** (n - 1 - j)


def tpos(n, j, r):
    c = n - j
    a = r - 1
    b = j + 1 - r
    d = fac(a) * fac(b) * prod(r + 2 * k for k in range(1, c + 1))
    return F((-1) ** b * r ** (n - 1) * (n + c + 1) * norm(n, j), d)


def tneg(n, j, m):
    c = n - j
    x = -2 * m
    d = prod(x + 2 * k for k in range(1, c + 1) if k != m)
    d *= prod(x - l for l in range(1, j + 2))
    return F(-x ** (n - 1) * (n + c + 1) * norm(n, j), d)


def advance(old):
    n = len(old) + 1
    row = [0] * n
    for j, x in enumerate(old):
        z = F(2 * (2 * n - 1) * x, 2 * n - 1 - j)
        ck(z.denominator == 1, "integral insertion")
        row[j] += (j + 1) * z
        row[j + 1] += (n - 1 - j) * z
    return row


def permrow(n):
    row = [0] * n
    for z in permutations(range(1, n + 1)):
        wt = F(1)
        for w in range(2, n + 1):
            sub = [a for a in z if a < w]
            d = sum(l > r for l, r in zip(sub, sub[1:]))
            wt *= F(2 * (2 * w - 1), 2 * w - 1 - d)
        row[sum(l > r for l, r in zip(z, z[1:]))] += wt
    return row


def trim(a):
    while a and not a[-1]:
        a.pop()
    return a


def primitive(a):
    if not a:
        return []
    den = math.lcm(*(F(x).denominator for x in a))
    z = [int(x * den) for x in a]
    g = math.gcd(*z)
    return [i // g for i in z]


def remainder(f, g):
    a = list(f)
    while len(a) >= len(g):
        s = F(a[-1], g[-1])
        j = len(a) - len(g)
        for i, x in enumerate(g):
            a[i + j] -= x * s
        trim(a)
    return primitive([-x for x in a])


def changes(z):
    t = [i for i in z if i]
    return sum(a * b < 0 for a, b in zip(t, t[1:]))


def negative_roots(row):
    seq = [primitive(row), primitive([j * row[j] for j in range(1, len(row))])]
    while len(seq[-1]) > 1:
        g = remainder(seq[-2], seq[-1])
        if not g:
            break
        seq.append(g)
    ck(len(seq[-1]) == 1 and row[0] != 0, "squarefree nonzero")
    return changes([a[-1] * (-1) ** (len(a) - 1) for a in seq]) - changes([a[0] for a in seq])


def coefficients():
    ck(negative_roots([-1, 1]) == 0 and negative_roots([-2, 1, 1]) == 1, "mixed sign root controls")
    old = [1]
    for n in range(1, 15):
        p = interpolate(n, lambda x: x ** (n - 1))
        row = [z * norm(n, j) for j, z in enumerate(p)]
        ck(sum(p) == 1 and all(z > 0 and z.denominator == 1 for z in row), "probability and integrality")
        ck(sum(row) == n ** n, "row sum")
        ck(sum(2 ** (j + 1) * a for j, a in enumerate(row)) == fac(2 * n) // fac(n), "weighted sum")
        ck(row[0] == 2 ** (n - 1) and row[-1] == comb(2 * n, n) // (n + 1), "endpoints")
        if n >= 2:
            ck(row[1] == n * (comb(2 * n - 1, n) - 2 ** (n - 1)), "near left")
            t = F(6 * comb(2 * n, n) * 2 ** n, (n + 1) * (n + 2))
            ck(row[-2] == t - (n + 3) * row[-1], "near right")
            ck(row == advance(old), "recurrence")
            ck(negative_roots(row) == n - 1, "sturm")
        if n <= 6:
            ck(row == permrow(n), "weighted permutations")
        for j, y in enumerate(row):
            plus = [tpos(n, j, r) for r in range(1, j + 2)]
            minus = [tneg(n, j, m) for m in range(1, n - j + 1)]
            ck(sum(plus) == y and sum(minus) == y, "residue sums")
            for t in plus:
                den = t.denominator
                ck(den & (den - 1) == 0, "all odd valuations")
            ck(all(vf(t, 2) >= 0 for t in minus), "negative pole valuations")
            z = F(2 * (2 * n + 1), 2 * n + 1 - j)
            ck((z * y).denominator == 1, "stronger divisibility")
            for x in plus:
                u = (z * x).denominator
                ck(not u & (u - 1), "strong odd local")
            ck(all(vf(z * x, 2) >= 0 for x in minus), "strong two local")
        old = row


def parts(n, cap):
    if n == 0:
        yield ()
    for a in range(min(n, cap), 0, -1):
        for tail in parts(n - a, a):
            yield (a,) + tail


def factors(lam, k):
    n = sum(lam)
    width = [2 * z for z in lam]
    num = list(range(1, n + 1)) + [2 * k + 2 * j - i for i, a in enumerate(lam) for j in range(a)]
    den = [a - j + sum(b > j for b in width[i + 1:]) for i, a in enumerate(width) for j in range(a)]
    return num, den


def alternative(lam, k):
    # Independent row factorial formula, via the shifted row lengths of the doubled shape.
    m = len(lam)
    u = [2 * a + m - i - 1 for i, a in enumerate(lam)]
    num = fac(sum(lam)) * prod(x - y for i, x in enumerate(u) for y in u[i + 1:])
    den = prod(fac(x) for x in u)
    for i, a in enumerate(lam, 1):
        for j in range(1, a + 1):
            num *= 2 * k + 2 * (j - 1) - (i - 1)
    return F(num, den)


def expo(a, b, d):
    return sum(x % d == 0 for x in a) - sum(x % d == 0 for x in b)


def qpoly(a, b):
    # Multiply (1-q^d)'s in numerator; divide exactly by individual factors for a polynomial quotient.
    z = [1]
    for m in a:
        nxt = z + [0] * m
        for i, x in enumerate(z):
            nxt[i + m] -= x
        z = nxt
    for m in b:
        top = len(z) - 1 - m
        ck(top >= 0, "polynomial degrees")
        for i in range(len(z) - m):
            z[i + m] += z[i]
        ck(not any(z[top + 1:]), "exact polynomial division")
        z = z[:top + 1]
    return z


def refined(lam, den):
    n = sum(lam)
    contents = [2 * j - i for i, a in enumerate(lam) for j in range(a) if (i, j) != (0, 0)]
    z = interpolate(n, lambda x: prod(x + y for y in contents))
    return [F(fac(2 * n) * 2 ** (n - 1 - j), prod(den)) * x for j, x in enumerate(z)]


BAD9 = {(6, 3): 2658936, (6, 2, 1): 20093184, (5, 4): 2607579,
        (5, 2, 2): 33860736, (4, 4, 1): 18305056, (4, 3, 2): 82884384}
BAD12 = {(8, 4): 1660273200, (8, 3, 1): 27929088000, (7, 5): 2299785840,
         (7, 3, 2): 170440433280, (6, 5, 1): 64173928320, (6, 4, 2): 357622200000}


def census():
    counts = (1, 2, 3, 5, 7, 11, 15, 22, 30, 42, 56, 77)
    for n, count in enumerate(counts, 1):
        shapes = list(parts(n, n))
        ck(len(set(shapes)) == len(shapes) == count and all(sum(s) == n for s in shapes), "partition count")
        for k in (n, n + 1):
            got = {}
            total = 0
            for lam in shapes:
                a, b = factors(lam, k)
                x = F(prod(a), prod(b))
                ck(x == alternative(lam, k), "hook formula")
                total += x
                pole = [d for d in range(2, max(b) + 1) if expo(a, b, d) < 0]
                ck(bool(pole) == (x.denominator != 1), "census pole equivalence")
                if pole:
                    ck(pole == [x.denominator] and expo(a, b, pole[0]) == -1, "simple pole")
                    got[lam] = x
                else:
                    poly = qpoly(a, b)
                    ck(poly == poly[::-1] and min(poly) >= 0 and sum(poly) == x, "coefficient census")
                    if (lam, k) == ((2, 1), 3):
                        ck(poly == [1, 1, 2, 1, 3, 2, 3, 1, 2, 1, 1], "published q example")
                if k == n:
                    zz = refined(lam, b)
                    ck(sum(zz) == x and min(zz) >= 0, "shape refinement")
                    if lam == (6, 3):
                        ck(zz[2] == F(1476552, 5) and zz[3] == F(753984, 5), "refined witness")
            ck(total == k ** n, "partition row sum")
            want = {}
            if (n, k) == (9, 9):
                want = {s: F(a, 5) for s, a in BAD9.items()}
            if n == 12:
                nums = (739089360, 12182860800, 1012345920, 72240284160, 27333339840, 149674800000)
                vals = zip(BAD12, nums) if k == n else BAD12.items()
                want = {s: F(a, 7) for s, a in vals}
            ck(got == want, "complete exception set")
    ck(sum(counts[:9]) == 96 and sum(counts) == 271, "nonempty count")


def family():
    for p in (5, 7, 11, 13, 17, 19):
        m = (p + 1) // 2
        n = 3 * m
        # Two local periods: includes values with an exceptional extra scalar power.
        for k in list(range(n, n + 2 * p)) + list(range(p * p - p, p * p + p)):
            a, b = factors((2 * m, m), k)
            ck(v(prod(b), p) == 3, "hook valuation")
            bad = (k % p) > m
            ck(expo(a, b, p) == -int(bad), "residue class criterion")
            if bad:
                ck(vf(F(prod(a), prod(b)), p) == -1 + v(k // p + 1, p), "bad class scalar")
            if k == n or (k == n + 1 and p >= 7):
                ck(vf(F(prod(a), prod(b)), p) == -1, "infinite family samples")
            if (p, k) == (5, 10):
                ck(vf(F(prod(a), prod(b)), p) == 0, "five boundary")
            if p == 19 and k in (30, 31):
                val = F(prod(a), prod(b))
                want_num = 3252274208259602398709760 if k == 30 else 7257900069279903658137600
                ck(val == F(want_num, 323), "multi-prime denominator 323")


def gate(src):
    raw = src.read_bytes()
    ck(raw.isascii() and raw.endswith(b"\n") and b"\r" not in raw and not raw.startswith(b"#!"), "ASCII LF")
    ck(max(map(len, raw.splitlines())) <= 115, "line width")
    nd = list(ast.walk(ast.parse(raw)))
    ck(not any(isinstance(x, (ast.Assert, ast.Div)) for x in nd), "forbidden syntax")
    vals = [x.value for x in nd if isinstance(x, ast.Constant)]
    bad_t = ("fl" + "oat", "complex")
    ck(not any(type(x).__name__ in bad_t for x in vals), "inexact literal")


MUTATIONS = [
    ("x + 2 * k for k in range(1, n - j)", "x + 3 * k for k in range(1, n - j)"),
    ("2 ** (n - 1 - j)\n\n\ndef tpos", "3 ** (n - 1 - j)\n\n\ndef tpos"),
    ("(-1) ** b * r", "1 ** b * r"),
    ("(n + c + 1) * norm(n, j), d)\n\n\ndef tneg", "(n + c + 2) * norm(n, j), d)\n\n\ndef tneg"),
    ("r ** (n - 1)", "r ** n"),
    ("-x ** (n - 1)", "x ** (n - 1)"),
    ("if k != m)", "if k != m and k != m + 1)"),
    ("row[j] += (j + 1)", "row[j] += (j + 2)"),
    ("row[j + 1] += (n - 1 - j)", "row[j + 1] += (n - j)"),
    ("2 * w - 1 - d)", "2 * w - 1 + d)"),
    ("return primitive([-x for x in a])", "return primitive([x for x in a])"),
    ("- changes([a[0] for a in seq])", "+ changes([a[0] for a in seq])"),
    ("2 * k + 2 * j - i for i", "2 * k + 2 * j + i for i"),
    ("sum(b > j for b in width", "sum(b >= j for b in width"),
    ("2 * (j - 1) - (i - 1)", "2 * (j - 1) + (i - 1)"),
    ("nxt[i + m] -= x", "nxt[i + m] += x"),
    ("contents = [2 * j - i", "contents = [2 * j + i"),
    ("bad = (k % p) > m", "bad = (k % p) >= m"),
    ("return ans\n", "return ans + 1\n"),
    ("if n == 0:\n        yield ()", "if n == 0:\n        return"),
]


def mutations(src):
    body, tail = src.read_text(encoding="ascii").split("\nMUTATIONS = ", 1)
    with tempfile.TemporaryDirectory() as d:
        for i, (old, new) in enumerate(MUTATIONS):
            ck(body.count(old) == 1 and old != new, "mutation anchor " + str(i))
            dst = Path(d, "mutation_%02d.py" % i)
            dst.write_bytes((body.replace(old, new) + "\nMUTATIONS = " + tail).encode("ascii"))
            for mode in ([], ["-O"]):
                result = subprocess.run([sys.executable, "-B", "-S"] + mode + [str(dst)], capture_output=True)
                ck(result.returncode == 1 and result.stderr.startswith(b"CHECK "), "survived %d %s" % (i, mode))
                cosmetic = (b"CHECK line width", b"CHECK ASCII LF")
                ck(result.stderr.splitlines()[0] not in cosmetic, "cosmetic failure")
    print("physical source substitutions: %d; rejected in each of -B -S and -B -S -O" % len(MUTATIONS))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    path = Path(__file__)
    gate(path)
    coefficients()
    census()
    family()
    print("OK: 105 coefficients; 2 local sums; integral insertion; Sturm n=2..14")
    print("OK: 271 shapes at two k; hook/cyclotomic/coefficient/refinement census; six primes")
    if sys.argv[1:] == ["--mutate"]:
        mutations(path)
    else:
        ck(not sys.argv[1:], "unknown option")


if __name__ == "__main__":
    main()
