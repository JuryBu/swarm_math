"""Exact finite controls for integer-colour fusion and its probability laws."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path
import subprocess
import sys
import tempfile


for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def same(a, b, label):
    if a != b:
        raise Mismatch(label)


def bar(x):
    return tuple(-i for i in reversed(x))  # M01


def fusion(x, y):
    """Banica--Vergnioux: sum over cancelled dual overlaps."""
    out = Counter()
    for j in range(min(len(x), len(y)) + 1):
        n = len(x) - j
        if bar(x[n:]) != y[:j]:  # M02
            continue
        a, b = x[:n], y[j:]
        out[a + b] += 1  # M03
        if a and b:
            out[a[:-1] + (a[-1] + b[0],) + b[1:]] += 1  # M04
    return out


def append(v, r):
    out = Counter({v + (r,): 1})  # M05
    if v:
        out[v[:-1] + (v[-1] + r,)] += 1  # M06
        if v[-1] == -r:  # M07
            out[v[:-1]] += 1  # M08
    return out


def linear_append(a, r):
    out = Counter()
    for w, c in a.items():
        for v, d in append(w, r).items():
            out[v] += c * d
    return out


@lru_cache(None)
def rec(x, y):
    if not y:
        return Counter({x: 1})
    v, r = y[:-1], y[-1]
    z = linear_append(rec(x, v), r)
    if v:
        z.subtract(rec(x, v[:-1] + (v[-1] + r,)))
        if v[-1] + r == 0:
            z.subtract(rec(x, v[:-1]))
    return Counter({w: c for w, c in z.items() if c})


def mul(a, b):
    v = [0] * (len(a) + len(b) - 1)
    for i, s in enumerate(a):
        for j, t in enumerate(b):
            v[i + j] += s * t  # M09
    return tuple(v)


@lru_cache(None)
def cheb(k):
    if k == 0:
        return (1,)  # M10
    if k == 1:
        return (0, 1)  # M11
    a, b = (0,) + cheb(k - 1), cheb(k - 2)
    return tuple(x - (b[i] if i < len(b) else 0) for i, x in enumerate(a))  # M12


def runs(w):
    v, n = [], 0
    for r in w:
        n += 1  # M13
        if r != 0:  # M14
            v.append(n)
            n = 0
        n += 1  # M15
    if n:
        v.append(n)
    return tuple(v)


@lru_cache(None)
def poly(w):
    v = (1,)
    for n in runs(w):
        v = mul(v, cheb(n))
    same(any(v[1::2]), False, "even-polynomial")
    return v[::2]  # M16


def spec(p, n):
    d = sum(c * n ** i for i, c in enumerate(p))  # M17
    j = sum(i * c * n ** (i - 1) for i, c in enumerate(p) if i)  # M18
    same(d > 0, True, "positive-dimension")
    return d, F(j, d)  # M19


def colour_set(m):
    return tuple(j for j in range(-m, m + 1) if j)  # M20


def raw_power(w):
    a = Counter({(): 1})
    for r in w:
        a = linear_append(a, r)
    return a


def mean_power(ws, k):
    a = Counter()
    for w in product(ws, repeat=k):
        a.update(raw_power(w))
    return {w: F(c, len(ws) ** k) for w, c in a.items()}  # M21


def symbolic(a, n):
    """Map exact rate l to coefficient of exp(-lt); zero time is not assumed."""
    v = Counter()
    for w, c in a.items():
        d, l = spec(poly(w), n)
        v[l] += c * d  # M22
    return v


def generic(w):
    return len(set(prefixes(w))) == len(w) + 1  # M23


def prefixes(w):
    t, seq = 0, [0]
    for r in w:
        t += r
        seq.append(t)
    return seq


def partitions(w):
    a = Counter()
    for m in range(1 << (len(w) - 1)):
        blocks, s = [], w[0]
        for i, r in enumerate(w[1:]):
            if m & (1 << i):
                blocks.append(s)
                s = r
            else:
                s += r  # M24
        a[tuple(blocks + [s])] += 1  # M25
    return a


def atoms(n, z):
    # z = exp(-t/(N(N-1))). Rational specializations need no transcendental arithmetic.
    a = n * z ** (n - 1)  # M26
    b = (n - 1) * z ** n  # M27
    v = 1 + b  # M28
    return v, F(a, v)  # M29


def tv(a, b):
    return F(sum(abs(a.get(k, 0) - b.get(k, 0)) for k in set(a) | set(b)), 2)  # M30


def envelope(y):
    return F(y, 1 + y)  # M31


def confirm():
    same(bar((-2, 0, 3)), (-3, 0, 2), "dual")
    words = [w for k in range(3) for w in product((-1, 0, 1), repeat=k)]
    for x, y in product(words, repeat=2):
        same(fusion(x, y), rec(x, y), "fusion")
        same(fusion(bar(x), y).get((), 0), int(x == y), "Haar-Gram")
    same(fusion((1,), (2,)) == fusion((2,), (1,)), False, "noncommuting-colours")
    same(cheb(0), (1,), "P0")
    same(cheb(1), (0, 1), "P1")
    for k in range(2, 9):
        ref = [0] * (k + 1)
        for j in range(k // 2 + 1):
            ref[k - 2 * j] = (-1) ** j * comb(k - j, j)
        same(cheb(k), tuple(ref), "Chebyshev")
    same(runs((0, 1, 0, -1)), (3, 4, 1), "a-runs")
    same(poly((1, 0, 1)), (0, 1, -3, 1), "zero-interior")
    same(poly((0,)), (-1, 1), "zero-letter")
    for n in (4, 5, 7):
        same(spec(poly(()), n), (1, 0), "vacuum")
        for w in words:
            rate = spec(poly(w), n)
            if w and all(w):
                k = len(w)
                same(rate, (n * (n - 1) ** (k - 1), F(1, n) + F(k - 1, n - 1)), "generic-spectrum")
        for x, y in product(words, repeat=2):
            p = mul(poly(x), poly(y))
            q = [0] * len(p)
            for w, c in fusion(x, y).items():
                for j, b in enumerate(poly(w)):
                    q[j] += c * b
            same(tuple(q), p, "quotient-homomorphism")
    same(colour_set(2), (-2, -1, 1, 2), "window")
    for m in (1, 2, 3):
        ws, L = colour_set(m), 2 * m
        for k in range(1, 5):
            a = mean_power(ws, k)
            if k == 1:
                same(a.get((), 0), 0, "Haar-first")
            if k == 2:
                same(a.get((), 0), F(1, L), "Haar-second")
            if k == 3:
                same(a.get((), 0), F(3 * m * (m - 1), L ** 3), "Haar-third")
            for n in (4, 7):
                sp = symbolic(a, n)
                same(sum(sp.values()), n ** k, "counit-moment")
                if k == 1:
                    same(sp, {F(1, n): n}, "Brownian-first")
                if k == 2:
                    ref = {F(1, n) + F(1, n - 1): n * (n - 1), F(1, n): F(n * (L - 1), L)}
                    ref.update({F(1, n - 1): F(n - 1, L), F(0): F(1, L)})
                    same(sp, {s: v for s, v in ref.items() if v}, "Brownian-second")
                if k == 3:
                    h3 = F(3 * m * (m - 1), L ** 3)
                    r1, r0, r2 = F(1, n), F(1, n - 1), F(1, n - 2)
                    ref = Counter()
                    ref[r1 + 2 * r0] += n * (n - 1) ** 2
                    ref[r1 + r0] += F(2 * (L - 1) * n * (n - 1), L)
                    ref[r1 + r2] += F(2 * n * (n - 2), L)
                    ref[r1] += (1 - h3 + F(2, L)) * n
                    ref[r0] += h3 * (n - 1)
                    ref[F(0)] += h3
                    same(sp, {s: v for s, v in ref.items() if v}, "Brownian-third")
        for r, s in product(ws, repeat=2):
            same(fusion((-r,), (s,)).get((), 0), int(r == s), "one-letter-orthogonality")
    for k in range(1, 6):
        bad = 0
        for w in product((-2, -1, 1, 2), repeat=k):
            good = all(sum(w[i:j]) for i in range(k) for j in range(i + 1, k + 1))
            same(generic(w), good, "generic")
            if not good:
                bad += 1
                continue
            a = raw_power(w)
            same(a, partitions(w), "all-interval-partitions")
            for j in range(1, k + 1):
                same(sum(d for v, d in a.items() if len(v) == j), comb(k - 1, j - 1), "binomial")
        same(2 * bad <= k * (k + 1) * 4 ** (k - 1), True, "exception-count")
    for n, z in product((4, 5, 9), (F(1), F(1, 2), F(3, 4))):
        v, p = atoms(n, z)
        mu, nu = {0: 1 - p, v: p}, {0: F(1)}
        same(0 < p <= 1 and 1 <= v <= n, True, "probability")
        same(tv(mu, nu), p, "test-law-TV")
        for k in range(1, 6):
            a = raw_power(tuple(range(1, k + 1)))
            e = F(0)
            for l, d in symbolic(a, n).items():
                power = l * n * (n - 1)
                same(power.denominator, 1, "integral-specialization")
                e += d * z ** power.numerator
            same(p * v ** k, e, "two-atom-moment")
    for y in (F(1, 4), F(1), F(7, 3)):
        p = envelope(y)
        same(p * (1 + y), y, "time-window-weight")
        same(tv({0: 1 - p, 1 + y: p}, {0: 1}), p, "limit-pair")
    return True


CHANGES = (
    "return tuple(-i for i in x)",
    "if x[n:] != y[:j]:",
    "out[a + b] += 2",
    "out[a[:-1] + (a[-1] - b[0],) + b[1:]] += 1",
    "out = Counter({(r,) + v: 1})",
    "out[v[:-1] + (v[-1] - r,)] += 1",
    "if v[-1] == r:",
    "out[v[:-1]] += 2",
    "v[i + j] -= s * t",
    "return (2,)",
    "return (1, 1)",
    "return tuple(x + (b[i] if i < len(b) else 0) for i, x in enumerate(a))",
    "n += 2",
    "if r == 0:",
    "n += 2",
    "return v",
    "d = 1 + sum(c * n ** i for i, c in enumerate(p))",
    "j = sum(c * n ** (i - 1) for i, c in enumerate(p) if i)",
    "return d, F(j, d + 1)",
    "return tuple(range(-m, m + 1))",
    "return {w: F(c, len(ws) ** (k + 1)) for w, c in a.items()}",
    "v[l] += c",
    "return len(set(prefixes(w))) == len(w)",
    "s -= r",
    "a[tuple(blocks + [s])] += 2",
    "a = n * z ** n",
    "b = (n - 1) * z ** (n - 1)",
    "v = 2 + b",
    "return v, F(a, 1 + v)",
    "return sum(abs(a.get(k, 0) - b.get(k, 0)) for k in set(a) | set(b))",
    "return F(y, 2 + y)",
)


def mutate():
    src = Path(__file__).read_bytes().decode("ascii").splitlines()
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp).joinpath("changed.py")
        for k, new in enumerate(CHANGES, 1):
            lines = src[:]
            ix = [i for i, s in enumerate(src) if s.endswith("  # M%02d" % k)]
            same(len(ix), 1, "mutation-site")
            i = ix[0]
            lines[i] = lines[i][:len(lines[i]) - len(lines[i].lstrip())] + new
            same(sum(a != b for a, b in zip(src, lines)), 1, "single-site")
            path.write_bytes(("\n".join(lines) + "\n").encode("ascii"))
            args = [sys.executable, "-B", "-S"] + ["-O"] * sys.flags.optimize
            proc = subprocess.run(args + [str(path), "--child"], capture_output=True)
            same(proc.returncode, 19, "mutant-exit-%02d" % k)
            same(proc.stderr, b"", "mutant-stderr")
            same(proc.stdout.startswith(b"REJECT "), True, "mutant-semantics")
    return len(CHANGES)


def main():
    try:
        confirm()
        if sys.argv[1:] == ["--child"]:
            print("survived")
            return 0
        count = mutate()
        print("PASS fusion=169 Gram=169 ranks=4,5,7 Haar/Brownian moments exact")
        print("PASS generic tuples through length 5; two-point laws and logistic bound")
        print("PASS physical semantic mutations=%d" % count)
    except Mismatch as error:
        print("REJECT %s" % error)
        return 19
    return 0


if __name__ == "__main__":
    sys.exit(main())
