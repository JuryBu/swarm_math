"""Exact finite-field checks for the binomial extraction theorem. Python 3.9+."""
import argparse
from functools import lru_cache
import hashlib
from math import comb, factorial
from pathlib import Path
import subprocess
import sys
import tempfile


def ck(test, label):
    if not test:
        raise ValueError(label)


def cf(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def eps(p, b, c):
    return int(b < 2 * c - 1) + int(b < 2 * c - 2 - p)


def cut(p, b, m):
    return int(b <= 2 * m) + int(b <= 2 * m - (p - 1))


def known(p, b, c, m):
    if b >= 2 * c - 3:
        return True
    if b >= 2 * c - 2 - p:
        return 2 * m < b or m >= b
    if b >= 2 * c - 4 - p:
        return 2 * m < b or m >= b
    return 2 * m < b or (m >= b and 2 * m <= p + b - 2)


@lru_cache(None)
def digits(p):
    return [[cf(i, j) % p for j in range(p)] for i in range(p)]


def lc(n, k, p):
    if k < 0:
        return 0
    d = digits(p)
    return d[n % p][k % p] * d[n // p % p][k // p % p] % p


@lru_cache(None)
def weights(p, c, m, e):
    w = []
    for i in range(1, m + 2):
        row = []
        for j in range(e, c):
            a = c - m - j
            if a > 0:
                t = (-1) ** (i + 1) * cf(i + a - 2, a - 1) * cf(m + a, i + a - 1)
            else:
                t = int(j == c - m + i - 1)
            row.append(t % p)
        w.append(row)
    return w


def raw(p, b, c, m):
    s = b + c * (p - 1)
    e = cut(p, b, m)
    w = weights(p, c, m, e)
    cols = []
    for l in range(m + 1):
        cols.append([lc(s - l, b - m + j * (p - 1), p) for j in range(e, c)])
    return [[sum(x * y for x, y in zip(row, col)) % p for col in cols] for row in w]


def eliminate(A, p):
    a = [row[:] for row in A]
    n, k, d = len(a), 0, 1
    for j in range(n):
        idx = next((i for i in range(k, n) if a[i][j]), None)
        if idx is None:
            continue
        if k != idx:
            a[k], a[idx] = a[idx], a[k]
            d = -d
        u = a[k][j]
        d = d * u % p
        iv = pow(u, -1, p)
        for i in range(k + 1, n):
            t = a[i][j] * iv % p
            if t:
                a[i][j:] = [(x - t * y) % p for x, y in zip(a[i][j:], a[k][j:])]
        k += 1
    return k, (d % p if k == n else 0)


def prod(xs, p):
    value = 1
    for x in xs:
        value = value * x % p
    return value


def formula(p, h, C, m):
    nodes = [C - 1] + [i for i in range(m + 1) if i != h - 1]
    vand = prod((v - u for j, v in enumerate(nodes) for u in nodes[:j]), p)
    denom = prod((factorial(i) for i in range(m + 1)), p)
    low = prod((comb(C, a) for a in range(1, h)), p)
    high = prod((comb(C - 1, a) for a in range(h, m + 1)), p)
    sign = (-1) ** (h + 1)
    return sign * comb(C - 1, h) * low * high * vand * pow(denom, -1, p) % p


def fold(p, h, C, P):
    m = len(P) - 1
    n = h + C * (p - 1)
    D = p + h - C
    direct = [sum(t * lc(n, h + j * (p - 1) - i, p) for i, t in enumerate(P)) % p for j in range(1, C)]
    jet = [sum(t * cf(j, a) for j, t in enumerate(direct, 1)) % p for a in range(m + 1)]
    B = lambda v: sum(t * cf((h - 1 - v) % p, i) for i, t in enumerate(P)) % p
    U = B(C - 1)
    L = sum(t * cf(D, h - i) for i, t in enumerate(P)) % p
    Z = lambda j: B(j) - U
    predicted = [Z(-1) - L]
    for a in range(1, m + 1):
        if a < h:
            z = cf(C, a) * Z(a - 1)
        elif a == h:
            z = cf(C, h) * Z(h - 1) + cf(C - 1, h) * B(h)
        else:
            z = cf(C - 1, a) * Z(a) + cf(C - 1, a - 1) * Z(a - 1)
        predicted.append(z)
    ck(jet == [z % p for z in predicted], "folded Hasse jets")
    alt = sum((-1) ** k * cf(C, k) * B(k - 1) for k in range(h + 1))
    ck(L == alt % p, "low endpoint")


def slow(p, b, c, m):
    r = b + c * (p - 1) + p ** 2 * (p - 1)
    e = cut(p, b, m)
    base = list(range(c - m, c + 1))
    def lag(j, i):
        num = prod((j - k for k in base if k != i), p)
        den = prod((i - k for k in base if k != i), p)
        return num * pow(den, -1, p) % p
    return [[sum(lag(j, i) * cf(r - l, b - m + j * (p - 1)) for j in range(e, c)) % p
             for l in range(m + 1)] for i in base]


def controls():
    for p in [5, 7, 11]:
        for b in range(2, p + 1):
            for c in range(1, p):
                band = 0 if 2*c-1 <= b else (1 if 2*(c-1)-p <= b <= 2*(c-1) else 2)
                ck(eps(p, b, c) == band, "epsilon")
                for m in range(1, c - eps(p, b, c)):
                    e = cut(p, b, m)
                    ck(e == next(i for i in range(3) if b + i * (p - 1) > 2*m), "epsilon one")
                    A = raw(p, b, c, m)
                    if p <= 7:
                        ck(A == slow(p, b, c, m), "direct integer Lagrange coefficients")
                    rank, det = eliminate(A, p)
                    ck(rank >= m and (rank > m or not any(A[-1])), "coordinate targets")
                    ck((det == 0) == known(p, b, c, m), "source ranges")
                    if det:
                        h, C = b - m + (e - 1)*(p - 1), c - e + 1
                        ck(det == formula(p, h, C, m), "product")
    for p in [7, 11, 13]:
        for m in range(1, p - 2):
            for C in range(m + 2, p):
                for h in range(1, m + 1):
                    for i in range(m + 1):
                        fold(p, h, C, [int(j == i) for j in range(m + 1)])
    ck(eliminate([[0,1],[2,3]], 7) == (2,5), "pivot sign")
    ck(eliminate([[0,1],[0,2]], 7) == (1,0), "deficient pivot")
    ck(lc(12, -1, 7) == 0, "negative exponent")
    from itertools import product
    A = raw(7, 6, 3, 2)
    ck(A == [[3,0,0],[2,3,0],[0,0,0]], "singular image witness")
    swapped = [A[0], A[2], A[1]]
    for mat, target in [(A, [7,7,0]), (swapped, [7,0,7])]:
        ck(eliminate(mat, 7) == (2,0), "same rank, different image")
        counts = [0,0,0]
        for v in product(range(7), repeat=3):
            output = [sum(x*y for x,y in zip(row,v)) % 7 for row in mat]
            for j in range(3):
                counts[j] += int(output == [int(i == j) for i in range(3)])
        ck(counts == target, "target-specific enumeration")


PRIMES = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def grid(ledger):
    summary = []
    for p in PRIMES:
        digest = hashlib.sha256()
        total = invert = 0
        for b in range(2, p + 1):
            for c in range(1, p):
                for m in range(1, c - eps(p, b, c)):
                    A = raw(p, b, c, m)
                    rank, det = eliminate(A, p)
                    ck(rank == m + int(bool(det)), "exact ranks")
                    ck(det or not any(A[-1]), "target subspace")
                    op = not known(p, b, c, m)
                    ck(op == bool(det), "source split")
                    if op:
                        e = cut(p, b, m)
                        h, C = b - m + (e - 1)*(p - 1), c - e + 1
                        ck(det == formula(p, h, C, m), "determinant product")
                        invert += 1
                    line = "%d,%d,%d,%d,%d,%d,%d\n" % (p, b, c, m, op, rank, det)
                    digest.update(line.encode("ascii"))
                    if ledger:
                        sys.stdout.write(line)
                    total += 1
        summary.append("%d %d %d %d %s" % (p, total, invert, total - invert, digest.hexdigest()))
    return summary


MUT = [
('return int(b < 2 * c - 1)', 'return int(b < 2 * c - 2)'),
('int(b < 2 * c - 2 - p)', 'int(b <= 2 * c - 2 - p)'),
('return int(b <= 2 * m)', 'return int(b < 2 * m)'),
('int(b <= 2 * m - (p - 1))', 'int(b < 2 * m - (p - 1))'),
('if b >= 2 * c - 3:', 'if b >= 2 * c - 4:'),
('2 * m <= p + b - 2)', '2 * m <= p + b + 1)'),
('return d[n % p][k % p] *', 'return d[n % p][k % p] +'),
('a = c - m - j', 'a = c - m - j + 1'),
('(-1) ** (i + 1) * cf', '(-1) ** i * cf'),
('cf(i + a - 2, a - 1)', 'cf(i + a - 1, a - 1)'),
('cf(m + a, i + a - 1)', 'cf(m + a + 1, i + a - 1)'),
('t = int(j == c - m + i - 1)', 't = int(j == c - m + i)'),
('cols.append([lc(s - l,', 'cols.append([lc(s + l,'),
('d = -d', 'd = d'),
('d = d * u % p', 'd = d + u % p'),
('v - u for j, v', 'v + u for j, v'),
('if i != h - 1]', 'if i != h]'),
('factorial(i) for i', 'factorial(i + 1) for i'),
('comb(C, a) for a in range(1, h)', 'comb(C - 1, a) for a in range(1, h)'),
('comb(C - 1, a) for a in range(h, m + 1)', 'comb(C, a) for a in range(h, m + 1)'),
('sign = (-1) ** (h + 1)', 'sign = (-1) ** h'),
('D = p + h - C', 'D = p + h + 1 - C'),
('U = B(C - 1)', 'U = B(C - 2)'),
('predicted = [Z(-1) - L]', 'predicted = [Z(-1) + L]'),
('cf(C - 1, h) * B(h)', 'cf(C - 1, h) * Z(h)'),
('cf(C - 1, a - 1) * Z(a - 1)', 'cf(C - 1, a) * Z(a - 1)'),
('range(h + 1))\n    ck(L', 'range(h))\n    ck(L'),
]


def mutate():
    src = Path(__file__).read_bytes().decode("ascii")
    head, tail = src.split("\nMUT = ", 1)
    flags = ["-B", "-S"] + ([] if __debug__ else ["-O"])
    good = subprocess.run([sys.executable] + flags + [__file__, "--controls"], capture_output=True)
    ck(good.returncode == 0 and good.stdout == b"controls pass\n", "unmutated baseline")
    with tempfile.TemporaryDirectory() as tmp:
        for n, (a, b) in enumerate(MUT, 1):
            ck(head.count(a) == 1 and a.count("\n") == b.count("\n"), "mutation site " + str(n))
            p = Path(tmp, "m%d.py" % n)
            p.write_bytes((head.replace(a, b) + "\nMUT = " + tail).encode("ascii"))
            r = subprocess.run([sys.executable] + flags + [str(p), "--controls"], capture_output=True)
            ck(r.returncode != 0 and b"ValueError:" in r.stderr, "surviving or invalid mutant " + str(n))
            print("killed", n, r.stderr.decode("ascii").splitlines()[-1])
    print("physical mutations killed", len(MUT))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    parser = argparse.ArgumentParser()
    for opt in ["--ledger", "--controls", "--mutate"]:
        parser.add_argument(opt, action="store_true")
    args = parser.parse_args()
    if args.mutate:
        mutate()
        return
    controls()
    if args.controls:
        print("controls pass")
        return
    for line in grid(args.ledger):
        print(line)


if __name__ == "__main__":
    main()
