"""Exact offline verifier for BDF Conjecture 5.2. Coefficients are low-to-high."""
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile
from functools import lru_cache

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


def need(test, label):
    if not test:
        raise ValueError(label)


def trim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return tuple(a)


def add(a, b):
    n = max(len(a), len(b))
    return trim((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n))


def mul(a, b):
    c = [0] * (len(a) + len(b))
    for i, v in enumerate(a):
        for j, w in enumerate(b):
            c[i + j] += v * w
    return trim(c)


def divide(a, b):
    need(b and b[-1] == 1, "monic divisor")
    r = list(a)
    q = [0] * max(0, len(a) - len(b) + 1)
    for i in range(len(q) - 1, -1, -1):
        v = q[i] = r[i + len(b) - 1]
        if v:
            for j, w in enumerate(b):
                r[i + j] -= v * w
    return trim(q), trim(r)


def exact(a, b):
    need(b and a % b == 0, "exact integer division")
    return a // b


@lru_cache(None)
def divisors(n):
    return tuple(d for d in range(1, n + 1) if n % d == 0)


@lru_cache(None)
def cyclo(n):
    p = (-1,) + (0,) * (n - 1) + (1,)
    for d in divisors(n)[:-1]:
        p, r = divide(p, cyclo(d))
        need(not r, "cyclotomic product")
    return p


def det(m):
    m = [list(row) for row in m]
    sign, last = 1, 1
    for k in range(len(m) - 1):
        pivot = next((j for j in range(k, len(m)) if m[j][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            m[k], m[pivot] = m[pivot], m[k]
            sign = -sign
        v = m[k][k]
        for i in range(k + 1, len(m)):
            for j in range(k + 1, len(m)):
                m[i][j] = exact(v * m[i][j] - m[i][k] * m[k][j], last)
        last = v
    return sign * m[-1][-1]


def val(q, x):
    v = 0
    for a in reversed(q):
        v = v * x + a
    return v


E3 = ((0, 1), (0, 6), (0, 7), (1, 2), (1, 7), (2, 3), (2, 8), (3, 4), (3, 9),
      (4, 5), (4, 9), (5, 6), (5, 10), (6, 10), (7, 11), (8, 9), (8, 11), (10, 11))
C5 = ((0, 6), (0, 7), (0, 8), (0, 9), (1, 6), (1, 7), (1, 8), (1, 9), (2, 5), (2, 7),
      (2, 8), (2, 9), (3, 4), (3, 5), (3, 6), (3, 9), (4, 5), (4, 6), (4, 8), (5, 7))
Q4 = (4, -5, -6, 1, 1)
Q5 = (16, -1, -21, -6, 3, 1)
F = {3: ((-3, 1), (-2, 1), (1, 1), (2, 1), (-1, -2, 1, 1), Q4),
     5: ((-5, 1), (1, 1), (-1, 1, 1), Q5)}


def matrix_check():
    for h, n, edges in ((3, 12, E3), (5, 10, C5)):
        def edge(i, j):
            return int(i != j and (((min(i, j), max(i, j)) in edges) != (h == 5)))
        a = [[edge(i, j) for j in range(n)] for i in range(n)]
        need(all(sum(row) == h for row in a), "degrees")
        p = (0, 1)
        for q in F[h]:
            p = mul(p, q)
        need(len(p) == n + 1, "degree of characteristic polynomial")
        for x in range(n + 1):
            m = [[(x if i == j else 0) - a[i][j] for j in range(n)] for i in range(n)]
            need(det(m) == val(p, x), "exact interpolation")
        for k in range(n):
            m = [[u for j, u in enumerate(row) if j != k] for i, row in enumerate(a) if i != k]
            need(det(m) != 0, "nonzero diagonal cofactor")
    print("Figure 2: F3, F5 exact characteristic identities and 22 diagonal cofactors OK")


def mod(q, p):
    return trim(c % p for c in q)


def irreducible(q, p):
    q = mod(q, p)
    for k in range(1, (len(q) - 1) // 2 + 1):
        for tail in itertools.product(range(p), repeat=k):
            if not mod(divide(q, tail + (1,))[1], p):
                return False
    return True


def disc(q):
    d = len(q) - 1
    a, b = list(q[::-1]), [i * q[i] for i in range(d, 0, -1)]
    rows = [[0] * j + a + [0] * (d - 2 - j) for j in range(d - 1)]
    rows += [[0] * j + b + [0] * (d - 1 - j) for j in range(d)]
    return (-1) ** (d * (d - 1) // 2) * det(rows)


def galois():
    for q, delta, factors in (
        (Q4, 22545, ((7, (Q4,)), (2, ((0, 1), (1, 0, 1, 1))))),
        (Q5, 2812912, ((3, (Q5,)), (5, ((2, 0, 1), (-2, 2, -2, 1))))),
    ):
        need(disc(q) == delta, "discriminant")
        for p, fac in factors:
            prod = (1,)
            need(delta % p != 0, "unramified")
            for f in fac:
                need(irreducible(f, p), "finite-field irreducibility")
                prod = mul(prod, f)
            need(mod(prod, p) == mod(q, p), "finite field factorization")
    print("Galois: discriminants 22545,2812912; cycle types 4/1+3 and 5/2+3 OK")


# Terms (nonnegative frequency, symmetric coefficient); frequency zero means a single constant.
T = {"A": ((0, 2), (3, 1), (1, 1)), "D": ((0, 2), (5, 2), (3, 1), (1, 1)),
     "B": ((3, 1), (1, -1)), "M": ((3, -1), (1, 1))}


def expanded(name, q):
    terms = T[name]
    k = max(i for i, w in terms)
    a = [0] * (2 * k + 1)
    for i, w in terms:
        a[k + i] += w
        if i:
            a[k - i] += w
    f, shift = (), 0
    for v in reversed(q):
        f = add(mul(f, a), (0,) * shift + (v,))
        shift += k
    return f


def totients(n):
    a = list(range(n + 1))
    for p in range(2, n + 1):
        if a[p] == p:
            for j in range(p, n + 1, p):
                a[j] -= a[j] // p
    return a


def parity():
    # Over F_2 every template is Y^3, Y = x + x^-1; monomial factors are units at roots of unity.
    forms = ((0, 1), (1, 1), (1, 1, 1), (1, 0, 1, 1))
    masks = (0x55, 0x5d, 0x13f9, 0x58a8d)
    answers = ((1,), (3, 5), (), (9,))
    phi = totients(18 * 18)
    for q, mask, answer in zip(forms, masks, answers):
        for name in T:
            f = mod(expanded(name, q), 2)
            while f and not f[0]:
                f = f[1:]
            need(f and sum(v << j for j, v in enumerate(f)) == mask, "parity pullback")
        b = len(f) - 1
        ds = tuple(d for d in range(1, b * b + 1, 2)
                   if phi[d] <= b and not mod(divide(f, cyclo(d))[1], 2))
        need(ds == answer, "odd-order parity table")
    # Lift the only non-linear survivors: order 9 has Y^3-3Y+1=0.
    h = (1, -3, 0, 1)
    for p, expected in (((1, 1), (-2, 6, 4)), ((-1, -1), (2, -2, -2)), ((5, -1, -2), (104, -12, -36))):
        f = ()
        for v in reversed(F[3][-2]):
            f = add(mul(f, p), (v,))
        need(divide(f, h)[1] == expected, "order-nine lifts")
    print("Parity: even={1}, odd={3,5}, quadratic={}, cubic={9}; order-nine lifts OK")


def sieve():
    phi = totients(2500)
    hits, tests = set(), 0
    for h, names in ((3, "ABMD"), (5, "ABM")):
        for name in names:
            for index, q in enumerate(F[h]):
                f = expanded(name, q)
                b = len(f) - 1
                need(b <= 50 and f and f[-1] != 0, "nonzero degree bound")
                for d in range(1, b * b + 1, 2):
                    if phi[d] > b:
                        continue
                    tests += 1
                    c = cyclo(d)
                    need(len(c) == phi[d] + 1, "cyclotomic degree")
                    if not divide(f, c)[1]:
                        hits.add((h, name, index, d))
    expected = {(3, "A", 0, 3), (3, "B", 0, 3)}
    need(hits == expected, "complete table")
    print("Universal: %d integer remainders; only (F3,A,x-3,3) and (F3,B,x-3,3)" % tests)
    return hits


def direct(t, c, e, name):
    m = 2 * t + c
    n = 2 * m
    s = list(range(1, t)) + [(n + 2) // 4, (n + 6) // 4] + list(range(m - t + 1, m))
    need(len(set(s)) == 2 * t and 0 < min(s) and max(s) < m, "source generator set")
    a = [0] * m
    for j in s:
        w = 1 if e == 1 or j % 2 == 0 else -1
        a[(2 * j) % m] += w
        a[(-2 * j) % m] += w
    for j, w in T[name]:
        a[j % m] += w
        if j:
            a[-j % m] += w
    need(all(v == 1 + e for v in a), "direct group-ring identity")


def sweep(hits):
    families = spectra = forbidden = 0
    for t in range(1, 501):
        for c, graphs in ((3, (5, 3)), (5, (3,))):
            m = 2 * t + c
            plus = "A" if c == 3 else "D"
            minus = "B" if (t % 2 == 0) == (c == 3) else "M"
            for e, name in ((1, plus), (-1, minus)):
                direct(t, c, e, name)
            for h in graphs:
                need(all(val(q, -4 * t) for q in F[h]), "constant character")
                bad = [(e, d) for e, nm in ((1, plus), (-1, minus)) for d in divisors(m)
                       if (e, d) != (1, 1) and any((h, nm, i, d) in hits for i in range(len(F[h])))]
                predicted = h == 3 and (t % 3 == 0 if c == 3 else t % 6 == 5)
                need(bool(bad) == predicted, "sharp obstruction")
                allowed = h == 5 or ((t % 3 != 0) == (c == 3))
                if allowed:
                    need(not bad, "conjectured cases")
                    families += 1
                    spectra += 2 * m
                else:
                    forbidden += bool(bad)
    need(families == 1000, "sweep size")
    print("t=1..500: %d admissible products; %d Fourier characters; outside-family failures=%d"
          % (families, spectra, forbidden))


def main():
    matrix_check()
    galois()
    parity()
    sweep(sieve())


def mutate():
    # Physically write corrupted scripts, launch the same interpreter mode, require semantic failure.
    src = pathlib.Path(__file__).read_text(encoding="ascii")
    cases = (
        ("0x13f9,", "0x13f8,", "parity pullback"),
        ("((1,), (3, 5), (), (9,))", "((1,), (3, 5), (7,), (9,))", "odd-order parity table"),
        ("(104, -12, -36)", "(105, -12, -36)", "order-nine lifts"),
        ("E3 = ((0, 1),", "E3 = ((0, 2),", "degrees"),
        ("C5 = ((0, 6),", "C5 = ((0, 3),", "degrees"),
        ("!= (h == 5)", "!= (h == 3)", "degrees"),
        ("Q4 = (4, -5,", "Q4 = (3, -5,", "exact interpolation"),
        ("Q5 = (16, -1,", "Q5 = (15, -1,", "exact interpolation"),
        ("(-1, -2, 1, 1), Q4", "(-1, -1, 1, 1), Q4", "exact interpolation"),
        ("(-1, 1, 1), Q5", "(-2, 1, 1), Q5", "exact interpolation"),
        ("(Q4, 22545,", "(Q4, 22546,", "discriminant"),
        ("(Q5, 2812912,", "(Q5, 2812913,", "discriminant"),
        ("(7, (Q4,))", "(2, (Q4,))", "finite-field irreducibility"),
        ("(3, (Q5,))", "(5, (Q5,))", "finite-field irreducibility"),
        ("((0, 1), (1, 0, 1, 1))", "((0, 1), (1, 1, 0, 1))", "finite field factorization"),
        ("(-2, 2, -2, 1)", "(-1, 2, -2, 1)", "finite"),
        ('"A": ((0, 2)', '"A": ((0, 0)', "complete table"),
        ('"D": ((0, 2), (5, 2)', '"D": ((0, 2), (5, 1)', "parity pullback"),
        ("(n + 6) // 4", "(n + 10) // 4", "source generator set|direct group-ring identity"),
        ("m - t + 1, m", "m - t + 2, m", "source generator set"),
        ("for d in range(1, b * b + 1, 2):", "for d in range(1, 2, 2):", "complete table"),
        ("range(1, 501)", "range(1, 500)", "sweep size"),
        ("t % 6 == 5", "t % 6 == 2", "sharp obstruction"),
        ("(t % 2 == 0) == (c == 3)", "(t % 2 != 0) == (c == 3)", "direct group-ring identity"),
        ("all(v == 1 + e", "all(v == 1 - e", "direct group-ring identity"),
        ("(-2 * j) % m", "(-3 * j) % m", "direct group-ring identity"),
        ("(3, \"B\", 0, 3)}", "(3, \"M\", 0, 3)}", "complete table"),
    )
    pre, sep, post = src.partition("\ndef mutate():")
    with tempfile.TemporaryDirectory() as tmp:
        f = pathlib.Path(tmp).joinpath("mutant.py")
        cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
        for i, (old, new, error) in enumerate(cases, 1):
            need(pre.count(old) == 1, "mutation anchor %d" % i)
            f.write_bytes((pre.replace(old, new) + sep + post).encode("ascii"))
            r = subprocess.run(cmd + [str(f)], capture_output=True)
            s = r.stderr.decode("utf-8")
            need(r.returncode and any("ValueError: " + e in s for e in error.split("|")), "mutant %d" % i)
    print("Mutations: %d/%d physically written scripts killed by semantic checks" % (len(cases), len(cases)))


if __name__ == "__main__":
    need(sys.argv[1:] in ([], ["--mutate"]), "usage: [--mutate]")
    main()
    if sys.argv[1:]:
        mutate()
