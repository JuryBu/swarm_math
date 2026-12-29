"""Finite certificates for the quadratic-twist construction; no third-party modules."""
import ast
import itertools
import os
import subprocess
import sys
import tempfile
from pathlib import Path


for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Check(Exception):
    pass


def need(test, label):
    if not test:
        raise Check(label)


def z(n):
    return tuple((1 if n % 16 < 8 else -1) if j == n % 8 else 0 for j in range(8))


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def zmul(x, y):
    return tuple(sum(x[i] * y[j] * z(i + j)[k] for i in range(8) for j in range(8)) for k in range(8))


def act(t, x):
    return tuple(sum(x[j] * z(t * j)[k] for j in range(8)) for k in range(8))


def cyc():
    units = tuple(range(1, 16, 2))
    g = 3
    r = add(z(2), z(6))
    ii = z(4)
    rt = add(z(2), z(-2))
    for n, u in [(-2, r), (-1, ii), (2, rt)]:
        need(zmul(u, u) == tuple(n * v for v in z(0)), "quadratic radical")
    stabilizers = {tuple(t for t in units if act(t, u) == u) for u in [r, ii, rt]}
    all_subgroups = {s for s in itertools.combinations(units, 4)
                     if 1 in s and all((a * b) % 16 in s for a in s for b in s)}
    need(len(stabilizers) == 3 and stabilizers == all_subgroups, "quadratic subfields")
    powers = tuple(pow(g, e, 16) for e in range(4))
    need(powers == (1, 3, 9, 11), "cyclic order")
    need(tuple(t for t in units if act(t, r) == r) == powers, "intersection field")
    kclasses = {-2, 3, -6}
    need(kclasses & {-1, 2, -2} == {-2} and -2 * 3 == -6, "intersection classes")
    for e, t in enumerate(powers):
        need(act(t, ii) == tuple((-1) ** e * x for x in ii), "CM parity")
    return powers


I = ((1, 0), (0, 1))
R = ((0, -1), (1, 0))


def mm(x, y):
    return tuple(tuple(sum(a * b for a, b in zip(row, col)) for col in zip(*y)) for row in x)


def matpow(e):
    m = I
    for _ in range(e):
        m = mm(m, R)
    return m


def mul_scalar(a, m):
    return tuple(tuple(a * x for x in row) for row in m)


# Polynomial ring Z[T,q,a,b], with a,b independent elliptic traces.
def c(n):
    return {(0, 0, 0, 0): n} if n else {}


def var(j):
    return {tuple(int(i == j) for i in range(4)): 1}


def plus(p, q):
    p = p.copy()
    for k, n in q.items():
        p[k] = p.get(k, 0) + n
    return {k: n for k, n in p.items() if n}


def times(p, q):
    a = {}
    for k, n in p.items():
        for l, m in q.items():
            u = add(k, l)
            a[u] = a.get(u, 0) + m * n
    return {k: n for k, n in a.items() if n}


def sq(p):
    return times(p, p)


def neg(p):
    return {k: -v for k, v in p.items()}


def char(e, a):
    t, q = var(0), var(1)
    m = matpow(e)
    elliptic = (({}, neg(q)), (c(1), a))
    rows = [[plus(t if i == j else {}, times(c(-m[i // 2][j // 2]), elliptic[i % 2][j % 2]))
             for j in range(4)] for i in range(4)]
    out = {}
    for p in itertools.permutations(range(4)):
        inv = sum(p[i] > p[j] for i in range(4) for j in range(i + 1, 4))
        v = c((-1) ** inv)
        for i, j in enumerate(p):
            v = times(v, rows[i][j])
        out = plus(out, v)
    return out


def refl(p):
    return {k: v * ((-1) ** k[0]) for k, v in p.items()}


def polys():
    t, q, a, b = (var(i) for i in range(4))
    tt = sq(t)
    plain = sq(plus(plus(tt, neg(times(a, t))), q))
    odd = plus(plus(sq(tt), times(plus(sq(a), times(c(-2), q)), tt)), sq(q))
    need(char(0, a) == plain, "plain determinant")
    need(char(2, a) == refl(plain), "negative determinant")
    need(char(1, a) == char(3, a) == odd, "odd determinant")
    for e in range(4):
        x, y = (a, b) if e % 2 == 0 else ({}, {})
        av = times(char(0, x), char(e, y))
        bv = times(char(e, x), char(0, y))
        want = refl(av) if e == 2 else av
        need(want == bv, "whole Weil polynomial")
        if e % 2:
            need(char(0, {}) == sq(plus(tt, q)), "untwisted inert square")
            need(char(e, {}) == sq(plus(tt, neg(q))), "twisted inert square")
            need(av == sq(plus(sq(tt), neg(sq(q)))), "fourfold inert product")


def endomorphisms():
    need(matpow(2) == mul_scalar(-1, I) and matpow(4) == I, "matrix order")
    need(mm(tuple(zip(*R)), R) == I, "product polarization")
    # M_2(M) has bases U and sqrt(d)*U for the four matrix units U.
    # On basis matrices the semilinear descent operator is sign*R^e*conjugation.
    for e, sign, radical, row, col in itertools.product(range(4), (-1, 1), range(2), range(2), range(2)):
        basis = tuple(tuple(int(i == row and j == col) for j in range(2)) for i in range(2))
        parity = (-1) ** (e * radical)
        def descent(m):
            return mul_scalar(sign * parity, mm(matpow(e), m))
        first = descent(basis)
        second = descent(first)
        expect = mul_scalar((-1) ** e, basis)
        need(second == expect, "squared descent")
        if e % 2 == 0:
            need((first == basis) == (sign == (-1) ** (e // 2)), "even witness")
        else:
            need(second == mul_scalar(-1, basis), "all eight basis vectors obstructed")


def leg(a, p):
    n = pow(a % p, (p - 1) // 2, p)
    return -1 if n == p - 1 else n


def points(p, a, b):
    return 1 + sum(1 + leg(x ** 3 + a * x + b, p) for x in range(p))


def examples(powers):
    seen = set()
    for p in range(5, 600):
        if any(p % k == 0 for k in range(2, p) if k * k <= p):
            continue
        if leg(-2, p) != 1 or leg(3, p) != 1:
            continue
        need(p % 16 in powers, "split-prime class")
        e = powers.index(p % 16)
        seen.add(e)
        if e % 2:
            need(p % 4 == 3 and p % 3 == 2, "inert congruences")
            need(points(p, -1, 0) == p + 1 == points(p, 0, 1), "point counts")
    need(seen == set(range(4)), "all classes hit")
    need(points(11, -1, 0) == 12 == points(11, 0, 1), "prime eleven")


def run():
    powers = cyc()
    polys()
    endomorphisms()
    examples(powers)


# Each pair specifies one physical, uniquely identified single-line edit.
MUT = (
    ("g = 3", "g = 5"),
    ("r = add(z(2), z(6))", "r = add(z(2), z(-2))"),
    ("ii = z(4)", "ii = z(2)"),
    ("rt = add(z(2), z(-2))", "rt = add(z(2), z(6))"),
    ("kclasses = {-2, 3, -6}", "kclasses = {-2, 3, -1}"),
    ("R = ((0, -1), (1, 0))", "R = ((0, 1), (1, 0))"),
    ("return m", "return I"),
    ("elliptic = (({}, neg(q)), (c(1), a))", "elliptic = (({}, q), (c(1), a))"),
    ("v = c((-1) ** inv)", "v = c(1)"),
    ("return {k: v * ((-1) ** k[0]) for k, v in p.items()}", "return dict(p)"),
    ("plain = sq(plus(plus(tt, neg(times(a, t))), q))", "plain = sq(plus(plus(tt, times(a, t)), q))"),
    ("av = times(char(0, x), char(e, y))", "av = times(char(0, x), char(0, y))"),
    ("bv = times(char(e, x), char(0, y))", "bv = times(char(e, x), char(e, y))"),
    ("want = refl(av) if e == 2 else av", "want = av"),
    ("parity = (-1) ** (e * radical)", "parity = (-1) ** radical"),
    ("return mul_scalar(sign * parity, mm(matpow(e), m))", "return mul_scalar(parity, mm(matpow(e), m))"),
    ("expect = mul_scalar((-1) ** e, basis)", "expect = basis"),
    ("second = descent(first)", "second = first"),
    ("return -1 if n == p - 1 else n", "return 1 if n == p - 1 else n"),
    ("return 1 + sum(1 + leg(x ** 3 + a * x + b, p) for x in range(p))", "return p"),
    ("seen.add(e)", "seen.add(0)"),
)


def validate(data):
    need(data.isascii() and b"\r" not in data and data.endswith(b"\n"), "source encoding")
    need(max(map(len, data.splitlines())) <= 115 and not data.startswith(b"#!"), "source format")
    for n in ast.walk(ast.parse(data)):
        need(not isinstance(n, (ast.Div, ast.Assert)), "source arithmetic")
        need(not isinstance(n, ast.Constant) or not isinstance(n.value, float), "no floats")
        need(not isinstance(n, ast.Attribute) or n.attr not in {"bit" + "_count", "write" + "_text"}, "source API")


def mutations():
    data = Path(__file__).read_bytes()
    validate(data)
    lines = data.decode("ascii").splitlines()
    flags = ["-B", "-S"] + (["-O"] if not __debug__ else [])
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp).joinpath("physical.py")
        for i, (old, new) in enumerate(MUT):
            hits = [j for j, x in enumerate(lines) if x.lstrip() == old]
            need(len(hits) == 1, "unique mutation %d" % i)
            j = hits[0]
            copy = lines[:]
            copy[j] = copy[j].replace(old, new)
            path.write_bytes(("\n".join(copy) + "\n").encode("ascii"))
            p = subprocess.run([sys.executable, *flags, str(path), "--trial"], capture_output=True, timeout=20)
            need(p.returncode == 42 and p.stdout.startswith(b"FAIL ") and not p.stderr, "survivor %d" % i)
    return len(MUT)


if __name__ == "__main__":
    try:
        run()
        if sys.argv[1:] == ["--mutate"]:
            print("physical mutants killed=%d survivors=0" % mutations())
        elif sys.argv[1:] in ([], ["--trial"]):
            print("PASS C4 fields; symbolic Weil polynomials; descent on 8 basis vectors; prime checks")
        else:
            raise Check("arguments")
    except Check as exc:
        print("FAIL " + str(exc))
        sys.exit(42)
