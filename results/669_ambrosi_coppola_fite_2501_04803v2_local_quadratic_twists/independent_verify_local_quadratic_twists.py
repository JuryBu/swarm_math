"""Exact finite checks for a local twisting example. No network dependencies."""
import itertools
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def need(ok, label):
    if not ok:
        raise Mismatch(label)


def mono(k):
    j = k % 16
    sign = 1 if j < 8 else -1  # cut1
    return tuple(sign if x == j % 8 else 0 for x in range(8))


def lin(pairs):
    return tuple(sum(n * v[j] for n, v in pairs) for j in range(8))


def prod(x, y):
    return lin([(a * b, mono(i + j)) for i, a in enumerate(x) for j, b in enumerate(y)])


def act(x, u):
    return lin([(n, mono(i * u)) for i, n in enumerate(x)])


def fields():
    for j in range(8):
        need(mono(j) == tuple(int(k == j) for k in range(8)), "monomial sign")
    one = mono(0)
    i = mono(4)  # cut2
    d = lin([(1, mono(2)), (1, mono(6))])  # cut3
    s = lin([(1, mono(2)), (1, mono(14))])  # cut4
    units = set(range(1, 16, 2))
    subs = set()
    for n in range(1, 9):
        for h in itertools.combinations(sorted(units), n):
            if 1 in h and all(a * b % 16 in h for a in h for b in h):
                subs.add(frozenset(h))
    def stab(x):
        return frozenset(u for u in units if act(x, u) == x)
    hk = stab(d)
    need(sum(v != 0 for v in d) == 2, "degree-eight basis")
    for x, n in [(i, -1), (d, -2), (s, 2)]:
        need(prod(x, x) == lin([(n, one)]), "quadratic radicand")
    need({stab(x) for x in [i, s, d]} == {h for h in subs if len(h) == 4}, "quadratic subfields")
    need(len({stab(i), stab(s), hk}) == 3, "distinct quadratic fields")
    need({-1, 2, -2} & {-2, 3, -6} == {-2}, "intersection of squarefree representatives")
    powers = [pow(3, n, 16) for n in range(4)]  # cut5
    need(set(powers) == hk and powers == [1, 3, 9, 11], "cyclic quartic")
    need(act(d, 3) == d and act(i, 3) == lin([(-1, i)]) and act(i, 9) == i, "action on CM")
    need({h for h in subs if len(h) == 2 and h <= hk} == {hk & stab(i)}, "unique intermediate")
    need(hk & stab(i) == {1, 9}, "intermediate fixed subgroup")
    return powers


I = ((1, 0), (0, 1))
R = ((0, -1), (1, 0))  # cut6


def mm(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(row, col)) for col in zip(*b)) for row in a)


def rp(e):
    out = I
    for _ in range(e % 4):  # cut7
        out = mm(out, R)
    return out


def ind(e):
    # e * representative = new representative + a power of the order-two generator (additive notation).
    m = [[0, 0], [0, 0]]
    for col in (0, 1):
        z = (e + col) % 4  # cut8
        m[z % 2][col] = (-1) ** (z // 2)  # cut9
    return tuple(map(tuple, m))


def quad(a, b, d):
    x, y = a
    u, v = b
    return (x * u + d * y * v, x * v + y * u)  # cut10


def cmact(a, parity):
    return (a[0], -a[1] if parity % 2 else a[1])  # cut11


def coeffmap(z, e, neg, d):
    # L(h^2)(U) = R^(2e) * h^2(U) - U * chi(h)^2. Row-major, entries pairs in D.
    mat = rp(2 * e)  # cut12
    sign = neg ** 2  # cut13
    a = [cmact(cmact(v, e), e) for v in z]
    b = []
    for row, col in itertools.product(range(2), repeat=2):
        parts = [quad((mat[row][k], 0), a[2 * k + col], d) for k in range(2)]
        v = z[2 * row + col]
        b.extend(sum(w[j] for w in parts) - sign * v[j] for j in range(2))  # cut14
    return tuple(b)


def descent():
    need(rp(2) == ((-1, 0), (0, -1)) and rp(1) != I and rp(4) == I, "rotation order")
    for e, f in itertools.product(range(4), repeat=2):
        need(mm(rp(e), rp(f)) == rp(e + f), "Galois cocycle")
        need(mm(tuple(zip(*rp(e))), rp(e)) == I, "principal polarization")
        need(rp(e) == ind(e), "two-coset induction")
    for d in (-1, -3):
        need(quad((0, 1), (0, 1), d) == (d, 0), "CM field")
        need(cmact((2, 7), 1) == (2, -7), "nontrivial conjugation")
        for e, sign, j in itertools.product((1, 3), (-1, 1), range(8)):
            basis = tuple(tuple(int(2 * k + l == j) for l in (0, 1)) for k in range(4))
            need(coeffmap(basis, e, sign, d) == tuple(-2 * int(k == j) for k in range(8)), "full rank")
    for e, eta in [(0, 1), (2, -1)]:
        need(rp(e) == tuple(tuple(eta * x for x in r) for r in I), "scalar even fibers")
        need(eta * eta == 1, "twice-twisted second block")


def times(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for j, x in enumerate(a):
        for k, y in enumerate(b):
            c[j + k] += x * y  # cut15
    return tuple(c)


def cp(a):
    n = len(a)
    out = [0] * (n + 1)
    for perm in itertools.permutations(range(n)):
        inv = sum(t > u for j, t in enumerate(perm) for u in perm[j + 1:])
        v = ((-1) ** inv,)
        for j, k in enumerate(perm):
            v = times(v, (-a[j][k], int(j == k)))  # cut16
        for j, c in enumerate(v):
            out[j] += c
    return tuple(out)


def charblocks(t, q, e):
    c = ((0, -q), (1, t))  # cut17
    x = rp(e)
    mix = tuple(tuple(x[i // 2][j // 2] * c[i % 2][j % 2] for j in range(4)) for i in range(4))
    basic = (q, -t, 1)
    need(cp(c) == basic, "elliptic determinant")
    return times(basic, basic), cp(mix)


def poltest(q, e, a, b):
    aa, w = charblocks(a, q, e)
    bb, z = charblocks(b, q, e)
    left, right = times(aa, z), times(w, bb)
    if e == 2:
        left = tuple(x * (-1) ** j for j, x in enumerate(left))  # cut18
    need(left == right, "product comparison")
    if e % 2:
        need(w == (q * q, 0, -2 * q, 0, 1) and aa == (q * q, 0, 2 * q, 0, 1), "odd blocks")
        need(left == (q ** 4, 0, 0, 0, -2 * q * q, 0, 0, 0, 1), "degree-eight polynomial")


def isprime(n):
    return n >= 2 and all(n % d for d in range(2, math.isqrt(n) + 1))


def sign(a, p):
    x = pow(a % p, (p - 1) // 2, p)  # cut19
    return -1 if x == p - 1 else x


def pcounts(p):
    sq = [0] * p
    for y in range(p):
        sq[y * y % p] += 1
    vals = [[(x ** 3 - x) % p for x in range(p)], [(x ** 3 + 1) % p for x in range(p)]]  # cut20
    counts = [1 + sum(sq[u] for u in v) for v in vals]  # cut21
    for idx in range(2):
        vals2 = [x * (x - 1) * (x + 1) if idx == 0 else (x + 1) * (x * x - x + 1) for x in range(p)]
        need(counts[idx] == p + 1 + sum(sign(u, p) for u in vals2), "prime points")
    return [p + 1 - n for n in counts]


def prime_tests(powers):
    bins = [0] * 4
    seen = [[], [], [], []]
    total = 0
    for p in range(5, 500):
        if not isprime(p):
            continue
        total += 1
        ts = pcounts(p)
        f = 1 if sign(-2, p) == sign(3, p) == 1 else 2  # cut22
        q = p ** f
        need(q % 16 in powers, "relative Frobenius is in the stabilizer")
        e = powers.index(q % 16)
        bins[e] += 1
        if f == 1:
            seen[e].append(p)
        tr = ts if f == 1 else [t * t - 2 * p for t in ts]  # cut23
        if f == 2:
            for t, b in zip(ts, tr):
                companion = ((0, -p), (1, t))
                power = mm(companion, companion)
                need(b == power[0][0] + power[1][1], "quadratic residue degree")
        if e % 2:
            need(q % 12 == 11 and tr == [0, 0], "common inert trace")
        poltest(q, e, *tr)
    need(total == 93 and all(seen), "rational-prime coverage")
    return total, bins, [v[0] for v in seen]


def cube_test(p):
    # Cubic quotient X^3+X+c; no F_p root is equivalent to irreducibility.
    c = next(k for k in range(1, p) if all((x ** 3 + x + k) % p for x in range(p)))
    q = p ** 3
    def digits(x):
        return (x % p, x // p % p, x // (p * p))
    def pack(a, b, k):
        return (a % p) + p * (b % p) + p * p * (k % p)
    def mul(x, y):
        a, b, z = digits(x)
        d, e, w = digits(y)
        hij = b * w + z * e  # cut24
        top = z * w  # cut25
        return pack(a * d - c * hij, a * e + b * d - hij - c * top, a * w + b * e + z * d - top)  # cut26
    need(mul(p * p, p) == pack(-c, -1, 0), "cubic relation")
    need(mul(p * p, p * p) == pack(0, -c, -1), "quartic reduction")
    need(mul(p * p + p, p * p + p) == pack(-2 * c, -c - 2, 0), "mixed relation")
    squares = [mul(x, x) for x in range(q)]
    hits = bytearray(q)
    for y in squares:
        hits[y] += 1
    need(hits.count(2) == (q - 1) // 2 and hits.count(1) == 1, "square fibers")
    n1 = n2 = 1
    for x in range(q):
        a, b, z = digits(mul(squares[x], x))
        d, e, w = digits(x)
        n1 += hits[pack(a - d, b - e, z - w)]  # cut27
        n2 += hits[pack(a + 1, b, z)]  # cut28
    need(n1 == n2 == q + 1 and q % 12 == 11, "cubic point counts")
    return (p, q, n1, n2)


def run():
    powers = fields()
    descent()
    stats = prime_tests(powers)
    rows = [cube_test(p) for p in (11, 59)]
    print("relative classes and degree-one witnesses:", stats)
    print("cubic enumeration (p,q,N1,N2):", rows)


# Each replacement changes one executable line only. Tests and child driver are unchanged.
CHANGES = [
    ("j < 8", "j < 7"),
    ("mono(4)", "mono(5)"),
    ("mono(6)", "mono(7)"),
    ("mono(14)", "mono(13)"),
    ("pow(3,", "pow(5,"),
    ("(0, -1)", "(0, 1)"),
    ("e % 4", "e % 3"),
    ("e + col", "e - col"),
    ("(-1) ** (z // 2)", "1"),
    ("+ d * y * v", "- d * y * v"),
    ("-a[1]", "a[1]"),
    ("2 * e", "e"),
    ("neg ** 2", "neg"),
    ("- sign * v[j]", "+ sign * v[j]"),
    ("+= x * y", "-= x * y"),
    ("-a[j][k]", "a[j][k]"),
    ("(0, -q)", "(0, q)"),
    ("(-1) ** j", "1"),
    ("(p - 1) // 2", "(p + 1) // 2"),
    ("x ** 3 - x", "x ** 3 + x"),
    ("1 + sum", "2 + sum"),
    ("sign(3, p)", "sign(-3, p)"),
    ("- 2 * p", "+ 2 * p"),
    ("+ z * e", "- z * e"),
    ("z * w", "0"),
    ("- c * hij", "+ c * hij"),
    ("pack(a - d, b - e, z - w)", "squares[x]"),
    ("pack(a + 1, b, z)", "mul(squares[x], squares[x])"),
]


def mutate():
    lines = Path(__file__).read_bytes().decode("ascii").splitlines(True)
    opts = [sys.executable, "-B", "-S"]
    if sys.flags.optimize:
        opts.append("-O")
    with tempfile.TemporaryDirectory() as temp:
        for n, (old, new) in enumerate(CHANGES, 1):
            mark = "# cut" + str(n)
            pos = [j for j, line in enumerate(lines) if line.rstrip().endswith(mark)]
            need(len(pos) == 1, "mutation target")
            j = pos[0]
            need(lines[j].count(old) == 1, "mutation source")
            copy = list(lines)
            copy[j] = lines[j].replace(old, new)
            need(sum(x != y for x, y in zip(lines, copy)) == 1, "physical mutation")
            path = Path(temp, "variant_%02d.py" % n)
            path.write_bytes("".join(copy).encode("ascii"))
            proc = subprocess.run(opts + [os.fspath(path)], capture_output=True, timeout=90)
            killed = proc.returncode == 3 and not proc.stderr and proc.stdout.startswith(b"REFUSED: ")
            need(killed, "variant %d" % n)
    print("physical mathematical mutations: %d killed, 0 survived" % len(CHANGES))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        else:
            need(not sys.argv[1:], "usage")
            run()
    except Mismatch as exc:
        print("REFUSED:", exc)
        sys.exit(3)
