"""Exact finite illustrations; the proofs for all primes, degrees and precisions are in the paper."""
import ast
from fractions import Fraction
from itertools import product
from math import comb, gcd, isqrt
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(ok, label):
    if not ok:
        raise ValueError("CHECK:" + label)


def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def mul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, v in enumerate(a):
        for j, w in enumerate(b):
            c[i + j] += v * w
    return trim(c)


def tower(qs):
    f = [0, 1]
    for q in qs:
        e, o = [0] * len(f), [0] * len(f)
        for i, a in enumerate(f):
            for j in range(i + 1):
                target = o if j % 2 else e
                target[i - j] += a * comb(i, j) * q ** (j // 2)
        ee, oo = mul(e, e), mul(o, o)
        for i, x in enumerate(oo):
            ee[i] -= q * x  # @01
        f = trim(ee)
    return f


def trace_poly(qs):
    n = 2 ** len(qs)
    moments = [1] + [0] * n
    for q in qs:
        moments = [sum(comb(k, j) * 2 * q ** (j // 2) * moments[k - j]  # @02
                       for j in range(0, k + 1, 2)) for k in range(n + 1)]
    a = [1]
    for k in range(1, n + 1):
        t = -sum(a[k - j] * moments[j] for j in range(1, k + 1))
        check(t % k == 0, "Newton divisibility")
        a.append(t // k)
    return a[::-1]


def rem(a, f, p=0):
    a = list(a)
    if p:
        a = [x % p for x in a]
    a = trim(a)
    while len(a) >= len(f) and a != [0]:
        s = len(a) - len(f)
        t = a[-1] if not p else a[-1] * pow(f[-1], -1, p) % p
        for i in range(len(f)):
            a[s + i] -= t * f[i]
            if p:
                a[s + i] %= p
        a = trim(a)
    return a


def det(a):
    a = [row[:] for row in a]
    sign, prev = 1, 1
    for j in range(len(a) - 1):
        i = next((i for i in range(j, len(a)) if a[i][j]), None)
        if i is None:
            return 0
        if i != j:
            a[i], a[j] = a[j], a[i]
            sign = -sign
        x = a[j][j]
        for i in range(j + 1, len(a)):
            for k in range(j + 1, len(a)):
                v = x * a[i][k] - a[i][j] * a[j][k]  # @03
                check(v % prev == 0, "Bareiss exact division")
                a[i][k] = v // prev
        prev = x
    return sign * a[-1][-1]


def discriminant(f):
    n = len(f) - 1
    u = [i * f[i] for i in range(1, n + 1)]  # @04
    cols = []
    for _ in range(n):
        cols.append(u + [0] * (n - len(u)))
        u = rem([0] + u, f)
    return (-1) ** (n * (n - 1) // 2) * det(cols)


def radical_disc(qs):
    n = 2 ** len(qs)
    d = (-1) ** (n * (n - 1) // 2)
    fd = 1
    for mask in range(1, n):
        sub = [q for i, q in enumerate(qs) if mask & (1 << i)]
        d *= 2 ** n * tower(sub)[0] ** (n // (2 ** len(sub)))  # @05
        rad = 1
        for q in sub:
            rad *= q
        fd *= rad if rad % 4 == 1 else 4 * rad  # @06
    return d, fd


def prime(q):
    return q >= 2 and all(q % j for j in range(2, isqrt(q) + 1))


def squareclass(q, p):
    t = 0
    while q % p == 0:
        t += 1
        q //= p
    if p == 2:
        return 4 * (t % 2) + {1: 0, 3: 3, 5: 2, 7: 1}[q % 8]  # @07
    return 2 * (t % 2) + int(pow(q, (p - 1) // 2, p) != 1)  # @08


def degree(qs, p):
    span = {0}
    for q in qs:
        a = squareclass(q, p)
        span |= {s ^ a for s in span}  # @09
    return len(span)


def ppower(f, k, p):
    x, y = [0, 1], [1]
    while k:
        if k % 2:
            y = rem(mul(y, x), f, p)
        x = rem(mul(x, x), f, p)
        k //= 2
    return y


def gcddeg(a, b, p):
    b = trim(b)
    while trim(b) != [0]:
        a, b = b, rem(a, b, p)
    return len(trim(a)) - 1


def tower_tests():
    ps = [p for p in range(2, 150) if prime(p)]
    systems = [(17, 89), (17, 89, 257), (5, -11), (17, 89, 257, 769)]
    counts = [0, 0]
    for qs in systems:
        n = 2 ** len(qs)
        check(all(prime(abs(q)) for q in qs) and len(set(map(abs, qs))) == len(qs), "independence")
        for p in map(abs, qs):
            for q in qs:
                if abs(q) != p:
                    check(pow(q, (p - 1) // 2, p) == 1, "mutual splitting")
        f = tower(qs)
        check(f == trace_poly(qs) and len(f) == n + 1, "radical polynomial")
        disc, fd = radical_disc(qs)
        check(discriminant(f) == disc != 0, "norm discriminant")
        # The conductor-discriminant identity for a multiquadratic field uses all quadratic characters.
        check(fd == abs(prod(qs)) ** (n // 2), "fundamental discriminants")
        check(disc % fd == 0 and isqrt(disc // fd) ** 2 == disc // fd, "square index")
        if qs == (17, 89):
            check(f == [5184, 0, -212, 0, 1], "real quartic")
        if qs == (5, -11):
            check(f == [256, 0, 12, 0, 1], "imaginary quartic")
        for p in sorted(set(ps) | set(map(abs, qs))):
            d = degree(qs, p)
            if p == 2:
                expected = 2 if qs == (5, -11) else 1
            elif p in set(map(abs, qs)):
                expected = 2
            else:
                expected = 1 if all(q % p in {k * k % p for k in range(p)} for q in qs) else 2
            check(d == expected, "all local cases")
            counts[0] += 1
            if disc % p == 0:
                continue
            h = ppower(f, p, p) + [0]
            h[1] -= 1
            r = gcddeg(f, [i % p for i in h], p)
            check(r == (n if d == 1 else 0), "linear factor count")
            check(ppower(f, p * p, p) == [0, 1], "degrees at most two")
            counts[1] += 1
    check(degree((2, 3), 2) == 4, "degree four at two")
    check(degree((2, 7), 2) == 4 and degree((5, 7), 2) == 4, "dyadic independence")
    check(degree((3, 2), 3) == 4, "odd nonsplit ramified control")
    return counts


def prod(qs):
    z = 1
    for q in qs:
        z *= q
    return z


def lift(a, b, p, precision):
    # c approximates the chosen p-adic square root of a/b, b a unit.
    if p == 2:
        c, m = 1, 8
        for _ in range(3, precision + 2):
            if (b * c * c - a) % (2 * m):
                c += m // 2  # @10
            m *= 2
    else:
        c = next(z for z in range(1, p) if (b * z * z - a) % p == 0)
        m = p
        for _ in range(1, precision):
            digit = -((b * c * c - a) // m) * pow(2 * b * c, -1, p) % p  # @11
            c += digit * m
            m *= p
    check((b * c * c - a) % (p ** precision) == 0, "Hensel residue")
    return c


def approximants():
    alpha = tower((17, 89))
    cases = 0
    for k in range(1, 13):
        for p in (2, 3, 17, 89):
            m = p ** k
            if p == 2:
                x, y = lift(17, 1, p, k), lift(89, 1, p, k)
                options = ([(-a * x - b * y), 1] for a, b in product((-1, 1), repeat=2))
            elif p == 3:
                c = lift(89, 17, p, k)
                options = ([-17 * (1 + s * c) ** 2, 0, 1] for s in (-1, 1))  # @12
            else:
                q = 89 if p == 17 else 17
                c = lift(q, 1, p, k)
                options = ([c * c - p, -2 * s * c, 1] for s in (-1, 1))  # @13
            for g in options:
                check(1 <= len(g) - 1 <= 2, "global degree ceiling")
                check(all(v % m == 0 for v in rem(alpha, g)), "approximant divides locally")
                cases += 1
    return cases


def cutoff(p, n, J, H):
    D = 1
    for i in range(1, n + 1):
        D = D * i // gcd(D, i)
    C = p ** D - 1  # @14
    w = [0] * (J + 1)
    for j in range(J, -1, -1):
        w[j] = n * (H + C * sum((k - j) * w[k] for k in range(j + 1, J + 1)))  # @15
    return D, C, w


def layer_tests():
    count = 0
    for p, n, J, H in product((2, 3, 5), range(1, 7), range(7), (1, 3)):
        D, C, w = cutoff(p, n, J, H)
        for e in range(1, n + 1):
            check(D % e == 0, "valuation stride")
            for f in range(1, n // e + 1):
                check(C % (p ** f - 1) == 0, "residue exponent")
        for t in range(J + 1):
            debt = C * sum((k - t) * w[k] for k in range(t + 1, J + 1))
            check(w[t] - n * debt == n * H, "shell gain exact")
            count += 1
    return count


def vp(i, p):
    check(i != 0, "nonzero valuation input")
    k = 0
    while i % p == 0:
        i //= p
        k += 1
    return k


def sep_tests():
    psi = mul([0, -1, 0, 0, 1], [0, -1, 1])  # @16
    # A monic minimal polynomial reduces to a monic polynomial of the same degree.
    for d in (1, 2):
        for a in product(range(2), repeat=d):
            check(rem(psi, list(a) + [1], 2) == [0], "universal 2-divisibility")
    cubic = [1, 1, 0, 1]
    check(all(sum(a * x ** i for i, a in enumerate(cubic)) % 2 for x in range(2)), "irreducible cubic")
    check(rem(psi, cubic, 2) != [0], "unramified pole")
    r = rem(psi, [-2, 0, 0, 1])
    v = min(Fraction(3 * vp(a, 2) + i, 3) for i, a in enumerate(r) if a)
    check(v - 1 == Fraction(-1, 3), "Eisenstein pole")
    m = tower((2, 3))
    g = [sum(a * comb(j, i) for j, a in enumerate(m) if j >= i) for i in range(len(m))]  # @17
    check(g == [-8, -16, -4, 4, 1], "shifted quartic")
    for v2, target in ((0, 0), (1, 4), (2, 6), (3, 6), (10, 6)):
        vals = [2 * vp(a, 2) + i * v2 for i, a in enumerate(g)]
        check(min(vals) == target and vals.count(target) == 1, "quartic shell")
    D, C, w = cutoff(2, 2, 6, 1)
    # S(m)/2 is a polynomial circuit; do not expand its massive degree.
    check(w[-1] == 2 and D == 2 and C == 3, "quartic cutoff terminal")
    for t in (0, 4, 6):
        check(w[t] - 2 * C * sum((j - t) * w[j] for j in range(t + 1, 7)) >= 2, "quartic cutoff")
    check(prod((1 - 0 ** (D * C)) ** k for k in w) == 1, "separator numerator at root")
    # Mixed prime fibers: root a of X^3-X-1; at 5 a linear factor and one irreducible quadratic.
    # b=(a-2)/5 is integral at the linear prime (simple root 2) but not the quadratic one.
    f = [-1, -1, 0, 1]
    check(rem(f, [-2, 1], 5) == [0], "mixed linear factor")
    check(rem(f, [3, 2, 1], 5) == [0], "mixed quadratic factor")
    check(all((x * x + 2 * x + 3) % 5 for x in range(5)), "mixed quadratic irreducible")
    # A mixed split/quartic example for n=2, also certifying exact interpolation.
    m = [6, 3, 3, 0, 1]
    check(all(a % 3 == 0 for a in m[:-1]) and m[0] % 9 != 0, "Eisenstein at three")
    check([a % 2 for a in m] == mul([0, 1], cubic), "mixed factor degrees 1+3")
    b = [1, 1, 1, 1, 1]
    z = mul(b, m)
    z[1] += 1  # @18
    check(rem(z, psi, 2) == [0], "mixed integral-valued witness")
    check(rem(z, m) == [0, 1], "exact evaluation at mixed prime")
    # Three-variable squareclass independence control: distinguish 2, 5 and -1.
    check(degree((2, 5, -1), 2) == 8, "all dyadic squareclasses")
    return len(psi) - 1


def run():
    c = tower_tests()
    return (c[0], c[1], approximants(), layer_tests(), sep_tests())


MUT = {
    1: ("-= q * x", "+= q * x"),
    2: ("* 2 * q", "* 3 * q"),
    3: ("- a[i][j]", "+ a[i][j]"),
    4: ("i * f[i]", "i * f[i] + 1"),
    5: ("2 ** n *", "3 ** n *"),
    6: ("rad % 4 == 1", "rad % 4 == 3"),
    7: ("5: 2", "5: 0"),
    8: ("+ int(", "+ 0 * int("),
    9: ("s ^ a", "s | a | 8"),
    10: ("m // 2", "m"),
    11: ("pow(2 * b * c", "pow(b * c"),
    12: ("-17 *", "-89 *"),
    13: ("c * c - p", "c * c + p"),
    14: ("p ** D - 1", "p ** D"),
    15: ("n * (H +", "n * (H -"),
    16: ("[0, -1, 1]", "[1, -1, 1]"),
    17: ("a * comb", "(a + 1) * comb"),
    18: ("+= 1", "-= 1"),
}


def flags():
    return (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)


def mutations():
    source = Path(__file__).read_bytes()
    check(b"\r" not in source and source.isascii(), "source envelope")
    lines = source.decode("ascii").splitlines(True)
    check(max(len(s.rstrip("\n")) for s in lines) <= 115, "line width")
    tree = ast.parse(source)
    bad = (ast.Div, ast.Assert)
    check(not any(isinstance(t, bad) for t in ast.walk(tree)), "syntax gate")
    check(not any(isinstance(t, ast.Constant) and isinstance(t.value, float) for t in ast.walk(tree)), "no floats")
    check(flags()[0:2] == (1, 1), "pass -B -S")
    env = os.environ.copy()
    env["VERIFY_FLAGS"] = ",".join(str(int(i)) for i in flags())
    args = [sys.executable, "-B", "-S"] + ["-O"] * sys.flags.optimize
    with tempfile.TemporaryDirectory() as td:
        dst = Path(td).joinpath("subject.py")
        dst.write_bytes(source)
        base = subprocess.run(args + [str(dst), "--child"], capture_output=True, env=env, timeout=30)
        check(base.returncode == 0 and base.stdout == b"BASE_OK\n" and base.stderr == b"", "child control")
        for j, (a, b) in sorted(MUT.items()):
            tag = "  # @%02d" % j
            ids = [i for i, line in enumerate(lines) if tag in line]
            check(len(ids) == 1, "unique target")
            i = ids[0]
            check(lines[i].count(a) == 1, "single expression")
            copy = list(lines)
            copy[i] = copy[i].replace(a, b)
            check(sum(s != t for s, t in zip(lines, copy)) == 1, "physical one-line mutation")
            dst.write_bytes("".join(copy).encode("ascii"))
            r = subprocess.run(args + [str(dst), "--child"], capture_output=True, env=env, timeout=30)
            check(r.returncode == 19 and r.stdout == b"" and r.stderr.startswith(b"CHECK:"), "mutant %d" % j)
    return len(MUT)


if __name__ == "__main__":
    if sys.argv[1:] == ["--child"]:
        seen = ",".join(str(int(i)) for i in flags())
        if os.environ.get("VERIFY_FLAGS") != seen:
            sys.exit(27)
        try:
            run()
        except ValueError as exc:
            sys.stderr.write(str(exc) + "\n")
            sys.exit(19)
        print("BASE_OK")
    else:
        check(sys.argv[1:] in ([], ["--mutate"]), "arguments")
        print("fields-primes=%d good-factorizations=%d approximants=%d shells=%d separator-degree=%d" % run())
        if sys.argv[1:]:
            print("physical one-line mathematical mutants rejected=%d; inherited flags verified" % mutations())
