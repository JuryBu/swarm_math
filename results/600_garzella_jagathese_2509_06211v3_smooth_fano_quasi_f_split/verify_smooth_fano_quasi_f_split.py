"""Exact certificates for bounded compositions and Fermat hypersurfaces."""

import ast
import collections
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def check(test, name):
    if not test:
        raise Mismatch(name)


def choose(a, b):
    if b < 0 or a < b:
        return 0
    return math.comb(a, b)


def bounded(n, s, p):
    total = 0
    for j in range(min(n, s // p) + 1):
        sign = (-1) ** j
        top = s - j * p + n - 1
        total += sign * choose(n, j) * choose(top, n - 1)
    return total


def lhs(n, d):
    return choose(n + d - 1, d) - n * n + 1


def margin(n, d, p):
    return bounded(n, d * (p - 1), p) - lhs(n, d)


def histogram(n, p):
    return collections.Counter(sum(t) for t in itertools.product(range(p), repeat=n))


def total8(n):
    value = 0
    for j in range(5):
        ones = 8 - 2 * j
        value += choose(n, j) * choose(n - j, ones)
    return value


def newton(values):
    coeff = []
    while values:
        coeff.append(values[0])
        values = [b - a for a, b in zip(values, values[1:])]
    return tuple(coeff)


def generator(n, d, j):
    return tuple(d if i == j else 0 for i in range(n))


def jacobian_chart(n, d, p, j):
    rows = []
    for i in range(n):
        e = generator(n, d, i)
        if e[j]:
            deriv = tuple(v - int(h == j) for h, v in enumerate(e))
            chart = deriv[:j] + deriv[j + 1:]
            rows.append((chart, e[j] % p))
    return rows


def diagonal_power(n, d, k, p):
    zero = (0,) * n
    terms = {zero: 1}
    for _ in range(k):
        new = {}
        for key, c in terms.items():
            for j in range(n):
                a = list(key)
                a[j] += d
                u = tuple(a)
                new[u] = (new.get(u, 0) + c) % p
        terms = {u: v for u, v in new.items() if v}
    return terms


def in_frob(e, p):
    return any(a >= p for a in e)


def cap(n, d, p):
    return n * ((p - 1) // d)


def profile(n, d, p):
    f = diagonal_power(n, d, p - 2, p)
    return len(f), sum(not in_frob(e, p) for e in f)


def multinomial(parts):
    return math.factorial(sum(parts)) // math.prod(math.factorial(a) for a in parts)


def witness(n, d, p):
    a = (p - 1) // d
    h = tuple(2 * a + int(j < 3) for j in range(n))
    check(n * a == p - 2 and d < n, "critical input")
    check(sum(h) == 2 * p - 1 and max(h) < p, "critical residues")
    b = tuple(p - 1 - d * t % p for t in h)
    e = tuple(p * a + t for t in h)
    check(sum(e) == p * p - 1 and max(e) < p * p, "raw Witt degree")
    q = multinomial(e)
    check(q % p == 0 and q % (p * p) != 0, "exactly one carry")
    check(sum(t % p for t in e) > p - 1, "zero Frobenius correction")
    check(all((d * t + v) % p == p - 1 for t, v in zip(e, b)), "trace residues")
    target = tuple((d * t + v - p + 1) // p for t, v in zip(e, b))
    check(max(target) < p, "surviving trace monomial")
    if p == 7:
        raw = 0
        for part in itertools.product(*(range(x + 1) for x in h)):
            if sum(part) == p:
                rem = tuple(t - j for t, j in zip(h, part))
                raw += (multinomial(part) // p) * multinomial(rem)
        check(raw == multinomial(h) // p, "direct mixed Witt convolution")
        g = diagonal_power(n, d, p - 1, p)
        check(all(any((v + w) % p != p - 1 for v, w in zip(key, b)) for key in g), "direct trace kernel")
    alt = -(multinomial(h) // p) * multinomial([a] * n)
    check((q // p - alt) % p == 0, "independent Witt product rule")
    return (q // p) % p, target


def exact_tests():
    for n, d, p in ((5, 4, 7), (9, 6, 11), (9, 7, 11), (9, 8, 11), (7, 6, 23)):
        c, t = witness(n, d, p)
        if (n, d, p) == (5, 4, 7):
            check(t == (5, 5, 5, 5, 5), "characteristic seven trace")
        check(c == {7: 2, 11: 4, 23: 10}[p], "raw coefficient control")
        check(c != 0 and min(t) >= d * ((p - 1) // d), "Witt coefficient")
    for n, p in itertools.product(range(1, 6), (2, 3, 5, 7)):
        h = histogram(n, p)
        check(sum(h.values()) == p ** n, "ambient box")
        for s in range(-1, n * (p - 1) + 3):
            check(bounded(n, s, p) == h[s], "inclusion exclusion")
            check(h[s] == h[n * (p - 1) - s], "box symmetry")
    for p in (2, 3, 5, 7):
        check(bounded(5, 4 * (p - 1), p) == choose(p + 3, 4), "complement on quartics")
    check(tuple(margin(5, 4, p) for p in (2, 3, 5, 7)) == (-41, -31, 24, 164), "threefold margins")
    h = histogram(7, 3)
    check(h[8] == 357 and lhs(7, 4) == 162 and margin(7, 4, 3) == 195, "fivefold")
    check(h[6] == h[8] and h[1] == 7 and h[14] == 1, "seven-variable box")
    for n in range(1, 27):
        check(total8(n) == bounded(n, 8, 3), "multinomial certificate")
    dif = newton([margin(n, 4, 3) for n in range(7, 16)])
    check(dif == (195, 645, 1007, 998, 665, 297, 85, 14, 1), "Newton coefficients")
    for t in range(32):
        check(sum(c * choose(t, k) for k, c in enumerate(dif)) == margin(t + 7, 4, 3), "Newton basis")
    check([margin(n, 4, 3) for n in range(4, 8)] == [-19, -31, -1, 195], "sharp cutoff")
    for n in range(2, 16):
        for d in range(1, n):
            vals = [bounded(n, d * b, b + 1) for b in range(1, 6)]
            check(all(a < b for a, b in zip(vals, vals[1:])), "strict dilation growth")
            check((margin(n, d, 2) > 0) == (d <= 2), "binary regime")
        for d in range(n, n + 5):
            check((margin(n, d, 5) > 0) == (n == d == 2), "non-Fano edge")
    for n, d, p in ((7, 4, 3), (8, 4, 3), (10, 6, 5), (12, 8, 7), (16, 12, 11)):
        check(margin(n, d, p) > 0 and d < n and d % p == 1, "smooth Fano numerical examples")
        for j in range(n):
            check(jacobian_chart(n, d, p, j) == [((0,) * (n - 1), 1)], "unit partial on chart")
        for j in range(n):
            e = generator(n, d, j)
            check(in_frob(e, p) and sum(e) == d, "ideal generators")
        check(cap(n, d, p) == 0 and p - 2 > 0, "height obstruction for all lengths")
    for p in (11, 13, 17, 19, 23, 29, 31):
        d = (p + 1) // 2
        n = d + 1
        check(cap(n, d, p) == n < p - 2, "large-characteristic family obstruction")
        check(bounded(n, d * (p - 1), p) == choose(n + p - 2, n - 1), "complement degree")
        check(margin(n, d, p) > 0 and d < p, "index-one family")
        for j in range(n):
            check(jacobian_chart(n, d, p, j) == [((0,) * (n - 1), d)], "index-one unit partial")
    check(lhs(7, 6) == 876 and margin(7, 6, 11) == 7132, "characteristic eleven")
    check(profile(7, 6, 11) == (5005, 0), "all five thousand and five coefficients obstruct")
    for n, d, p in ((7, 4, 3), (4, 6, 5), (5, 4, 5), (5, 4, 7), (3, 3, 5)):
        f = diagonal_power(n, d, p - 2, p)
        k = p - 2
        check(len(f) == choose(n + k - 1, k), "full support")
        for e, c in f.items():
            check(all(a % d == 0 for a in e) and sum(e) == k * d, "power support")
            denom = math.prod(math.factorial(a // d) for a in e)
            check(c == (math.factorial(k) // denom) % p, "power coefficients")
        check(all(in_frob(e, p) for e in f) == (cap(n, d, p) < k), "capacity obstruction")
    check(profile(7, 4, 3) == (7, 0), "all Witt lengths via the published criterion")
    check(profile(4, 6, 5) == (20, 0) and profile(5, 4, 5) == (35, 10), "positive and negative controls")
    check(not in_frob((2, 2, 2), 3) and in_frob((3, 0, 0), 3), "strict threshold test")
    check(cap(3, 5, 5) == 0, "open-bound divisibility edge")
    check(cap(5, 4, 7) == 5 and cap(5, 4, 5) == 5, "diagonal capacity controls")
    check(generator(4, 6, 2) == (0, 0, 6, 0), "coordinate unit")
    check(jacobian_chart(3, 6, 3, 2) == [((0, 0), 0)], "singular comparator")


# MUTATIONS
CHANGES = [
    ('(-1) ** j',
     '1 ** j'),
    ('s // p) + 1',
     's // p)'),
    ('s - j * p + n - 1',
     's - j * p + n'),
    ('choose(top, n - 1)',
     'choose(top, n)'),
    ('choose(n, j) * choose(top',
     'choose(n + 1, j) * choose(top'),
    ('choose(n + d - 1, d)',
     'choose(n + d, d)'),
    ('- n * n + 1',
     '- n * n'),
    ('d * (p - 1), p) - lhs',
     'd * p, p) - lhs'),
    ('for j in range(5):',
     'for j in range(4):'),
    ('ones = 8 - 2 * j',
     'ones = 8 - j'),
    ('choose(n - j, ones)',
     'choose(n, ones)'),
    ('coeff.append(values[0])',
     'coeff.append(values[-1])'),
    ('b - a for a, b',
     'a - b for a, b'),
    ('tuple(d if i == j',
     'tuple(d if i != j'),
    ('rows.append((chart, e[j] % p))',
     'rows.append((chart, e[j] % (p + 1)))'),
    ('deriv[:j] + deriv[j + 1:]',
     'deriv[:j] + deriv[j:]'),
    ('for _ in range(k):',
     'for _ in range(k + 1):'),
    ('a[j] += d',
     'a[j] += 1'),
    ('(new.get(u, 0) + c) % p',
     '(new.get(u, 0) + c) % (p + 1)'),
    ('return any(a >= p for a in e)',
     'return any(a > p for a in e)'),
    ('return any(a >= p for a in e)',
     'return all(a >= p for a in e)'),
    ('n * ((p - 1) // d)',
     '(n * (p - 1)) // d'),
    ('n * ((p - 1) // d)',
     'n * (p // d)'),
    ('return len(f), sum(not in_frob',
     'return len(f), sum(in_frob'),
    ('f = diagonal_power(n, d, p - 2, p)\n    return len(f)',
     'f = diagonal_power(n, d, p - 1, p)\n    return len(f)'),
    ('zero = (0,) * n',
     'zero = (1,) * n'),
    ('for t in itertools.product(range(p), repeat=n)',
     'for t in itertools.product(range(p + 1), repeat=n)'),
    ('terms = {zero: 1}',
     'terms = {zero: 2}'),
    ('d if i == j else 0',
     'd if i == j else 1'),
    ('a < b:\n        return 0',
     'a < b:\n        return 1'),
    ('int(j < 3)',
     'int(j < 2)'),
    ('p * a + t for t in h',
     'p * a - t for t in h'),
    ('p - 1 - d * t % p for t in h',
     'p - 1 - t % p for t in h'),
    ('alt = -(multinomial(h) // p)',
     'alt = (multinomial(h) // p)'),
    ('sum(t % p for t in e) > p - 1',
     'sum(t % p for t in e) <= p - 1'),
    ('return (q // p) % p, target',
     'return q % p, target'),
]



def selfaudit(path):
    data = path.read_bytes()
    check(data.isascii() and b"\r" not in data and data.endswith(b"\n"), "format")
    check(max(map(len, data.splitlines())) <= 115, "width")
    excluded = (ast.Div, ast.Assert)
    check(not any(isinstance(a, excluded) for a in ast.walk(ast.parse(data))), "syntax")
    check(not any(isinstance(a, ast.Constant) and isinstance(a.value, float)
                  for a in ast.walk(ast.parse(data))), "inexact literals")


def mutate(path):
    data = path.read_text(encoding="ascii")
    head, sep, tail = data.partition("# MUTATIONS")
    flags = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(CHANGES):
            check(head.count(old) == 1, "nonunique mutation: " + old)
            altered = head.replace(old, new, 1) + sep + tail
            check(sum(a != b for a, b in zip(data.splitlines(), altered.splitlines())) == 1, "physical mutation")
            dst = pathlib.Path(tmp, "test_" + str(i) + ".py")
            dst.write_bytes(altered.encode("ascii"))
            cmd = [sys.executable]
            if flags[0]:
                cmd.append("-B")
            if flags[1]:
                cmd.append("-S")
            cmd.extend(["-O"] * flags[2])
            cmd.extend([str(dst), "--child", str(tuple(map(int, flags)))])
            env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
            res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env)
            check(res.returncode == 47 and res.stdout.startswith(b"MATH:") and not res.stderr,
                  "mutation survived or crashed: " + old)
    check(len(CHANGES) >= 25, "coverage")


def main():
    path = pathlib.Path(__file__)
    if len(sys.argv) == 3 and sys.argv[1] == "--child":
        f = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if sys.argv[2] != str(tuple(map(int, f))):
            return 88
        try:
            exact_tests()
        except Mismatch as exc:
            print("MATH:" + str(exc))
            return 47
        return 0
    selfaudit(path)
    exact_tests()
    if sys.argv[1:] == ["--mutate"]:
        mutate(path)
    else:
        check(not sys.argv[1:], "unexpected options")
    print("PASS: bounded compositions; (7,4,3): 162 < 357; smooth diagonal; all-height obstruction.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
