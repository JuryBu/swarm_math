"""Offline coefficient, trace, chart and mutation checks; run with -B -S, optionally -O and --mutate."""
import ast
from collections import Counter
from functools import lru_cache
from itertools import product
from math import comb, factorial, gcd, isqrt, prod
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Discrepancy(Exception):
    pass


def check(ok, label):
    if not ok:
        raise Discrepancy(label)


def prime(v):
    return v >= 2 and all(v % t for t in range(2, isqrt(v) + 1))  # [01]


def bounded(n, s, p):
    if s < 0:
        return 0
    terms = []
    for j in range(min(n, s // p) + 1):  # [02]
        stars = s - p * j  # [03]
        size = comb(n, j) * comb(stars + n - 1, n - 1)  # [04]
        terms.append((-1) ** j * size)  # [05]
    return sum(terms)


def parameter(n, d):
    return comb(n - 1 + d, d) - n * n + 1  # [06]


def count_tests():
    check([x for x in range(11, 102) if prime(x)] ==
          [11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101], "primes")
    for n in range(1, 6):
        for p in [2, 3, 5, 7]:
            oracle = Counter(map(sum, product(range(p), repeat=n)))
            for s in range(-1, n * (p - 1) + 3):
                check(bounded(n, s, p) == oracle[s], "stars")
    check((parameter(7, 4), bounded(7, 8, 3)) == (162, 357), "quartic")
    row = [bounded(i, 8, 3) - parameter(i, 4) for i in range(7, 16)]
    dif = []
    while row:
        dif.append(row[0])
        row = [r - l for l, r in zip(row, row[1:])]  # [07]
    check(dif == [195, 645, 1007, 998, 665, 297, 85, 14, 1], "quartic")
    for p in range(11, 102):
        if not prime(p):
            continue
        d = (p + 1) // 2  # [08]
        n = d + 1  # [09]
        s = d * (p - 1)  # [10]
        expected = comb(n + p - 2, p - 1)  # [11]
        check((d * 2, n - d) == (p + 1, 1), "family")
        check(bounded(n, s, p) == expected and expected > parameter(n, d), "family")
        check(n * ((p - 1) // d) < p - 2, "family")
        chart(d, [1] * n, p)


def chart(d, weights, p):
    # On chart i the partial_i f after setting x_i=1 is a nonzero constant.
    for c in weights:
        scale = (d * c) % p  # [12]
        check(scale != 0 and scale == (sum([c] * d) % p), "charts")


def occupancy(n, degree, copies, p):
    # Multiply powers of a sum in the monomial quotient, aggregating unordered exponent vectors.
    layer = {(0,) * n: 1}
    for unused in range(copies):
        fresh = Counter()
        for key, coeff in layer.items():
            for i in range(n):
                if degree * (key[i] + 1) < p:  # [13]
                    nxt = list(key)
                    nxt[i] += 1
                    fresh[tuple(sorted(nxt))] += coeff
        layer = {k: v for k, v in fresh.items()}
    # Counts aggregate distinguishable monomials over Z, not yet reduced over the field.
    for key, total in layer.items():
        orbit = factorial(n) // prod(factorial(v) for v in Counter(key).values())
        check(total % orbit == 0 and (total // orbit) % p != 0, "occupancy")
    return bool(layer)


def jacobian_tests():
    chart(4, list(range(1, 3)) + [1] * 5, 3)
    for p in [3, 5, 7, 11]:
        for n in range(3, 10):
            for d in range(1, 10):
                if gcd(d, p) == 1:
                    chart(d, [1 + i % (p - 1) for i in range(n)], p)
                for k in (p - 2, p - 1):
                    check(occupancy(n, d, k, p) == (k <= n * ((p - 1) // d)), "occupancy")
    for p in [5, 7]:
        for k in range(p - 1):
            # f=x^3 y-z^4. k copies of the first term in f^(p-2).
            check(max(3 * k, k, 4 * (p - 2 - k)) >= p, "singular-boundary")


def poly_product(A, B, m):
    out = Counter()
    for i, a in A.items():
        for j, b in B.items():
            k = tuple(x + y for x, y in zip(i, j))
            out[k] = (out[k] + a * b) % m  # [14]
    return {k: v for k, v in out.items() if v}


def poly_power(A, e, n, m):
    out = {(0,) * n: 1}
    for unused in range(e):
        out = poly_product(out, A, m)
    return out


def delta_exact(A, n, p):
    # Canonical mixed Witt polynomial using fixed integer coefficient lifts mod p^2.
    power = Counter(poly_power(A, p, n, p * p))
    lifted = Counter()
    for k, a in A.items():
        lifted[tuple(p * t for t in k)] += a ** p  # [15]
    values = {}
    for k in power.keys() | lifted.keys():
        val = (power[k] - lifted[k]) % (p * p)  # [16]
        check(val % p == 0, "ghost")
        values[k] = val // p  # [17]
    return values


def witt_toy():
    for p in [3, 5]:
        A = {(1, 0): 2, (0, 1): 1}
        g = poly_power(A, p - 1, 2, p * p)
        for J in [A, g]:
            delta = delta_exact(J, 2, p)
            # Integer identity checked by evaluation modulo p^2 at all integer inputs 1,...,p.
            for i, j in product(range(1, p + 1), repeat=2):
                terms = [v * i ** a * j ** b for (a, b), v in J.items()]
                value = sum(v * i ** a * j ** b for (a, b), v in delta.items())
                check((sum(terms) ** p - sum(t ** p for t in terms) - p * value) % (p * p) == 0, "ghost")
        left = delta_exact(g, 2, p)
        right = poly_product(poly_power(A, p * (p - 2), 2, p), delta_exact(A, 2, p), p)
        for k in left.keys() | right.keys():
            if any(t % p for t in k):
                check((left.get(k, 0) + right.get(k, 0)) % p == 0, "delta-rule")


def coeff(v):
    # Exact multinomial via labelled insertions, no prime arithmetic.
    t = 0
    answer = 1
    for k in v:
        t += k  # [18]
        answer *= comb(t, k)  # [19]
    return answer


def split_dp(h, p):
    # Coefficient of degree h in (sum y)^(p-1)*(sum y)^p, using TWO independently labelled rows.
    # No pure term of the second row fits h. DP enumerates all choices k_i+v_i=h_i.
    dp, used = {0: 1}, 0
    for digit in h:
        nex = Counter()
        for k, multiplicity in dp.items():
            for left in range(digit + 1):  # [20]
                r = digit - left  # [21]
                if k + left <= p - 1 and used - k + r <= p:
                    ways = comb(k + left, left) * comb(used - k + r, r)  # [22]
                    nex[k + left] += multiplicity * ways
        dp = nex
        used += digit
    return dp.get(p - 1, 0)



def weak(total, length):
    if length == 1:
        yield (total,)
    else:
        for first in range(total + 1):
            for tail in weak(total - first, length - 1):
                yield (first,) + tail


@lru_cache(None)
def direct_ghost(n, p, E):
    # Convolution over ALL terms k of G. For v=E-k, subtract the pure term of G^p if present.
    # Factors c^E can be put back at the end because the canonical ghost is multihomogeneous.
    # Integer factorial table is independent of the labelled-insertion multinomial function.
    fac = [factorial(i) for i in range(p * p)]
    m = p * p
    value = 0
    for k in weak(p - 1, n):
        rem = tuple(t - j for t, j in zip(E, k))
        if min(rem) < 0:
            continue
        t = fac[p * (p - 1)] // prod(fac[z] for z in rem)
        if not any(z % p for z in rem):
            pure = fac[p - 1] // prod(fac[z // p] for z in rem)
            t -= pure ** p
        check(t % p == 0, "direct-ghost")
        value += (fac[p - 1] // prod(fac[j] for j in k)) * ((t % m) // p)
    return value % p


def witness(n, d, p, c):
    a = (p - 1) // d
    check(n * a == p - 2 and d < n and gcd(d, p) == 1, "capacity")
    h = tuple(2 * a + int(i < 3) for i in range(n))  # [23]
    check(sum(h) == 2 * p - 1 and max(h) < p, "digits")
    b = tuple((p - 1 - d * t) % p for t in h)  # [24]
    roots = tuple(((p - 1 - v) * pow(d, -1, p)) % p for v in b)  # [25]
    check(roots == h and sum(roots) > p - 1, "kernel")
    E = tuple(p * a + t for t in h)  # [26]
    check(sum(E) == p * p - 1 and all(e // p == a for e in E), "exponents")
    q = coeff(E)
    check(q % p == 0 and q % (p * p) != 0, "valuation")
    # Global ghost expansion (G^p-phi(G))*G: phi(G)*G cannot reach E by the residue test.
    w = prod(pow(cj, e, p) for cj, e in zip(c, E)) % p  # [27]
    main = ((q // p) * w) % p  # [28]
    # Independent product-rule representative: -f^(p*(p-2)) g Delta_1(f).
    coeff_u = factorial(p - 2) // (factorial(a) ** n)  # [29]
    split = split_dp(h, p)
    check(split % p == 0 and split % (p * p) != 0, "mixed")
    weight_h = prod(pow(cj, hi + a, p) for cj, hi in zip(c, h))
    other = (-coeff_u * (split // p) * weight_h) % p  # [30]
    check(other == main and main != 0, "comparison")
    if p <= 11:
        check(direct_ghost(n, p, E) * w % p == main, "direct-ghost")
    raw = tuple(d * e + v for e, v in zip(E, b))  # [31]
    check(all(t % p == p - 1 for t in raw), "trace")
    T = tuple((t - (p - 1)) // p for t in raw)  # [32]
    check(T == tuple(d * a + d * hi // p for hi in h) and all(0 <= j < p for j in T), "trace")
    check(not any(x >= p for x in T), "trace")
    return main, T


def witness_tests():
    cases = []
    for p in [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]:
        for n in range(3, p):
            for d in range(2, n):
                if n * ((p - 1) // d) == p - 2:
                    cases.append((n, d, p))
    check((5, 4, 7) in cases and (9, 8, 11) in cases, "coverage")
    check(any((p - 1) // d > 1 for n, d, p in cases), "coverage")
    for n, d, p in cases:
        w, T = witness(n, d, p, [1] * n)
        witness(n, d, p, [1 + (j + 1) % (p - 1) for j in range(n)])
        if p == 11:
            expected = {6: (7,) * 9, 7: (8,) * 9, 8: (10,) * 3 + (9,) * 6}
            check(w == 4 and T == expected[d], "eleven")


def checks():
    count_tests()
    jacobian_tests()
    witt_toy()
    witness_tests()


# IDs select physical lines, replacement pairs change mathematical expressions only.
CHANGES = [
    ("isqrt(v) + 1", "isqrt(v)", "primes"),
    ("s // p) + 1", "s // p)", "stars"),
    ("s - p * j", "s - (p - 1) * j", "stars"),
    ("comb(n, j)", "1", "stars"),
    ("(-1) ** j", "1", "stars"),
    ("n * n + 1", "n * n", "quartic"),
    ("r - l", "l - r", "quartic"),
    ("(p + 1)", "(p - 1)", "family"),
    ("d + 1", "d + 2", "family"),
    ("p - 1", "p - 2", "family"),
    ("n + p - 2", "n + p - 1", "family"),
    ("d * c", "d + c", "charts"),
    ("< p", "<= p", "occupancy"),
    ("+ a * b", "- a * b", "ghost"),
    ("a ** p", "a", "ghost"),
    ("power[k] - lifted[k]", "lifted[k] - power[k]", "ghost"),
    ("val // p", "val % p", "ghost"),
    ("t += k", "t += k + 1", "valuation|comparison"),
    ("comb(t, k)", "1", "valuation"),
    ("digit + 1", "digit", "mixed|comparison"),
    ("digit - left", "digit - left + 1", "mixed|comparison"),
    ("comb(k + left, left)", "1", "mixed|comparison"),
    ("i < 3", "i < 2", "digits"),
    ("p - 1 - d", "p - 2 - d", "kernel"),
    ("p - 1 - v", "p - v", "kernel"),
    ("p * a", "p * a + 1", "exponents"),
    ("pow(cj, e, p)", "pow(cj, e + 1, p)", "comparison"),
    ("q // p", "q % p", "comparison"),
    ("factorial(p - 2)", "factorial(p - 1)", "comparison"),
    ("-coeff_u", "coeff_u", "comparison"),
    ("d * e + v", "d * e + v + 1", "trace"),
    ("(p - 1)", "(p + 1)", "trace"),
]


def mode():
    f = sys.flags
    return "%d:%d:%d" % (f.dont_write_bytecode, f.no_site, f.optimize)


def source_checks(data):
    check(data.isascii() and b"\r" not in data and data.endswith(b"\n"), "format")
    check(max(map(len, data.splitlines())) <= 115 and not data.startswith(b"#!"), "format")
    tree = ast.parse(data)
    for node in ast.walk(tree):
        check(not isinstance(node, (ast.Assert, ast.Div)), "format")
        check(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "format")


def mutants():
    data = Path(__file__).read_bytes()
    source_checks(data)
    lines = data.decode("ascii").splitlines(True)
    flags = (["-B"] if sys.flags.dont_write_bytecode else []) + (["-S"] if sys.flags.no_site else [])
    flags.extend(["-O"] * sys.flags.optimize)
    with tempfile.TemporaryDirectory() as td:
        for number, (old, new, accepted) in enumerate(CHANGES, 1):
            suffix = "# [%02d]" % number
            hits = [i for i, line in enumerate(lines) if line.rstrip().endswith(suffix)]
            check(len(hits) == 1, "target")
            i = hits[0]
            check(lines[i].count(old) == 1, "target")
            copy = list(lines)
            copy[i] = copy[i].replace(old, new)
            dest = Path(td).joinpath("candidate_%02d.py" % number)
            dest.write_bytes("".join(copy).encode("ascii"))
            cmd = [sys.executable] + flags + [str(dest), "--child", mode()]
            result = subprocess.run(cmd, cwd=td, capture_output=True, timeout=180)
            allowed = [("FAIL " + mode() + " " + s + "\n").encode("ascii") for s in accepted.split("|")]
            if result.returncode != 73 or result.stderr or result.stdout not in allowed:
                details = (number, result.returncode, result.stdout, result.stderr)
                raise RuntimeError("mutant %d: %r %r %r" % details)


def run():
    if len(sys.argv) == 3 and sys.argv[1] == "--child":
        if mode() != sys.argv[2]:
            return 74
        try:
            checks()
        except Discrepancy as ex:
            print("FAIL", mode(), ex)
            return 73
        return 0
    if sys.argv[1:] not in ([], ["--mutate"]):
        return 2
    source_checks(Path(__file__).read_bytes())
    checks()
    if sys.argv[1:]:
        mutants()
    print("PASS: counts, charts, bounded powers, Witt ghost, mixed traces and diagonal twists.")
    return 0


if __name__ == "__main__":
    sys.exit(run())
