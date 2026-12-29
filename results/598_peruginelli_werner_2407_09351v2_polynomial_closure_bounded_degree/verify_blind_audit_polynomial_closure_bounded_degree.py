"""Offline exact arithmetic audit. Coefficient lists are constant coefficient first."""
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def eq(a, b, tag):
    if a != b:
        raise Mismatch(tag)


def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return trim(out)


def plus(a, b):
    return trim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(max(len(a), len(b)))])


def neg(a):
    return [-v for v in a]


def ev(a, x):
    y = 0
    for c in reversed(a):
        y = x * y + c
    return y


def prime(x):
    return x >= 2 and all(x % t for t in range(2, math.isqrt(x) + 1))


def extend(qs):
    step = 8 * math.prod(qs)  # M01
    return next(step * k + 1 for k in itertools.count(1) if prime(step * k + 1))


def leg(q, p):
    return pow(q, (p - 1) // 2, p)  # M02


def adjoint(poly, q):
    # P(X+sqrt(q)) = A(X)+sqrt(q)B(X); take its conjugate norm.
    a, b = [0] * len(poly), [0] * len(poly)
    for d, v in enumerate(poly):
        for j in range(d + 1):
            k = d - j
            term = v * math.comb(d, j) * q ** (k // 2)  # M03
            (b if k % 2 else a)[j] += term
    return plus(mul(a, a), [-q * v for v in mul(b, b)])  # M04


def basis_value(poly, qs):
    size = 1 << len(qs)
    v = [0] * size
    for coeff in reversed(poly):
        u = [0] * size
        u[0] = coeff
        for i, c in enumerate(v):
            for j, q in enumerate(qs):
                mask = 1 << j
                u[i ^ mask] += c * (q if i & mask else 1)  # M05
        v = u
    return v


def local(qs, p):
    if p == 2:
        eq(all(q % 8 == 1 for q in qs), True, "two-square units")
        return 1  # M06
    if p in qs:
        eq(all(leg(q, p) == 1 for q in qs if q != p), True, "ramified companion")
        return 2  # M07
    return 1 if all(leg(q, p) == 1 for q in qs) else 2  # M08


def tower():
    q3 = extend([17, 89])
    q4 = extend([17, 89, q3])
    eq((q3, q4), (36313, 3516260417), "least congruence primes")
    for init in ([17, 89, q3, q4], [17, 89, 257, 769]):
        pol = [0, 1]
        for r in range(1, 5):
            qs = init[:r]
            q = qs[-1]
            eq(prime(q) and q % 8 == 1, True, "radicand")
            eq(all(leg(q, t) == leg(t, q) == 1 for t in qs[:-1]), True, "reciprocity")
            # Every nonempty radical monomial has odd valuation at some prime.
            ds = {math.prod(row) for k in range(r + 1) for row in itertools.combinations(qs, k)}
            eq(len(ds), 1 << r, "squarefree classes")
            signs = set(itertools.product((1, -1), repeat=r))
            eq(basis_value([0, 1], qs)[1], 1, "radical basis normalization")
            pol = adjoint(pol, q)
            eq((len(pol) - 1, pol[-1]), (len(signs), 1), "conjugate degree")
            eq(basis_value(pol, qs), [0] * (1 << r), "exact annihilator")
            if r == 2:
                eq(pol, [5184, 0, -212, 0, 1], "quartic table")
            eq(local(qs, 2), 1, "split at two")
            for ram in qs:
                eq(local(qs, ram), 2, "ramified degree")
            # Compare with actual squares, not Euler's exponent, on a finite prime grid.
            for p in (v for v in range(3, 252, 2) if prime(v) and v not in qs):
                squares = {i * i % p for i in range(p)}
                eq(local(qs, p), 1 if all(t % p in squares for t in qs) else 2, "unit degree")
            # All possible unramified quadratic-character vectors, independent of a prime cutoff.
            for bits in range(1 << r):
                orbit = {0, bits}
                eq(all({i, i ^ bits} == {j ^ i for j in orbit} for i in range(1 << r)), True, "local orbit")
                eq(len(orbit), 1 if bits == 0 else 2, "quadratic character")
    return q3, q4


def layers(n, p, h, end):
    d = math.lcm(*range(1, n + 1))  # M09
    c = p ** d - 1  # M10
    w = [0] * (end + 1)
    for j in range(end, -1, -1):
        loss = sum((k - j) * w[k] for k in range(j + 1, end + 1))  # M11
        w[j] = n * (h + c * loss)  # M12
    return d, c, w


def factor_floor(t, k, e, c):
    if t > k:
        return Q(0)  # M13
    if t == k:
        return Q(1, e)  # M14
    return c * (t - k)  # M15


def layercheck():
    rows = 0
    for n, p, h, end in itertools.product(range(1, 7), (2, 3, 5), (1, 3), (0, 1, 4, 6)):
        d, c, w = layers(n, p, h, end)
        eq(d, next(m for m in itertools.count(1) if all(m % i == 0 for i in range(1, n + 1))), "lcm")
        eq(c + 1, p ** d, "residue exponent")
        mirror = [n * h, n * h * (1 + n * c)]
        while len(mirror) <= end:
            mirror.append((2 + n * c) * mirror[-1] - mirror[-2])
        eq(w, list(reversed(mirror[:end + 1])), "second difference")
        for e in range(1, n + 1):
            for f in range(1, n // e + 1):
                eq((d % e, c % (p ** f - 1)), (0, 0), "local parameters")
                # All possible in-range t; cases not on the e-lattice give valid formal inequalities too.
                for t in range(end + 2):
                    vals = [factor_floor(t, k, e, c) for k in range(end + 1)]
                    for k, v in enumerate(vals):
                        expected = Q(min(0, t - k) * c) if t != k else Q(1, e)
                        eq(v, expected, "factor signs")
                    total = sum(a * b for a, b in zip(w, vals))
                    if t <= end:
                        eq(total >= h, True, "shell integrality")
                        if e == n:
                            eq(total, h, "sharp formal floor")
                    else:
                        eq(total, 0, "outer shell")
                    rows += 1
        t = Q(2 * end + 1, 2)
        eq(all(factor_floor(t, k, 1, c) == 0 for k in range(end + 1)), True, "fractional outer shell")
    return rows


def lowbits(a):
    return [x % 2 for x in a]


def polyrem(a, b):
    a = list(a)
    while len(a) >= len(b) and a != [0]:
        top = a[-1]
        shift = len(a) - len(b)
        a = plus(a, [0] * shift + [-top * x for x in b])
    return a


def two_val(k):
    if k == 0:
        raise ValueError("infinite valuation")
    return (abs(k) & -abs(k)).bit_length() - 1


def translate(a, b):
    return [sum(c * math.comb(j, i) * b ** (j - i) for j, c in enumerate(a) if j >= i) for i in range(len(a))]


def examples():
    m = [6, 3, 3, 0, 1]  # M16
    g = [1, 1, 0, 1]  # M17
    eq(lowbits(m), mul([0, 1], g), "separable split")
    eq((ev(g, 0) % 2, ev(g, 1) % 2, g[0]), (1, 1, 1), "irreducible residual cubic")
    eq((all(v % 3 == 0 for v in m[:-1]), m[0] % 9 != 0, m[-1]), (True, True, 1), "Eisenstein")
    q = [0, -1, 0, 0, 1]  # M18
    r = [0, -1, 1]  # M19
    num = mul(q, r)
    lifted = plus([0, 1], mul([1] * 5, m))  # M20
    diff = plus(lifted, [0, 0] + neg(num))
    eq(all(c % 2 == 0 for c in diff), True, "residual multiple")
    eq(polyrem(lifted, m), [0, 1], "exact evaluation")
    for rpoly in ([0, 1], [1, 1], [1, 1, 1]):
        eq(trim(lowbits(polyrem(q, rpoly))), [0], "unramified separator")
    for k in (0, 1):
        eq((ev(q, k) % 2, ev(r, k) % 2), (0, 0), "ramified separator")
    vd = Q(1, 3)  # M21
    # Reduction in the ramified cubic Q_2[z], z^3=2. Normed valuation is termwise min (distinct cosets).
    pp = polyrem(num, [-2, 0, 0, 1])
    val = min(two_val(c) + j * vd for j, c in enumerate(pp) if c) - 1
    eq(val, Q(-1, 3), "cubic pole")
    eq(any(lowbits(polyrem(num, g))), True, "inert cubic unit numerator")
    eq((two_val(m[0]), two_val(m[1])), (1, 0), "linear valuation")
    quartic = [1, 0, -10, 0, 1]  # M22
    eq(quartic, adjoint(adjoint([0, 1], 2), 3), "bad quartic")
    co = translate(quartic, 1)  # M23
    eq(co, [-8, -16, -4, 4, 1], "quartic expansion")
    for t, result in ((0, 0), (Q(1, 2), 2), (1, 3), (2, 3), (Q(9, 2), 3)):
        terms = sorted(two_val(c) + i * t for i, c in enumerate(co))
        eq((terms[0], terms[0] != terms[1]), (result, True), "unique minimum")
    d, c, w = layers(2, 2, 1, 6)
    for v in (0, 2, 3):
        eq(sum(z * factor_floor(d * v, k, 2, c) for k, z in enumerate(w)) >= 1, True, "quartic kill")
    eq(ev(quartic, 1), -8, "zero shift")
    return quartic


def resultant(g, coeff):
    # Determinant of the multiplication-by-g operator on the quotient by a monic T.
    t = list(coeff) + [1]
    if len(t) == 2:
        return ev(g, -t[0])  # M24
    a = polyrem(g, t) + [0, 0]
    b = polyrem([0] + g, t) + [0, 0]
    return a[0] * b[1] - a[1] * b[0]  # M25


def test_resultants():
    g = [1, 0, -10, 0, 1]
    # Repeated T=(X-1)^2 has Res=64; no T of degree 1 or 2 can have Res=0 mod 128.
    eq(resultant(g, (-2,)), -23, "linear resultant")
    eq(resultant(g, (1, -2)), 64, "double root")
    for mod in (2, 4, 8, 16, 32, 64):
        eq(resultant(g, (1, -2)) % mod, 0, "nontermination at smaller modulus")
    mod = 128  # M26
    for i in (1, 2):
        eq(any(resultant(g, c) % mod == 0 for c in itertools.product(range(mod), repeat=i)), False, "stopping")
    return 7


def dihmul(a, b, m):
    i, s = a
    j, t = b
    return ((i + (-1) ** s * j) % m, (s + t) % 2)  # M27


def least(n):
    if n == 1:
        return None  # M28
    return next(t for t in itertools.count(n + 1) if not prime(t))  # M29


def groups():
    expected = [None, 4, 4, 6, 6, 8, 8, 9, 10, 12, 12, 14]
    eq([least(n) for n in range(1, 13)], expected, "minimum table")
    for m in range(2, 8):
        elements = list(itertools.product(range(m), range(2)))
        # Regular representation checks the cyclic subgroups, not just the cardinality of G.
        for a in elements:
            order = 1
            v = a
            while v != (0, 0) and order <= 2 * m:
                v = dihmul(v, a, m)
                order += 1
            wanted = 2 if a[1] else m // math.gcd(a[0], m)
            eq(order, wanted, "element orders")
            eq(order <= m, True, "decomposition bound")
            for b in elements:
                eq(dihmul(a, b, m) in elements, True, "group closed")
        eq(dihmul((0, 1), (1, 0), m), ((-1) % m, 1), "inversion")
    return expected


def second_tower():
    eq(adjoint(adjoint([0, 1], 5), -11), [256, 0, 12, 0, 1], "signed tower")
    p, q = 5, -11
    eq((leg(q, p), leg(p, -q)), (1, 1), "companion squares")
    eq((p % 8, q % 8, (p * q) % 8), (5, 5, 1), "one dyadic generator")
    # Each step toggles exactly the next square bit, preserving the previous precision.
    for u in (17, 89, 257, 769):
        x = 1
        for k in range(3, 19):
            if (x * x - u) % (1 << (k + 1)) != 0:
                x += 1 << (k - 1)  # M30
            eq((x * x - u) % (1 << (k + 1)), 0, "dyadic lifting")
    return "dyadic lifts ok"


def cyclotomic():
    # Exact Phi_M(u) by divisor recursion. All its prime divisors checked for exact order on a small grid.
    for m in (3, 4, 6, 8, 10, 12):
        u = 2 * m
        vals = {}
        for j in range(1, m + 1):
            product = math.prod(vals[i] for i in vals if j % i == 0)
            vals[j], rem = divmod(u ** j - 1, product)  # M31
            eq(rem, 0, "cyclotomic quotient")
        x = vals[m]
        divs = []
        t = 2
        while t * t <= x:
            if x % t == 0:
                divs.append(t)
                while x % t == 0:
                    x //= t
            t += 1
        if x > 1:
            divs.append(x)
        for l in divs:
            eq(next(i for i in range(1, m + 1) if pow(u, i, l) == 1), m, "cyclotomic order")
            eq((l - 1) % m, 0, "cyclotomic prime")
    return "orders ok"


def gluing():
    # Exact polynomial in Q[X] for a small two-denominator toy (n=1, a=0). h(a)=1; S(0)=1.
    h = [Q(1), Q(1, 6)]  # M32
    num = list(h)
    for p in (2, 3):
        d, c, w = layers(1, p, 1, 0)
        cutoff = [1] + [0] * (d * c - 1) + [-1]
        num = mul(num, cutoff)
        eq(w, [1], "toy weights")
    eq(ev(num, 0), Q(1), "preserved exact target")
    eq(all(ev(num, x).denominator == 1 for x in range(6)), True, "distinct bad primes")
    return "CRT gluing ok"


def v_int(x, p):
    if x == 0:
        return None
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def concrete_shells():
    # Work in six irreducible quadratic Q_p-algebras, not just the valuation combinatorics.
    # X^2+B*X+A=0; the norm has valuation twice the normalized valuation of an element.
    rows = 0
    for p, a, b, e in ((2, -2, 0, 2), (2, 1, 1, 1), (3, -3, 0, 2), (3, 1, 0, 1),
                       (5, -5, 0, 2), (5, 2, 0, 1)):
        d, c, w = layers(2, p, 2, 3)
        for u, v in itertools.product(range(-3, 4), repeat=2):
            def norm(z, h):
                return z * z - b * z * h + a * h * h

            ny = v_int(norm(u, v), p)
            t = None if ny is None else Q(d * ny, 2)
            z, h = 1, 0
            for dummy in range(d * c):
                z, h = z * u - a * h * v, z * v + u * h - b * h * v
            infinite, total = False, 0
            for k, weight in enumerate(w):
                scale = p ** (k * c)
                value = v_int(norm(scale - z, -h), p)
                if value is None:
                    eq(t, k, "zero shell location")
                    infinite = True
                else:
                    val = Q(value, 2) - k * c
                    if t is None or t > k:
                        eq(val, 0, "actual outer-factor unit")
                    elif t < k:
                        eq(val, c * (t - k), "actual negative factor")
                    else:
                        eq(val >= Q(1, e), True, "actual residue gain")
                    total += val * weight
            if t is None or t > 3:
                eq((infinite, total), (False, 0), "actual outer product")
            else:
                eq(infinite or total >= 2, True, "actual admissible product")
            rows += 1
    return rows


CHECKS = [tower, layercheck, examples, test_resultants, groups, second_tower, cyclotomic, gluing, concrete_shells]

# Each entry replaces one entire executable mathematical line in a separate on-disk file.
# The small index selects the relevant proof family. Oracles are not altered.
CHANGES = [
    (0, "step = math.prod(qs)"),
    (0, "return pow(q, (p + 1) // 2, p)"),
    (0, "term = v * math.comb(d, j) * q ** ((k + 1) // 2)"),
    (0, "return plus(mul(a, a), [q * v for v in mul(b, b)])"),
    (0, "u[i ^ mask] += c * (1 if i & mask else q)"),
    (0, "return 2"),
    (0, "return 1"),
    (0, "return 1 if any(leg(q, p) == 1 for q in qs) else 2"),
    (1, "d = n"),
    (1, "c = p ** d + 1"),
    (1, "loss = sum((k - j - 1) * w[k] for k in range(j + 1, end + 1))"),
    (1, "w[j] = h + n * c * loss"),
    (1, "return Q(1, e)"),
    (1, "return Q(1, e + 1)"),
    (1, "return c * (k - t)"),
    (2, "m = [9, 3, 3, 0, 1]"),
    (2, "g = [1, 1, 1, 1]"),
    (2, "q = [0, -1, 0, 1]"),
    (2, "r = [-1, 0, 1]"),
    (2, "lifted = plus([0, 1], mul([1] * 4, m))"),
    (2, "vd = Q(1, 2)"),
    (2, "quartic = [1, 0, -9, 0, 1]"),
    (2, "co = translate(quartic, -1)"),
    (3, "return ev(g, -t[0] + 1)"),
    (3, "return a[0] * b[1] + a[1] * b[0]"),
    (3, "mod = 64"),
    (4, "return ((i + j) % m, (s + t) % 2)"),
    (4, "return 4"),
    (4, "return next(t for t in itertools.count(n) if not prime(t))"),
    (5, "x += 1 << k"),
    (6, "vals[j], rem = divmod(u ** j + 1, product)"),
    (7, "h = [Q(1, 2), Q(1, 6)]"),
]


def flags():
    return "%d:%d:%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)


def child_args():
    ans = [sys.executable]
    if sys.flags.dont_write_bytecode:
        ans.append("-B")
    if sys.flags.no_site:
        ans.append("-S")
    ans += ["-O"] * sys.flags.optimize
    return ans


def mutation_run():
    lines = pathlib.Path(__file__).read_bytes().decode("ascii").splitlines()
    with tempfile.TemporaryDirectory(prefix="valuation-shell-") as root:
        file = pathlib.Path(root, "isolated.py")
        for i, (group, replacement) in enumerate(CHANGES, 1):
            marker = "# M%02d" % i
            indexes = [k for k, v in enumerate(lines) if v.endswith("  " + marker)]
            eq(len(indexes), 1, "unique line")
            k = indexes[0]
            changed = lines[:]
            lead = len(lines[k]) - len(lines[k].lstrip())
            changed[k] = " " * lead + replacement
            eq(sum(x != y for x, y in zip(lines, changed)), 1, "one physical change")
            file.write_bytes(("\n".join(changed) + "\n").encode("ascii"))
            cmd = child_args() + [str(file), "--child", str(group)]
            proc = subprocess.run(cmd, cwd=root, capture_output=True, timeout=60, check=False)
            results = proc.stdout.decode("ascii").splitlines()
            eq(proc.stderr, b"", "unexpected child stderr " + marker)
            eq(proc.returncode, 79, "survival or infrastructure failure " + marker)
            eq(len(results), 2, "child receipt " + marker)
            eq(results[0], "flags " + flags(), "child flag drift")
            eq(results[1].startswith("mathematical mismatch: ") and len(results[1]) > 23, True, "false kill")
    print("Physical mathematical substitutions rejected: %d/%d" % (len(CHANGES), len(CHANGES)))


def main():
    if sys.argv[1:2] == ["--child"]:
        print("flags " + flags())
        try:
            CHECKS[int(sys.argv[2])]()
        except Mismatch as fault:
            print("mathematical mismatch: " + str(fault))
            return 79
        return 0
    if sys.argv[1:] not in ([], ["--mutate"]):
        return 2
    data = [func() for func in CHECKS]
    print("Tower congruence extension primes: %s, %s" % data[0])
    print("Shell rows: %d; quartic resultant first precision: %d" % (data[1], data[3]))
    print("Quadratic p-adic shell samples via exact norms: %d" % data[8])
    print("Minimum degrees (n=1..12): " + str(data[4]))
    print("Exact algebraic, local, group, example and gluing checks: PASS")
    if sys.argv[1:]:
        mutation_run()
    return 0


if __name__ == "__main__":
    sys.exit(main())
