"""Finite exact models for shifted asymmetric two-point sums; no infinite theorem is assumed."""
import ast
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def check(flag, tag):
    if not flag:
        raise Failure(tag)


def thresholds(l, m):
    s = l + m
    return Q(l, s), 1 - Q(m, s * s)


def forced(n, j, holes):
    return max(0, j - holes)


def pulled(n, s, holes):
    return max(0, n // s - holes)


def gap_constants(l, m, b, t, k):
    r = Q(l, m)
    low = r ** (2 * k)
    high = (r - Q(1, k)) * low
    offset = (l - Q(m * m, l)) * b + (1 - Q(m, l)) * t
    slack = Q(low, k) * Q(m, l)
    return low, high, offset, slack


def ceilq(x):
    return -((-x.numerator) // x.denominator)


def holes_test():
    count = 0
    rounded = False
    for n in range(2, 10):
        for mask in range(1 << n):
            a = [(mask >> i) & 1 for i in range(n)]
            missing = n - sum(a)
            for s in range(2, 7):
                j = n // s
                actual = sum(a[s - 1::s])
                worst = max(0, j - min(j, missing))
                check(actual >= pulled(n, s, missing) == worst, "pullback holes")
                if actual == worst:
                    check(actual == pulled(n, s, missing), "attained pullback")
            for l, m in ((2, 1), (3, 2), (4, 1), (5, 3)):
                j = m * n // l
                if not j:
                    continue
                d = sum(a[:j])
                check(d >= forced(n, j, missing) == max(0, j - min(j, missing)), "nested holes")
                if d * m * n < j * (m * n - l * missing):
                    rounded = True
                    check(n % l != 0 and m * n - l * j > 0, "rounding only")
                count += 1
    check(rounded, "finite no-floor formula must fail")
    return count


def algebra():
    count = 0
    for l in range(2, 17):
        for m in range(1, l):
            s = l + m
            p, u = thresholds(l, m)
            for d in (p - Q(1, 10000), p, p + Q(1, 10000), u - Q(1, 10000), u, u + Q(1, 10000)):
                check((d > p) == (m * d + m - l * (1 - d) > m), "translation threshold")
                check((d > u) == (s * (1 - s * (1 - d)) > l), "no shift threshold")
                count += 1
            for b, c, t in product((1, 3), (2, 5), (0, 1, 4)):
                left = m * (s * b + t) + l * (s * c + t)
                check(left == s * (m * b + l * c + t), "lifting identity")
                for residue in range(s):
                    x, y = s * b + residue, s * c + residue
                    check((m * x + l * y) == s * (m * b + l * c + residue), "residue thinning")
    return count


def periodic_blocks():
    count = 0
    for l, m in ((2, 1), (3, 2), (6, 2)):
        q = l * m
        for speed, p, z in product((l, m), (4, 7, 9), (0, 1, 5)):
            bit = lambda n: int((n * n + n + 3) % p <= p // 2)
            a = sum(bit(z + n) for n in range(1, q * speed + 1))
            b = sum(bit(z + j * speed + u) for j in range(q) for u in range(1, speed + 1))
            check(a == b, "symmetrized block")
            for h in (1, 2, 5):
                v = sum(bit(z + q * i * speed + u) for i in range(1, h + 1) for u in range(1, q * speed + 1))
                w = sum(bit(n) for n in range(z + q * speed + 1, z + (h + 1) * q * speed + 1))
                check(v == w, "adjacent sample blocks")
                count += 1
    return count


def fibers(period, k):
    return [sum(1 for w in range(period) if k * w % period == y) for y in range(period)]


def weight(phase, q, z, bits, scale):
    return bits[(z + q * phase) % len(bits)] * scale[phase % len(bits)]


def average_pair(f, g, x, a, b, w, ps, n):
    first = f[(x + a * w) % n]
    second = g[(x + b * w) % n]
    return ps * (first + second - 1), ps * first * second


def cyclic():
    count = 0
    for n in range(2, 14):
        for k in range(1, 16):
            c = fibers(n, k)
            gcd = math.gcd(n, k)
            check(c == [gcd if j % gcd == 0 else 0 for j in range(n)], "torsion fibers")
            check(max(c) <= k and sum(c) == n, "torsion domination")
        f = [int((v * 3 + 1) % n <= n // 2) for v in range(n)]
        g = [int((v * 5 + 2) % n >= n // 3) for v in range(n)]
        u = [int(v % 3 != 1) for v in range(n)]
        scale = [(i * 7 + 3) % 6 for i in range(n)]
        for q, a, b, z, x in product((1, 2, 6), (1, 3), (2, 4), (0, 1), range(n)):
            h0 = n + 3
            repeats = 3
            s1 = s2 = 0
            for h in range(h0, h0 + n * repeats):
                wh = weight(h, q, z, u, scale)
                left, right = average_pair(f, g, x, a, b, h, wh, n)
                check(left <= right, "pointwise intersection")
                s1 += left
                s2 += right
            # Independent fiber law: fully enumerate the graph v -> (z+qv,v) and the two endpoints.
            joint = [(v, (z + q * v) % n) for v in range(n)]
            events = [(f[(x + a * v) % n], g[(x + b * v) % n], scale[v] * u[y]) for v, y in joint]
            marginal = sum((i + j - 1) * h for i, j, h in events)
            both = sum(h for i, j, h in events if i and j)
            check(s1 == repeats * marginal and s2 == repeats * both, "shared periodic first moments")
            if marginal > 0:
                check(both > 0, "positive synchronized return")
            count += 1
    # Two independent half-cycle masks can have positive marginal successes but disjoint support.
    f, g = (1, 0), (0, 1)
    check(sum(f) + sum(g) == 2 and not any(i * j for i, j in zip(f, g)), "strict intersection needed")
    return count


def noise():
    count = 0
    for n in range(2, 7):
        for wh in product((-1, 0, 1), repeat=n):
            # Fair independent signs at sites dh for d>0. f_h=X_h+X_(h+1).
            coeff = [0] * (n + 1)
            for h, val in enumerate(wh):
                coeff[h] += val
                coeff[h + 1] += val
            exact = sum(t * t for t in coeff)
            formula = 2 * sum(t * t for t in wh) + 2 * sum(a * b for a, b in zip(wh, wh[1:]))
            check(formula == exact, "continuous-spectrum toy covariance")
            check(exact <= 4 * n, "translated-interval covariance bound")
            count += 1
    return count


def cylinder(bit, l, m, t, old, new):
    return all(bit(t + m * j + l * new) and bit(t + l * j + m * new) for j in old)


def endpoints(bit, l, m, t, center, b):
    return bit(t + l * center + m * b) and bit(t + m * center + l * b)


def choices(bit, l, m, q, t, center, past, lo, hi):
    return [q * h for h in range(lo, hi) if (not past or q * h > past[-1])
            and endpoints(bit, l, m, t, center, q * h) and cylinder(bit, l, m, t, past, q * h)]


def recursion():
    count = 0
    varied = 0
    for n, l, m in ((5, 2, 1), (7, 3, 1), (9, 3, 2)):
        q = l * m
        for mask in range(1, 1 << n, 3):
            bit = lambda pos: (mask >> (pos % n)) & 1
            for center in (q, 2 * q):
                t = next(h for h in range(1, n + 1) if bit(h + (l + m) * center))
                old = []
                for _ in range(5):
                    lo = old[-1] // q if old else 1
                    hi = lo + n + 1
                    proposed = choices(bit, l, m, q, t, center, old, lo, hi)
                    valid = []
                    for h in range(lo, hi):
                        b = q * h
                        if old and b <= max(old):
                            continue
                        # Enumerate oriented interactions with center and EVERY earlier element directly.
                        ns = [(b, z) for z in old + [center]] + [(z, b) for z in old + [center]]
                        if all(bit(t + l * u + m * v) for u, v in ns):
                            valid.append(b)
                    check(proposed == valid and proposed, "all-history candidate list")
                    old.append(proposed[0])
                    varied += int(len({j % n for j in old}) > 1)
                check(all(bit(t + l * j + m * k) for j in old for k in old if j != k), "two directions")
                count += 1
    check(varied > 0, "nonconstant residues tested")
    return count


def residue_density():
    count = 0
    for s in range(3, 9):
        for n in range(1, 49):
            for period, pat in ((3, {0, 1}), (5, {1}), (8, {0, 2, 7})):
                j = n // s
                base = sum(k % period in pat for k in range(1, j + 1))
                expected = n - j + base
                actual = sum(k % s != 0 or (k // s) % period in pat for k in range(1, n + 1))
                check(actual == expected, "complement of dilated holes")
                count += 1
    return count


def obstruction():
    count = 0
    for l, m in ((2, 1), (3, 2), (4, 3), (7, 3)):
        r = Q(l, m)
        occupied = Q(0)
        for k in range(1, 19):
            low = r ** (2 * k)
            occupied += (r - 1) * low
            expected = Q(l, l + m) * (1 - r ** (-2 * k))
            check(occupied == expected * (r * low), "geometric peak")
            for b, t in ((1, 0), (3, 7), (19, 2)):
                lower, upper, delta, slack = gap_constants(l, m, b, t, k)
                check(lower == low and upper == r * low - Q(low, k), "trimmed endpoint")
                check(slack * r * k == low, "slack")
                for x in (ceilq(lower), ceilq(upper) - 1):
                    if x < low or x >= upper:
                        continue
                    y = Q(m, l) * x + delta
                    c = Q(x - t - m * b, l)
                    check(y == t + l * b + m * c, "swapped value")
                    if delta <= slack:
                        check(r ** (2 * k - 1) <= y < low, "gap endpoints")
                    count += 1
    return count


def suite():
    checks = (algebra, holes_test, periodic_blocks, cyclic, noise, recursion, residue_density, obstruction)
    return " ".join(fn.__name__ + "=" + str(fn()) for fn in checks)


def replacements():
    return (
        ("Q(l, s),", "Q(m, s),"),
        ("Q(m, s * s)", "Q(l, s * s)"),
        ("j - holes)", "j + 1 - holes)"),
        ("n // s - holes)", "n // s + 1 - holes)"),
        ("r ** (2 * k)\n    high", "r ** (2 * k - 1)\n    high"),
        ("(r - Q(1, k))", "(r + Q(1, k))"),
        ("Q(m * m, l)", "Q(m * l, l)"),
        ("(1 - Q(m, l)) * t", "(1 + Q(m, l)) * t"),
        ("Q(low, k) *", "Q(low, k + 1) *"),
        ("j * speed + u", "j + u"),
        ("q * i * speed + u", "q * i * speed + u + 1"),
        ("k * w % period == y", "(k + 1) * w % period == y"),
        ("(z + q * phase)", "(z + phase)"),
        ("scale[phase %", "scale[(phase + 1) %"),
        ("(x + a * w)", "(x + b * w)"),
        ("(x + b * w) % n]", "(x - b * w) % n]"),
        ("(first + second - 1)", "(first + second)"),
        ("ps * first * second", "ps * first"),
        ("2 * sum(a * b", "1 * sum(a * b"),
        ("2 * sum(t * t", "3 * sum(t * t"),
        ("m * j + l * new", "l * j + m * new"),
        ("l * j + m * new", "m * j + l * new"),
        ("for j in old)\n", "for j in old[-1:])\n"),
        ("l * center + m * b", "m * center + l * b"),
        ("m * center + l * b)", "l * center + m * b)"),
        ("q * h > past[-1]", "q * h >= past[-1]"),
        ("s * b + t) +", "s * b) +"),
        ("s * c + residue", "s * c - residue"),
        ("expected = n - j + base", "expected = n - j - base"),
        ("(1 - r ** (-2 * k))", "(1 + r ** (-2 * k))"),
    )


def mutants(path):
    raw = path.read_bytes()
    source = raw.decode("ascii")
    prefix, rest = source.split("def replacements():", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for n, (old, new) in enumerate(replacements()):
            check(prefix.count(old) == 1, "ambiguous change " + str(n + 1))
            altered = prefix.replace(old, new) + "def replacements():" + rest
            lines = zip(source.splitlines(), altered.splitlines())
            check(sum(i != j for i, j in lines) == 1, "not a single physical line")
            child = Path(tmp, "change_" + str(n + 1) + ".py")
            child.write_bytes(altered.encode("ascii"))
            opts = ["-O"] if sys.flags.optimize else []
            p = subprocess.run([sys.executable, "-B", "-S"] + opts + [str(child)], capture_output=True)
            check(p.returncode == 3 and p.stdout.startswith(b"FAIL ") and not p.stderr, "survivor " + str(n + 1))
            killed += 1
    return killed


def main():
    path = Path(__file__)
    data = path.read_bytes()
    check(data.endswith(b"\n") and b"\r" not in data and data.isascii(), "source encoding")
    check(max(map(len, data.splitlines())) <= 115 and not data.startswith(b"#!"), "source layout")
    for node in ast.walk(ast.parse(data)):
        check(not isinstance(node, (ast.Assert, ast.Div)), "forbidden syntax")
        check(not isinstance(node, ast.Constant) or type(node.value) in (int, str, bytes, bool, type(None)),
              "nonexact literal")
    msg = suite()
    if sys.argv[1:] == ["--mutate"]:
        msg += " physical_mutants_killed=" + str(mutants(path))
    elif sys.argv[1:]:
        raise Failure("unknown arguments")
    print("PASS " + msg)


if __name__ == "__main__":
    try:
        main()
    except Failure as problem:
        print("FAIL " + str(problem))
        sys.exit(3)
