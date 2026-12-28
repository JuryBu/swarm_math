from array import array
from fractions import Fraction
from functools import lru_cache
from math import factorial, isqrt
from pathlib import Path
import ast
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding='utf-8', newline='\n')
sys.stderr.reconfigure(encoding='utf-8', newline='\n')


def check(ok, label):
    if not ok:
        raise ValueError(label)


def leg(p, n):
    t = 0
    while n >= p:
        n //= p
        t += n
    return t


def vp(p, n):
    check(n != 0, "valuation at zero")
    n = abs(n)
    t = 0
    while n % p == 0:
        n //= p
        t += 1
    return t


def params(p):
    m = (p - 1) // 3 if p % 3 == 1 else p - 1
    b = 2 if p == 3 else 1
    return m, b


def unit(p, index):
    m, b = params(p)
    k = index // m
    return b * k + leg(p, k)


def qcoef(p):
    m, b = params(p)
    return 3 * (b * (p - 1) + 1), m * (p - 1)


def polynomial(p, x):
    d, e = qcoef(p)
    return e * x * (x + 3) - d


def approx(p, scale):
    d, e = qcoef(p)
    v = isqrt((9 * e + 4 * d) * scale * scale // e)
    return (v - 3 * scale) // 2


def streamed(p, n):
    ns = array("Q")
    m, b = params(p)
    i = 0
    j = 0
    u = 0
    z = 0
    for _ in range(n + 1):
        if u <= z:
            ns.append(u)
            i += 1
            if i % m == 0:
                u += b + vp(p, i // m)
        else:
            ns.append(z)
            j += 1
            z = 3 * j + ns[j]
    return ns


@lru_cache(None)
def at(p, n):
    if n < 48:
        return streamed(p, n)[-1]
    # Only a seed: the two boundary comparisons certify the exact partition.
    scale = n * n
    c = approx(p, scale)
    j = min(n - 1, n * c // (3 * scale + c))
    seen = set()
    while True:
        check(j not in seen, "partition must move monotonically")
        seen.add(j)
        i = n - j
        uc = unit(p, i)
        if j and 3 * (j - 1) + at(p, j - 1) > uc:
            j -= 1
            continue
        zc = 3 * j + at(p, j)
        if i and unit(p, i - 1) > zc:
            j += 1
            check(j < n, "all zero partition")
            continue
        return min(uc, zc)


def brute(p, n):
    mod = p
    e = 1
    while mod < (6561 if p == 3 else 256):
        mod *= p
        e += 1
    cubes = sorted({pow(x, 3, mod) for x in range(mod)})
    weights = {x: 0 for x in cubes}
    used = set()
    out = []
    for _ in range(n + 1):
        best = min(weights.values())
        x = next(y for y in cubes if weights[y] == best and y not in used)
        out.append(best)
        used.add(x)
        for y in cubes:
            inc = e if y == x else vp(p, y - x)
            weights[y] += inc
    return out


def floorband(n, p):
    return n // (p - 1) - n // p


def anomaly(n, j):
    return n // j + 1


def proj(p):
    return {0: 0, 1: 1, 2: -1}[p % 3]


def correction(p, n):
    return 2 * (at(p, n) - at(p, n - 1)) - vp(p, n) - vp(p, 3 * n * (3 * n - 1) * (3 * n - 2))


def bound(p, n):
    k = n // (p - 1)
    return k + leg(p, k)


def excess_cap(p, n):
    return Fraction(6 * n, p * p) + 1


def euler(p):
    chi = proj(p)
    return Fraction(chi, p - 1) - Fraction(chi, p - chi)


def exact_tests():
    ps = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31)
    for p in ps:
        m, b = params(p)
        check(m * (3 if p % 3 == 1 else 1) == p - 1, "unit multiplicity")
        check(b == 1 + (p == 3), "ball depth")
        check(qcoef(p) == (3 * (p + (p == 3) * (p - 1)), m * (p - 1)), "quadratic")
        a = approx(p, 10 ** 35)
        check(polynomial(p, Fraction(a, 10 ** 35)) <= 0, "root lower")
        check(polynomial(p, Fraction(a + 1, 10 ** 35)) > 0, "root upper")
        check(polynomial(p, 0) == -qcoef(p)[0], "constant term")
        check(polynomial(p, 1) == 4 * qcoef(p)[1] - qcoef(p)[0], "linear term")
        seq = streamed(p, 600)
        count = min(26, 2 * m) if p % 3 == 1 else 26
        check(brute(p, count) == list(seq[:count + 1]), "literal cube-residue greedy")
        for n in range(601):
            check(leg(p, n) == vp(p, factorial(n)) if n < 24 else True, "Legendre")
            check(seq[n] == at(p, n), "partition vs stream")
            check(unit(p, m * n) == b * n + leg(p, n), "unit sequence")
            if p % 3 == 1:
                check(seq[n] == leg(p, 3 * n), "split")
            if p % 3 == 2:
                lo = leg(p, n)
                hi = bound(p, n)
                cap = excess_cap(p, n)
                check(hi == unit(p, n), "unit envelope")
                check(cap == Fraction(p * p + 6 * n, p * p), "cap")
                check(lo <= seq[n] <= hi and hi - lo <= cap, "inert uniform bound")
                if p * p > 4 * n:
                    check(hi - lo == floorband(n, p), "large prime exact envelope")
            if n and n < 80:
                dp = correction(p, n)
                rhs = 2 * (seq[n] - seq[n - 1]) - 2 * vp(p, n) - vp(p, 3 * (3 * n - 1) * (3 * n - 2))
                check(dp == rhs, "first difference")
                if p % 3 == 1:
                    check(dp == vp(p, (3 * n - 1) * (3 * n - 2)), "split towers")
        check(proj(p) == (0 if p == 3 else (-1 if p % 3 == 2 else 1)), "character")
        check(euler(p) == (Fraction(-2, p * p - 1) if p % 3 == 2 else 0), "Euler correction")
    for n in (31, 71, 127, 191, 511, 1433):
        vals = [p for p in range(2, n + 2) if p * p > 4 * n]
        marks = [anomaly(n, j) for j in range(1, n + 1)]
        for p in vals:
            check(marks.count(p) == floorband(n, p), "unit-width interval")
    for n in (10, 81, 430):
        for p in ps:
            c = proj(p)
            char = c * (leg(p, 3 * n) - leg(p, n))
            ex = 2 * (at(p, n) - leg(p, n)) if c == -1 else 0
            ram = 2 * at(p, n) - leg(p, n) - leg(p, 3 * n) if p == 3 else 0
            check(char + ex + ram == 2 * at(p, n) - leg(p, n) - leg(p, 3 * n), "global projection")
    return len(ps)


def large():
    n = 10 ** 32
    for p in (2, 3, 5, 11, 17):
        v = at(p, n)
        a = approx(p, n)
        check(abs(v - a) < 150, "large endpoint")
        print("prime=%d index=%d greedy=%d floor_target=%d" % (p, n, v, a))


# Physical changes, restricted to the algorithm above this marker.
CHANGES = [
    ("while n >= p:", "while n > p:"),
    ("t += n", "t += n + 1"),
    ("while n % p == 0:", "while n % p == 1:"),
    ("t += 1", "t += 2"),
    ("(p - 1) // 3 if", "(p + 2) // 3 if"),
    ("2 if p == 3 else 1", "1 if p == 3 else 2"),
    ("k = index // m", "k = (index + 1) // m"),
    ("return b * k + leg(p, k)", "return b * k + leg(p, k + 1)"),
    ("3 * (b * (p - 1) + 1)", "3 * (b * (p - 1) + 2)"),
    ("), m * (p - 1)", "), m * p"),
    ("(x + 3) - d", "(x + 2) - d"),
    ("(x + 3) - d", "(x + 3) + d"),
    ("(9 * e + 4 * d)", "(9 * e + 3 * d)"),
    ("(v - 3 * scale) // 2", "(v - 3 * scale + 2) // 2"),
    ("u = 0", "u = 1"),
    ("z = 0", "z = 1"),
    ("for _ in range(n + 1):", "for _ in range(n):"),
    ("ns.append(u)", "ns.append(u + 1)"),
    ("i += 1", "i += 2"),
    ("if i % m == 0:", "if i % m != 0:"),
    ("u += b + vp(p, i // m)", "u += b"),
    ("ns.append(z)", "ns.append(z + 1)"),
    ("j += 1", "j += 2"),
    ("z = 3 * j + ns[j]", "z = 2 * j + ns[j]"),
    ("z = 3 * j + ns[j]", "z = 3 * j"),
    ("return streamed(p, n)[-1]", "return streamed(p, n)[0]"),
    ("i = n - j", "i = n - j + 1"),
    ("uc = unit(p, i)", "uc = unit(p, i + 1)"),
    ("zc = 3 * j + at(p, j)", "zc = 2 * j + at(p, j)"),
    ("unit(p, i - 1) > zc:", "unit(p, i - 1) > zc + 2:"),
    ("return min(uc, zc)", "return max(uc, zc)"),
    ("pow(x, 3, mod)", "pow(x, 2, mod)"),
    ("weights = {x: 0", "weights = {x: 1"),
    ("out.append(best)", "out.append(best + 1)"),
    ("weights[y] += inc", "weights[y] += 2 * inc"),
    ("n // (p - 1) - n // p", "n // (p - 1) - n // (p + 1)"),
    ("return n // j + 1", "return n // j"),
    ("1: 1, 2: -1", "1: -1, 2: 1"),
    ("2 * (at(p, n) - at(p, n - 1))", "3 * (at(p, n) - at(p, n - 1))"),
    ("3 * n - 2))", "3 * n + 2))"),
    ("k = n // (p - 1)", "k = n // p"),
    ("return k + leg(p, k)", "return k"),
    ("Fraction(6 * n, p * p)", "Fraction(5 * n, p * p)"),
    ("Fraction(chi, p - chi)", "Fraction(chi, p + chi)"),
]


def mutants():
    source = Path(__file__).read_bytes().decode("ascii")
    head, tail = source.split("# Physical changes,", 1)
    with tempfile.TemporaryDirectory() as directory:
        for ix, (old, new) in enumerate(CHANGES, 1):
            check(old in head and "\n" not in old + new, "one-line target")
            altered = head.replace(old, new, 1) + "# Physical changes," + tail
            check(sum(x != y for x, y in zip(source.splitlines(), altered.splitlines())) == 1, "one line")
            f = Path(directory, "case_%02d.py" % ix)
            f.write_bytes(altered.encode("ascii"))
            opts = ["-O"] if sys.flags.optimize else []
            r = subprocess.run([sys.executable, "-B", "-S"] + opts + [str(f), "--case"],
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=120)
            check(r.returncode != 0 and b"Traceback" in r.stderr, "mutant survived: %d" % ix)
    return len(CHANGES)


def main():
    code = Path(__file__).read_bytes()
    check(b"\r" not in code and code.endswith(b"\n"), "newlines")
    check(max(map(len, code.splitlines())) <= 115, "width")
    tree = ast.parse(code.decode("ascii"))
    check(not any(isinstance(x, (ast.Assert, ast.Div)) for x in ast.walk(tree)), "syntax restriction")
    check(not any(isinstance(x, ast.Constant) and type(x.value) is float for x in ast.walk(tree)), "float")
    exact_tests()
    if sys.argv[1:] == ["--case"]:
        return
    check(sys.argv[1:] in ([], ["--mutations"]), "arguments")
    large()
    print("residue greedy, local slopes, split towers, projection, tail: OK")
    if sys.argv[1:] == ["--mutations"]:
        print("physical single-line changes rejected: %d" % mutants())


if __name__ == "__main__":
    main()
