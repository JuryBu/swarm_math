"""Exact checks for the parametric (J.2) congruence. Run with --mutate to test physical source copies."""
import ast
import hashlib
import math
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class MathFailure(Exception):
    pass


def check(ok, where):
    if not ok:
        raise MathFailure(str(where))


def trim(p):
    p = list(p)
    while p and not p[-1]:
        p.pop()
    return p


def monic(p, m):
    """Ordinary long division in Z[X], coefficients in ascending order."""
    check(m and m[-1] == 1, "monic divisor")
    p = trim(p)
    quotient = [0] * max(0, len(p) - len(m) + 1)
    for i in range(len(quotient) - 1, -1, -1):
        x = p[i + len(m) - 1]
        quotient[i] = x
        if x:
            for j, y in enumerate(m):
                p[i + j] -= x * y
    return trim(quotient), trim(p)


@lru_cache(None)
def phi(n):
    p = [-1] + [0] * (n - 1) + [1]
    for d in range(1, n):
        if n % d == 0:
            p, rem = monic(p, phi(d))
            check(not rem, ("cyclotomic division", n, d))
    return tuple(p)


def prod_poly(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        if x:
            for j, y in enumerate(q):
                out[i + j] += x * y
    return out


def layout(blob):
    s = blob.decode("ascii")
    check(not s.startswith("#!") and "\r" not in s and s.endswith("\n"), "source layout")
    check(max(map(len, s.splitlines())) <= 115, "source width")
    tree = ast.parse(s)
    check(not any(isinstance(t, (ast.Div, ast.Assert)) for t in ast.walk(tree)), "forbidden AST")
    check(not any(isinstance(t, ast.Constant) and isinstance(t.value, float) for t in ast.walk(tree)), "float")
    bc_name = "bit_" + "count"
    check(not any(isinstance(t, ast.Attribute) and t.attr == bc_name for t in ast.walk(tree)), "bit count")
    check(not any(type(t).__name__ == "Match" for t in ast.walk(tree)), "match")


def raw(j, B):
    """Raw exponents of (1-X^e), omitting the common weight denominator 1-X."""
    num = [2 * i + 1 for i in range(j)]
    num += [2 * i + 1 for i in range(j + 2 * B)]  # M01
    num += [4 * i + 2 for i in range(j + B)]  # M02
    den = [4 * (i + 1) for i in range(j)]
    den += [4 * (i + 1) for i in range(j + B)] * 2  # M03
    den += [4 * i + 2 for i in range(B)]  # M04
    return num, den


def predicted(j, B, d):
    h = (d - 1) // 2
    u, b = j % d, B % d
    r = (u + b) % d  # M05
    return int(u > h) + (r + b + h) // d + int(r > h) - int(b > h)  # M06


def bounds(b, h):
    if 2 * b <= h:
        return 0, h - 2 * b  # M07
    if b > h:
        return 2 * h + 1 - b, h  # M08
    return 1, 0


def raw_piece(j, B, d):
    num, den = raw(j, B)
    weight = 6 * j + 4 * B + 1  # M09
    v0 = sum(x % d == 0 for x in num) - sum(x % d == 0 for x in den)
    vk = v0 + int(weight % d == 0)
    h, u, b = (d - 1) // 2, j % d, B % d
    check(v0 == predicted(j, B, d) and v0 >= 0, ("valuation", j, B, d, v0))
    low, high = bounds(b, h)
    check((v0 == 0) == (low <= u <= high), ("support", j, B, d, v0, low, high))
    k = j + 2 * (B // 3)
    check(vk == predicted(j, B, d) + int((6 * k + 1) % d == 0), ("weighted valuation", j, B, d))
    if vk:
        return None
    num.append(weight)
    units = Counter(x % d for x in num if x % d)
    units.subtract(x % d for x in den if x % d)
    # Remove one factor (1-X^d) for each divisible exponent; the resulting unit is e//d.
    scalar = Fraction(math.prod(x // d for x in num if x % d == 0),
                      math.prod(x // d for x in den if x % d == 0))
    return (j * j) % d, scalar, units  # M10


def block(d, terms):
    terms = [x for x in terms if x is not None]
    if not terms:
        return
    common = Counter()
    scale = 1
    for _, a, e in terms:
        scale = math.lcm(scale, a.denominator)
        for r, v in e.items():
            common[r] = max(common[r], -v)
    acc = [0] * d
    for shift, a, e in terms:
        p = [0] * d
        p[shift] = (scale // a.denominator) * a.numerator
        exps = common.copy()
        exps.update(e)
        for r, v in exps.items():
            check(v >= 0, ("unit denominator", d, r))
            for _ in range(v):
                rot = p[-r:] + p[:-r]
                p = [x - y for x, y in zip(p, rot)]
        acc = [x + y for x, y in zip(acc, p)]
    check(not monic(acc, phi(d))[1], ("nonzero block", d, len(terms)))


def root_checks(n, s, stats):
    B = 3 * s
    M = (n - 1) // 2
    for d in range(3, n + 1, 2):
        if n % d:
            continue
        stats["divisor-tests"] += 1
        for start in range(0, M + 1, d):
            terms = []
            for j in range(start, min(start + d, M + 1)):
                terms.append(raw_piece(j, B, d))
            stats["terms"] += len(terms)
            stats["blocks"] += 1
            stats["nonzero-terms"] += sum(a is not None for a in terms)
            block(d, terms)


def special(q, e, step, v):
    return math.prod(1 - q ** (e + step * i) for i in range(v))


def finite(q, N, which):
    q = Fraction(q)
    out = 0
    for v in range(N + 1):
        w = Fraction(1 - q ** (6 * v - 2 * N), 1 - q)  # M11
        if which == 1:
            P = special(q, 1, 2, v) * special(q, -2 * N, 2, v)
            P *= special(q, 1 - 2 * N, 4, v)  # M12
            D = special(q, 4, 4, v) * special(q, 3 - 2 * N, 4, v) ** 2  # M13
            power = v * v
        else:
            P = special(q, -2 * N, 2, v) * special(q, 2 + 2 * N, 2, v)  # M14
            P *= special(q, 2, 4, v)  # M15
            D = special(q, 4, 4, v) ** 2 * special(q, 2 - 4 * N, 4, v)  # M16
            power = v * v - (2 * N + 1) * v  # M17
        check(D, ("finite pole", N, v, which))
        out += w * Fraction(P, D) * q ** power
    check(out == 0, ("finite identity", N, which, q))


def shift4(p, e, n):
    """Shift in Z[X] modulo (X^n-1)^4, using its sparse monic relation."""
    a = [0] * e + p
    for k in range(len(a) - 1, 4 * n - 1, -1):
        x = a[k]
        if x:
            a[k - n] += 4 * x  # M18
            a[k - 2 * n] -= 6 * x  # M19
            a[k - 3 * n] += 4 * x  # M20
            a[k - 4 * n] -= x
    return a[:4 * n]


def bin4(p, e, n):
    return [x - y for x, y in zip(p, shift4(p, e, n))]


@lru_cache(None)
def strong_modulus(n):
    f = phi(n)
    f2 = prod_poly(f, f)
    return prod_poly(f2, f2)


def strong(n, s):
    """Clear nested denominators in the FULL original sum; verify the Phi_n^4 jet."""
    B = 3 * s
    M = (n - 1) // 2
    one = [1] + [0] * (4 * n - 1)
    W = one[:]
    G = bin4(one, 6 * M + 4 * B + 1, n)  # M21
    for j in range(M - 1, -1, -1):
        for e in (4 * j + 4, 4 * (j + B) + 4, 4 * (j + B) + 4):  # M22
            check(e % n, ("clearing nonunit", n, s, j, e))
            W = bin4(W, e, n)
        for e in (2 * j + 1, 2 * j + 4 * B + 1, 4 * j + 4 * B + 2):  # M23
            G = bin4(G, e, n)
        A = bin4(W, 6 * j + 4 * B + 1, n)
        C = shift4(G, 2 * j + 1, n)  # M24
        G = [x + y for x, y in zip(A, C)]
    for i in range(2 * B):
        G = bin4(G, 2 * i + 1, n)  # M25
    left = shift4(G, M, n)  # M26
    for i in range(1, B + 1):
        check((4 * i) % n, ("initial nonunit", n, s, i))
        W = bin4(bin4(W, 4 * i, n), 4 * i, n)
    U = bin4(W, n, n)
    V = bin4(bin4(U, n, n), n, n)
    sign = (-1) ** M  # M27
    diff = [24 * x - sign * (24 * y + (n * n - 1) * z) for x, y, z in zip(left, U, V)]  # M28
    check(not monic(diff, strong_modulus(n))[1], ("fourth power", n, s))


def run(probe):
    stats = Counter()
    for N in range(0, 4 if probe else 13):
        for q in (2, 3):
            for which in (1, 2):
                finite(q, N, which)
                stats["finite-identities"] += 1
    ns = [3, 5, 7, 9, 15, 21, 25, 33, 35] if probe else list(range(3, 46, 2)) + [49, 55, 63, 75, 105]
    for n in ns:
        for s in range((n - 1) // 6 + 1):
            root_checks(n, s, stats)
            strong(n, s)
            stats["fourth-power-tests"] += 1
    print("EXACT", " ".join("%s=%s" % x for x in sorted(stats.items())))
    print("n values:", ",".join(map(str, ns)), "; all admissible s and all d>1 dividing n")


MUT = [
    (1, "2 * B", "3 * B"), (2, "4 * i + 2", "4 * i + 1"),
    (3, "] * 2", "] * 1"), (4, "range(B)", "range(B + 1)"),
    (5, "(u + b)", "(u - b)"), (6, "int(u > h)", "int(u >= h)"),
    (7, "h - 2 * b", "h - b"), (8, "1 - b", "2 - b"),
    (9, "4 * B", "3 * B"), (10, "(j * j)", "(j * j + j)"),
    (11, "6 * v", "5 * v"), (12, "1 - 2 * N", "3 - 2 * N"),
    (13, "** 2", "** 1"), (14, "2 + 2 * N", "4 + 2 * N"),
    (15, "q, 2, 4", "q, 1, 4"), (16, "2 - 4 * N", "3 - 4 * N"),
    (17, "2 * N + 1", "2 * N - 1"), (18, "4 * x", "3 * x"),
    (19, "6 * x", "5 * x"), (20, "4 * x", "5 * x"),
    (21, "6 * M", "5 * M"), (22, "4 * j + 4", "4 * j + 2"),
    (23, "2 * j + 1", "2 * j + 2"), (24, "2 * j + 1", "2 * j + 2"),
    (25, "2 * i + 1", "2 * i + 2"), (26, "G, M, n", "G, M + 1, n"),
    (27, "** M", "** (M + 1)"), (28, "n * n - 1", "n * n + 1")
]


def mutate(blob):
    lines = blob.decode("ascii").splitlines()
    with tempfile.TemporaryDirectory() as t:
        path = pathlib.Path(t).joinpath("mutated.py")
        flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
        for tag, old, new in MUT:
            # Each physical copy differs in exactly one arithmetic expression in executable code.
            ending = "  # M%02d" % tag
            hits = [i for i, x in enumerate(lines) if x.endswith(ending)]
            check(len(hits) == 1 and lines[hits[0]].count(old) == 1, ("mutation anchor", tag))
            altered = lines[:]
            altered[hits[0]] = altered[hits[0]].replace(old, new)
            data = ("\n".join(altered) + "\n").encode("ascii")
            path.write_bytes(data)
            p = subprocess.run([sys.executable] + flags + [str(path), "--probe"], capture_output=True)
            check(p.returncode == 21 and p.stderr.startswith(b"MATH-FAIL "), ("survival or crash", tag, p.stderr))
            print("M%02d" % tag, hashlib.sha256(data).hexdigest()[:12], p.stderr.decode("ascii").strip())
    print("PHYSICAL mathematical mutants killed: %d/%d" % (len(MUT), len(MUT)))


def main():
    blob = pathlib.Path(__file__).read_bytes()
    layout(blob)
    run("--probe" in sys.argv)
    if "--mutate" in sys.argv:
        mutate(blob)


if __name__ == "__main__":
    try:
        main()
    except MathFailure as err:
        print("MATH-FAIL", err, file=sys.stderr)
        sys.exit(21)
