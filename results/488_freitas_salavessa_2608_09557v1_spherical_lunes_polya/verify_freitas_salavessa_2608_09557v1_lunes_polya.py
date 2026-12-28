"""Exact finite and interval certificates for the spherical lune threshold."""
import ast
import functools
import math
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as F

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

D = 10 ** 35
NLOG = 48
NEXP = 36


def need(ok, label):
    if not ok:
        raise ValueError(label)


def ceilq(a, b):
    return -((-a) // b)


def enclosure(x):
    return x.numerator * D // x.denominator, ceilq(x.numerator * D, x.denominator)


def point(a, b=1):
    return enclosure(F(a, b))


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def neg(x):
    return -x[1], -x[0]


def scale(x, k):
    a, b = x[0] * k, x[1] * k
    return min(a, b), max(a, b)


def mul(x, y):
    v = tuple(a * b for a in x for b in y)
    return min(v) // D, ceilq(max(v), D)


def divi(x, k):
    return x[0] // k, ceilq(x[1], k)


def root(x):
    lo = math.isqrt(x[0] * D)
    hi = math.isqrt(x[1] * D)
    return lo, hi + int(hi * hi != x[1] * D)


def logcore(t):
    z = (t - 1) * F(1, t + 1)
    u = enclosure(z)
    zz = mul(u, u)
    s = point(0)
    for j in range(NLOG):
        s = add(s, divi(u, 2 * j + 1))
        u = mul(u, zz)
    err = ceilq(9 * u[1], 8 * (2 * NLOG + 1))
    return 2 * s[0], 2 * (s[1] + err)


@functools.lru_cache(None)
def logb(t):
    k = 0
    while t < 1:
        t *= 2
        k -= 1
    while t > 2:
        t *= F(1, 2)
        k += 1
    return add(logcore(t), scale(logcore(F(2)), k))


def expsmall(x):
    need(0 <= x <= 2 * D, "exp input")
    y = x, x
    term = point(1)
    s = point(1)
    for j in range(1, NEXP + 1):
        term = divi(mul(term, y), j)
        s = add(s, term)
    first = divi(mul(term, y), NEXP + 1)
    return s[0], s[1] + 2 * first[1]


def expneg(x):
    def one(t):
        if t >= 0:
            return expsmall(t)
        a, b = expsmall(-t)
        return D * D // b, ceilq(D * D, a)
    return one(x[0])[0], one(x[1])[1]


@functools.lru_cache(None)
def qb(s):
    i = add(mul(enclosure(s + 1), logb(s + 1)), neg(mul(enclosure(s), logb(s))))
    return expneg(scale(add(i, point(-1)), 2))


def logl(s):
    return logb(1 + F(1, s))


def slope(q, ell):
    t = mul(q, ell)
    return add(mul(t, t), neg(add(point(1, 4), q)))


def signcell(a, b, pos):
    if pos:
        return slope(qb(a), logl(b))[0] > 0
    return slope(qb(b), logl(a))[1] < 0


def cover(a, b, positive, depth=0):
    if signcell(a, b, positive):
        return 1
    need(depth < 20, "subdivision")
    h = (a + b) * F(1, 2)
    return cover(a, h, positive, depth + 1) + cover(h, b, positive, depth + 1)


def constant():
    a, b = F(18, 1000), F(24, 1000)
    need(logb(F(8))[0] > 2 * D and logb(F(1001))[0] > 6 * D, "left tail")
    need(36 * F(1, 64) > F(3, 8), "derivative left")
    cells = cover(F(1, 1000), a, True), cover(b, F(3, 5), False)
    ell = logl(a)
    need(scale(mul(ell, ell), 2)[1] < enclosure(F(1, b * (b + 1)))[0], "strict concavity")
    ra, rb = F(210010725183835, 10 ** 16), F(210010725183836, 10 ** 16)
    need(signcell(ra, ra, True) and signcell(rb, rb, False), "root separation")
    v = qb(ra)[0], qb(rb)[1]
    c = add(add(root(add(v, point(1, 4))), point(-1, 2)), neg((enclosure(ra)[0], enclosure(rb)[1])))
    ca, cb = F(124039982751141, 10 ** 15), F(124039982751142, 10 ** 15)
    need(enclosure(ca)[1] < c[0] <= c[1] < enclosure(cb)[0], "constant enclosure")
    need(F(1, 8) * F(1, F(3, 5) + F(1, 2)) < ca and ca > F(1, 9), "Jensen tail and compact cutoff")
    ll, lh = logl(rb)[0], logl(ra)[1]
    need(2574688256 * lh < 10 ** 10 * D < 2574688257 * ll, "log shift coefficient")
    al = add(logb(ca), neg(divi(logb(rb * (1 + rb)), 2)))
    ah = add(logb(cb), neg(divi(logb(ra * (1 + ra)), 2)))
    al = add(al, enclosure(F(1, 2 * (1 + cb + rb))))[0]
    ah = add(ah, enclosure(F(1, 2 * (1 + ca + ra))))[1]
    need(697002436 * lh < 10 ** 10 * al <= 10 ** 10 * ah < 697002437 * ll, "rounding constant")
    return cells


def cut(n, p):
    return max(1, ceilq(n * n, 4 * (p - 1)))


def count(n, p, k):
    return sum(math.comb(k - j * p + n - 1, n - 1) for j in range(1, k // p + 1))


def margin(n, p, k, m):
    return (k * (k + n - 1)) ** n - (math.factorial(n) * p * m) ** 2


def failures(n, p):
    t = cut(n, p)
    end = t + p
    seq = [0] * end
    bad = []
    for k in range(p, end):
        seq[k] = seq[k - p] + math.comb(k - p + n - 1, n - 1)
        if margin(n, p, k, seq[k]) < 0:
            bad.append(k)
    # If the last p representatives are positive, the entire remaining tail passes.
    need(all(k < t for k in bad), "tail begins before final failure")
    return tuple(bad)


def tables():
    rows = []
    late = []
    pairs = 0
    for n in range(3, 41):
        good = []
        for p in range(2, n):
            bad = failures(n, p)
            pairs += 1
            if not bad:
                good.append(p)
            elif p not in bad:
                late.append((n, p, bad))
        want = sum(n >= h for h in (9, 17, 24, 32, 40)) + 2
        need(good == list(range(want, n)), "threshold sequence")
        rows.append(good[0])
    need((24, 4, (5,)) in late, "second chain")
    need(failures(32, 5) == (5, 6, 7), "three chains")
    return pairs, late


def probes():
    need(ceilq(12, 3) == 4 and ceilq(-5, 3) == -1 and ceilq(1, 3) == 1, "ceil")
    need(point(1, 3) == (D // 3, D // 3 + 1) and point(-1) == (-D, -D), "enclosure")
    need(add((2, 6), (8, 16)) == (10, 22) and neg((2, 6)) == (-6, -2), "sum")
    need(scale((-2, 6), -3) == (-18, 6) and scale((2, 6), 3) == (6, 18), "scaling")
    need(mul((-2, 3), (-D - 1, D + 2)) == (-4, 4), "multiplication")
    need(divi((-3, 8), 3) == (-1, 3) and divi((0, 6), 3) == (0, 2), "division")
    need(root((D, D)) == (D, D) and root((0, 1))[1] ** 2 >= D, "sqrt bound")
    for x, l, h in ((2, 6931471805599453, 6931471805599454), (3, 10986122886681096, 10986122886681097)):
        ll, hh = logb(F(x))
        need(D * l < ll * 10 ** 16 <= hh * 10 ** 16 < D * h, "log interval")
    e = expsmall(D)
    need(e[0] * 10 ** 16 > 27182818284590452 * D and e[1] * 10 ** 16 < 27182818284590453 * D, "exp")
    v = expneg(point(-1))
    need(v[0] * 10 ** 16 > 3678794411714423 * D and v[1] * 10 ** 16 < 3678794411714424 * D, "exp negative")
    need(logb(F(1, 2)) == neg(logb(F(2))), "reciprocal log")
    need(qb(F(1, 50))[0] > D // 8 and qb(F(1, 50))[1] < D // 5, "entropy")
    need(count(5, 3, 11) == 636 and count(3, 2, 2) == 1, "direct count")
    need(margin(3, 2, 2, 1) == 368, "margin")
    need(cut(24, 4) == 48 and cut(5, 3) == 4, "tail cutoff")
    need(failures(24, 4) == (5,), "chain recurrence")
    need((5 * 28) ** 12 // (math.factorial(24) * 4) == 22 and count(24, 4, 5) == 24, "order index")
    # Independent multiplicity prefix; endpoint checks the full-binomial block sum.
    for n in (3, 5, 24):
        for p in (2, 4, 7):
            total = 0
            for k in range(p, 4 * p + 2):
                total += sum(math.comb(k - j * p + n - 2, n - 2) for j in range(1, k // p + 1))
                need(total == count(n, p, k), "multiplicity prefix")


def shifted_blocks():
    out = []
    for n, p, target in ((100, 12, 1), (250, 31, 4), (500, 62, 9), (1000, 124, 20)):
        def score(k):
            return F(count(n, p, k) ** 2, (k * (k + n - 1)) ** n)
        scores = [score(k) for k in range(p, 2 * p)]
        best = max(scores)
        need(scores.index(best) == target and scores.count(best) == 1, "worst single-block offset")
        need(margin(n, p, p + target, count(n, p, p + target)) < 0, "higher-dimensional failure")
        out.append((n, p, target))
    return out


def identities():
    # Dense identity test by polynomial interpolation: the dimensions here exceed all partial degrees.
    for n in range(4, 10):
        for r in range(7):
            for p in range(2, 8):
                lhs = (2 * r + p) * (2 * r + p + 2 * n - 2) - (2 * r + n) ** 2
                rhs = 4 * (p - 1) * r + p * (p + 2 * n - 2) - n ** 2
                need(lhs == rhs, "AM-GM square identity")
                h = r * (r + n - 1)
                need((2 * r + n - 1) ** 2 == 4 * h + (n - 1) ** 2, "quadratic derivative identity")
    need(F(6, 5) < 2 and F(3, 5) + F(1, 2) == F(11, 10), "Jensen cutoff")
    need(logb(F(4))[0] > D and logb(F(101))[1] < 5 * D, "rounding constants")


def run():
    probes()
    identities()
    cells = constant()
    pairs, late = tables()
    print("rho: (0.0210010725183835, 0.0210010725183836)")
    print("c: (0.124039982751141, 0.124039982751142)")
    print("log-shift coefficient (0.2574688256,0.2574688257); constant (0.0697002436,0.0697002437)")
    print("sign-cover leaf counts:", cells)
    print("maximal violating first-block offsets (n,p,r):", shifted_blocks())
    print("all chains certified; (n,p) pairs:", pairs)
    print("minimal p: 3..8=2; 9..16=3; 17..23=4; 24..31=5; 32..39=6; 40=7")
    print("all fail-only-after-first pairs and bad K:", late)


MUTANTS = [
    ("D = 10 ** 35", "10 ** 35", "10 ** 12"),
    ("NLOG = 48", "48", "4"),
    ("NEXP = 36", "36", "5"),
    ("return -((-a) // b)", "-((-a) // b)", "a // b"),
    ("return x.numerator * D //", "x.numerator * D //", "x.numerator * (D + 1) //"),
    ("return enclosure(F(a, b))", "F(a, b)", "F(a + 1, b)"),
    ("return x[0] + y[0],", "x[0] + y[0]", "x[0] - y[0]"),
    ("return -x[1], -x[0]", "-x[1]", "-x[0]"),
    ("a, b = x[0] * k,", "x[0] * k", "x[0] + k"),
    ("return min(a, b), max(a, b)", "min(a, b)", "a"),
    ("v = tuple(a * b", "a * b", "a + b"),
    ("return min(v) // D,", "min(v) // D", "ceilq(min(v), D)"),
    ("return x[0] // k,", "ceilq(x[1], k)", "x[1] // k"),
    ("lo = math.isqrt(x[0] * D)", "x[0] * D", "x[0]"),
    ("hi + int(hi * hi != x[1] * D)", "hi + int", "hi - int"),
    ("z = (t - 1) * F", "t + 1", "t + 2"),
    ("zz = mul(u, u)", "mul(u, u)", "u"),
    ("s = add(s, divi(u,", "2 * j + 1", "2 * j + 2"),
    ("u = mul(u, zz)", "mul(u, zz)", "mul(u, u)"),
    ("return 2 * s[0]", "2 * s[0]", "s[0]"),
    ("k -= 1", "-=", "+="),
    ("k += 1", "+=", "-="),
    ("return add(logcore(t),", "logcore(F(2))", "logcore(F(1))"),
    ("for j in range(1, NEXP + 1)", "NEXP + 1", "NEXP // 4"),
    ("term = divi(mul(term, y), j)", ", j)", ", j + 1)"),
    ("s = add(s, term)", "add(s, term)", "add(s, divi(term, 2))"),
    ("return D * D // b,", "D * D // b", "D * D // (2 * b)"),
    ("return one(x[0])[0],", "one(x[1])[1]", "one(x[1])[1] + D"),
    ("i = add(mul(enclosure(s + 1)", "neg(mul(enclosure(s), logb(s)))", "mul(enclosure(s), logb(s))"),
    ("return expneg(scale", "point(-1)", "point(0)"),
    ("return logb(1 + F(1, s))", "1 + F(1, s)", "2 + F(1, s)"),
    ("t = mul(q, ell)", "mul(q, ell)", "mul(q, q)"),
    ("return add(mul(t, t)", "point(1, 4)", "point(1, 3)"),
    ("return slope(qb(a),", "[0] > 0", "[0] < 0"),
    ("return slope(qb(b),", "[1] < 0", "[1] > 0"),
    ("ra, rb = F(210010725183835", "210010725183835", "210010725183840"),
    ("ca, cb = F(124039982751141", "124039982751142", "124039982751140"),
    ("return max(1, ceilq", "4 * (p - 1)", "4 * p"),
    ("return sum(math.comb", "n - 1, n - 1", "n - 2, n - 2"),
    ("return (k * (k + n - 1))", "k + n - 1", "k + n"),
    ("seq[k] = seq[k - p]", "seq[k - p]", "seq[k - p] + 1"),
    ("if margin(n, p, k,", "< 0", "> 0"),
    ("bad.append(k)", "append(k)", "append(k - p)"),
    ("want = sum(n >= h", "17, 24", "18, 24"),
    ("total += sum(math.comb", "k // p + 1", "k // p"),
]


def mutations():
    data = pathlib.Path(__file__).read_bytes()
    prefix, suffix = data.decode("ascii").split("\nMUTANTS = [", 1)
    lines = prefix.splitlines(True)
    with tempfile.TemporaryDirectory() as work:
        for i, (tag, old, new) in enumerate(MUTANTS):
            ids = [j for j, s in enumerate(lines) if tag in s]
            need(len(ids) == 1, "unique site " + tag)
            j = ids[0]
            need(lines[j].count(old) == 1 and old != new, "single edit " + old)
            clone = lines[:]
            clone[j] = clone[j].replace(old, new)
            path = pathlib.Path(work, "variant_%02d.py" % i)
            path.write_bytes(("".join(clone) + "\nMUTANTS = [" + suffix).encode("ascii"))
            for extra in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + extra + [str(path)]
                out = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=20)
                need(out.returncode != 0 and b"SyntaxError" not in out.stderr, "survivor/syntax " + tag)
                need(b"ValueError: line width" not in out.stderr, "style-only mutant")
    print("physical single-line mutants rejected in both modes:", len(MUTANTS))


def style():
    data = pathlib.Path(__file__).read_bytes()
    s = data.decode("ascii")
    need(b"\r" not in data and data.endswith(b"\n") and not data.startswith(b"#!"), "LF or shebang")
    need(max(map(len, s.splitlines())) <= 115, "line width")
    for node in ast.walk(ast.parse(s)):
        need(not isinstance(node, (ast.Assert, ast.Div)), "forbidden AST node")
        if isinstance(node, ast.Constant):
            need(not isinstance(node.value, float), "float literal")


if __name__ == "__main__":
    style()
    run()
    if sys.argv[1:] == ["--mutations"]:
        mutations()
