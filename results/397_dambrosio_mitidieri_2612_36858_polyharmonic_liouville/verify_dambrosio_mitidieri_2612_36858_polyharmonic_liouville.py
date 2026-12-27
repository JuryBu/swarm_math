"""Exact certificates for radial Rellich windows. Python 3.9+, standard library."""
import ast
import functools
import math
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as F


def req(test, name):
    if not test:
        raise ValueError("CHECK: " + name)


def trim(p):
    while p and p[-1] == 0:
        p.pop()
    return p


def mul(p, q):
    v = [0] * (len(p) + len(q) - 1)
    for i, c in enumerate(p):
        for j, b in enumerate(q):
            v[i + j] += c * b
    return trim(v)


def value(p, s):
    v = 0
    for c in reversed(p):
        v = s * v + c
    return v


def pairpol(m, k, ell, a):
    """Return R and H where P(i*x) = R(s) - i*(k-2a)*x*H(s)."""
    r, h = [1], []
    d = k - 2 * a
    for j in range(m):
        n = ell + 2 * j
        b = (n + a) * (n + k - a)
        rr = [0] * (len(r) + 1)
        hh = [0] * (len(r) + 1)
        for i, c in enumerate(r):
            rr[i] += b * c
            rr[i + 1] += c
            hh[i] += c
        for i, c in enumerate(h):
            hh[i] += b * c
            hh[i + 1] += c
            rr[i + 1] -= d * d * c
        r, h = trim(rr), trim(hh)
    return r, h


def direct(m, k, ell, a):
    """Actual shifted Laplacians in their ORIGINAL order (no root re-pairing)."""
    n = k + 2 * m
    lam = ell * (ell + n - 2)
    p = [1]
    for j in range(m):
        v = -a - 2 * j
        p = mul(p, [lam - v * (v + n - 2), -(2 * v + n - 2), -1])
    return p


def alternating(p, parity):
    return [p[i] * (-1) ** (i // 2) for i in range(parity, len(p), 2)]


def primitive(p):
    if not p:
        return []
    g = functools.reduce(math.gcd, p, 0)
    return [x // g for x in p]


def negrem(p, q):
    """Negative remainder up to a STRICTLY POSITIVE scalar."""
    p = p[:]
    while p and len(p) >= len(q):
        b = q[-1]
        c = p[-1] * (1 if b > 0 else -1)
        sh = len(p) - len(q)
        p = [abs(b) * x for x in p]
        for i, t in enumerate(q):
            p[sh + i] -= c * t
        p = primitive(trim(p))
    return [-x for x in p]


def changes(s):
    s = [x for x in s if x]
    return sum(x * y < 0 for x, y in zip(s, s[1:]))


def variations(p):
    req(p and p[0] > 0 and p[-1] > 0, "Sturm endpoints")
    chain = [primitive(p), primitive([i * p[i] for i in range(1, len(p))])]
    while len(chain[-1]) > 1:
        nxt = negrem(chain[-2], chain[-1])
        req(nxt, "unexpected repeated factor")
        chain.append(nxt)
    return changes([r[0] for r in chain]), changes([r[-1] for r in chain]), len(chain)


def triple(k, ell, a):
    t = a * (k - a)
    lam = ell * (ell + k + 4)
    b = 6 * lam + 10 * t - k * k + 12 * k + 40
    c = 3 * lam * lam + (12 * (k + 2) + 6 * t) * lam
    c += 3 * t * t + (12 * k + 40) * t + 8 * (k + 2) * (k + 4)
    return [c, b, 3]


def generic(m, k, h):
    """Strictly positive optimized window (Bernis included); rational h>0."""
    if 2 * h >= k:
        return True
    raw = pairpol(m, k, 0, h)[1]
    den = functools.reduce(math.lcm, (F(x).denominator for x in raw), 1)
    p = primitive([int(x * den) for x in raw])
    if len(p) == 1:
        return p[0] > 0
    req(p[0] > 0 and p[-1] > 0, "radial endpoints")
    chain = [p, primitive([i * p[i] for i in range(1, len(p))])]
    while len(chain[-1]) > 1:
        v = negrem(chain[-2], chain[-1])
        if not v:
            break
        chain.append(v)
    at_zero = changes([next(x for x in row if x) for row in chain])
    at_inf = changes([row[-1] for row in chain])
    return at_zero == at_inf


def last_dimension(m, q):
    req(m >= 3 and q > 1, "window domain")
    h = F(2 * m) * F(q.denominator, q.numerator - q.denominator)
    lo, hi = 0, 1
    while generic(m, hi, h):
        lo, hi = hi, 2 * hi
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if generic(m, mid, h):
            lo = mid
        else:
            hi = mid
    return 2 * m + lo


def good_three(k, h):
    if 2 * h >= k:
        return True
    c, b, unused = triple(k, 0, h)
    return b >= 0 or 12 * c > b * b


def kmax(m):
    for upper, bound in [(3, 24), (4, 13), (5, 9), (6, 8), (8, 7), (12, 6), (28, 5)]:
        if m <= upper:
            return bound
    return 4


def check():
    good = [(3, 24), (4, 13), (5, 9), (6, 8), (8, 7), (12, 6), (28, 5)]
    bad = [(3, 25, 7), (4, 14, 6), (5, 10, F(17, 3)), (6, 9, 6), (7, 8, 6),
           (9, 7, 6), (13, 6, 7), (29, 5, 9)]
    for m in (1, 2, 3, 4, 6, 12, 28, 29):
        for k in (4, 5, 9, 13, 24, 25):
            for ell, a in [(0, 0), (3, 0), (1, F(2, 3)), (2, -1), (0, F(k, 2))]:
                p = direct(m, k, ell, a)
                r, h = pairpol(m, k, ell, a)
                req(r == trim(alternating(p, 0)), "even re-pairing")
                req(trim([(2 * a - k) * t for t in h]) == trim(alternating(p, 1)), "odd re-pairing")
    for m, k in good:
        p = pairpol(m, k, 0, 0)[1]
        req(variations(p) == (1, 1, m), "positive corner")
        req(kmax(m) == k, "good staircase")
    for m, k, x in bad:
        s = x * x
        r, h = pairpol(m, k, 0, 0)
        req(k * s * value(h, s) < 0, "negative corner")
        req(kmax(m) + 1 == k, "bad staircase")
    req(25 * 49 * value(triple(25, 0, 0), 49) == -610050, "first wall")
    for k in (0, 1, 4, 12, 25, 70):
        for ell in (0, 1, 2, 9):
            for a in (0, -1, F(3, 7), F(k, 2), F(1, 40)):
                req(pairpol(3, k, ell, a)[1] == triple(k, ell, a), "weighted closed form")
    for q, last_n in [(2, 121), (3, 76), (4, 61), (5, 53), (7, 45), (11, 39),
                      (17, 36), (25, 34), (51, 32), (101, 31), (241, 31), (242, 30)]:
        h = F(6, q - 1)
        req(last_dimension(3, F(q)) == last_n, "generic Sturm cutoff")
        req(good_three(last_n - 6, h), "weighted covered dimension")
        req(not good_three(last_n - 5, h), "weighted next dimension")
    c, b, unused = triple(25, 0, F(1, 40))
    req(12 * c - b * b == F(977499, 40000), "dimension 31 positive")
    c, b, unused = triple(25, 0, F(1, 50))
    req(12 * c - b * b < 0, "dimension 31 negative discriminant margin")
    for a in [F(6, 241), F(1, 50)]:
        s = -F(triple(25, 0, a)[1], 6)
        req(value(triple(25, 0, a), s) < 0, "rational bad frequency squared")
    x = F(681, 100)
    req(value(triple(25, 0, F(6, 241)), x * x) < 0, "dimension 31 rational witness")
    for m, results in [(4, (76, 49, 35)), (5, (69, 45, 32)), (8, (76, 50, 36)), (13, (101, 67, 49))]:
        for q, max_n in zip((2, 3, 5), results):
            h = F(2 * m, q - 1)
            req(generic(m, max_n - 2 * m, h) and not generic(m, max_n + 1 - 2 * m, h), "higher windows")
    for m, n, q, a in [(3, 31, 241, F(1, 41)), (4, 45, 11, F(1, 2)), (6, 22, 7, 1)]:
        p = q + 1
        beta = n - 2 * m - 2 * a
        for c, e in [(0, -1), (2, 1), (7, -3)]:
            gamma = c + e * a
            pot = gamma - e * F(n - beta, p)
            req(p * pot == p * c - e * (2 * m - a * (q - 1)), "nonlinearity coefficient")
            for x in (1, 2, 5):
                d = n - 2 * m - 2 * a
                r, h = pairpol(m, n - 2 * m, 1, a)
                poly = direct(m, n - 2 * m, 1, a)
                ev = value(alternating(poly, 0), x * x)
                od = x * value(alternating(poly, 1), x * x)
                req(c * ev + e * x * od == c * value(r, x * x) - e * d * x * x * value(h, x * x),
                    "affine linear form")


MUTANTS = [
    ("n = ell + 2 * j", "n = ell + 3 * j"),
    ("d = k - 2 * a", "d = k + 2 * a"),
    ("(n + a) * (n + k - a)", "(n + a) * (n + k + a)"),
    ("rr[i] += b * c", "rr[i] -= b * c"),
    ("rr[i + 1] += c", "rr[i + 1] -= c"),
    ("hh[i] += c\n", "hh[i] -= c\n"),
    ("hh[i] += b * c", "hh[i] -= b * c"),
    ("hh[i + 1] += c", "hh[i + 1] -= c"),
    ("rr[i + 1] -= d * d * c", "rr[i + 1] += d * d * c"),
    ("n = k + 2 * m", "n = k + 2 * m + 1"),
    ("lam = ell * (ell + n - 2)", "lam = ell * (ell + n - 1)"),
    ("v = -a - 2 * j", "v = a - 2 * j"),
    ("-(2 * v + n - 2), -1", "-(2 * v + n - 2), 1"),
    ("** (i // 2)", "** ((i + 2) // 2)"),
    ("return [-x for x in p]", "return [x for x in p]"),
    ("sum(x * y < 0", "sum(x * y > 0"),
    ("t = a * (k - a)", "t = a * (k + a)"),
    ("10 * t - k * k", "9 * t - k * k"),
    ("6 * lam + 10", "5 * lam + 10"),
    ("12 * k + 40\n", "12 * k + 39\n"),
    ("(k + 2) + 6 * t", "(k + 2) + 5 * t"),
    ("3 * t * t + (12", "2 * t * t + (12"),
    ("8 * (k + 2) * (k + 4)", "7 * (k + 2) * (k + 4)"),
    ("12 * c > b * b", "11 * c > b * b"),
    ("return 4\n", "return 5\n"),
    ("return at_zero == at_inf", "return at_zero != at_inf"),
    ("return 2 * m + lo", "return 2 * m + hi"),
    ("gamma = c + e * a", "gamma = c - e * a"),
    ("F(n - beta, p)", "F(n + beta, p)"),
    ("e * d * x * x * value(h", "e * d * x * value(h"),
]


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    if len(sys.argv) == 4 and sys.argv[1] == "--window":
        print(last_dimension(int(sys.argv[2]), F(sys.argv[3])))
        return
    if sys.argv[1:] == ["--core"]:
        check()
        return
    req(sys.argv[1:] in ([], ["--mutate"]), "arguments")
    src = pathlib.Path(__file__).read_bytes()
    req(src.isascii() and b"\r" not in src and src.endswith(b"\n"), "source encoding")
    req(max(map(len, src.splitlines())) <= 115 and not src.startswith(b"#!"), "source layout")
    tree = ast.parse(src)
    req(not any(type(n).__name__ in {"Div", "Assert"} for n in ast.walk(tree)), "source syntax")
    req(not any(isinstance(n, ast.Constant) and type(n.value).__name__ == "float" for n in ast.walk(tree)),
        "source arithmetic")
    check()
    body, tail = src.decode("ascii").split("\nMUTANTS = ", 1)
    with tempfile.TemporaryDirectory() as folder:
        f = pathlib.Path(folder, "physical.py")
        for idx, (old, new) in enumerate(MUTANTS):
            req(body.count(old) == 1 and new != old, "mutation site " + str(idx))
            f.write_bytes((body.replace(old, new, 1) + "\nMUTANTS = " + tail).encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            run = subprocess.run(args + [str(f), "--core"], capture_output=True, timeout=60)
            req(run.returncode != 0 and b"ValueError: CHECK: " in run.stderr, "surviving mutation " + str(idx))
    print("PASS | positive corners: 7 | negative corners: 8 | exact rational arithmetic")
    print("PASS | triharmonic affine cutoffs: 12 | negative source controls:", len(MUTANTS))


if __name__ == "__main__":
    main()
