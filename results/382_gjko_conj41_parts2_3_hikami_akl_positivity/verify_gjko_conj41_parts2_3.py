"""Exact finite checks for the two positivity theorems. Run with --mutate for source mutations."""
import ast
import math
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from functools import lru_cache


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def times(a, b):
    n = len(a)
    return tuple(sum(a[i] * b[j - i] for i in range(j + 1)) for j in range(n))


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def scal(s, a):
    return tuple(s * x for x in a)


def basis(n, c=1):
    return (c,) + (0,) * n


@lru_cache(None)
def power_q(n, e):
    return tuple((-1) ** i * math.comb(e, i) if i <= e else 0 for i in range(n + 1))


@lru_cache(None)
def gauss(n, a, b, step):
    if b < 0 or b > a:
        return basis(n, 0)
    if b == 0 or b == a:
        return basis(n)
    shifted = times(power_q(n, step * (a - b)), gauss(n, a - 1, b - 1, step))
    return plus(gauss(n, a - 1, b, step), shifted)


def direct(n, t, ell):
    # ell is None for the Ramanujan family. Polynomial variable is T=1-q.
    g = ell is None
    qstep = 2 if g else 1

    @lru_cache(None)
    def inner(i, top):
        if i == 0:
            return basis(n)
        topbin = top + int(not g and i == ell)
        res = basis(n, 0)
        for s in range(topbin + 1):
            e = 2 * s * (s + 1) if g else s * s + int(i > ell) * s
            z = times(power_q(n, e), gauss(n, topbin, s, qstep))
            res = plus(res, times(z, inner(i - 1, s)))
        return res

    v, fac = basis(n, 0), basis(n)
    for top in range(n + 1):
        shift = top if g else 0
        v = plus(v, times(fac, times(power_q(n, shift), inner(t - 1, top))))
        h = 2 * top + 1 if g else top + 1
        fac = times(fac, plus(basis(n), scal(-1, power_q(n, h))))
    return v


def transform(v, weight, signed):
    # Replace T by weight*X/(1+signed*X).
    return (v[0],) + tuple(
        sum(v[h] * weight ** h * (-signed) ** (j - h) * math.comb(j - 1, h - 1)
            for h in range(1, j + 1)) for j in range(1, len(v)))


def kernel(n, t, ell):
    g = ell is None
    m = 2 * t + 1
    b = 1 if g else 2 * (ell + 1)
    den = [Q((-1) ** j * m ** (2 * j), math.factorial(2 * j) * (4 ** j if g else 1))
           for j in range(n + 1)]
    num = [Q((-1) ** j * b ** (2 * j), math.factorial(2 * j + int(not g)) * (4 ** j if g else 1))
           for j in range(n + 1)]
    c = []
    for j in range(n + 1):
        c.append(num[j] - sum(den[i] * c[j - i] for i in range(1, j + 1)))
    scale = m if g else 8 * m
    lam = Q(t * t, m) if g else Q((m - b) ** 2, scale)
    const = 1 if g else ell + 1
    d = [Q(math.factorial(2 * j + int(not g)), scale ** j) * c[j] for j in range(n + 1)]
    return lam, const, d


def residue_moments(n, t, ell):
    # Solve (1-exp(-P*x))*F=sum_r w_r exp(-r*x) by triangular coefficient matching.
    g = ell is None
    m = 2 * t + 1
    if g:
        period, scale, const, factor = 2 * m, m, 1, Q(1)
        plusr = (t, t + 1)
        minusr = (period - t, period - t - 1)
    else:
        b = 2 * (ell + 1)
        period, scale, const, factor = 4 * m, 8 * m, ell + 1, Q(-1, 2)
        plusr = (m - b, 3 * m + b)
        minusr = (m + b, 3 * m - b)
    bound = 2 * n + int(not g)
    den = [0] + [-Q((-period) ** r, math.factorial(r)) for r in range(1, bound + 2)]
    out = []
    for i in range(1, bound + 2):
        v = sum((-r) ** i for r in plusr) - sum((-r) ** i for r in minusr)
        rhs = Q(v, math.factorial(i)) - sum(den[i - h] * out[h] for h in range(i - 1))
        out.append(Q(rhs, period))
    ans = []
    for j in range(n + 1):
        p = 2 * j + int(not g)
        ans.append(Q((-1) ** (p + j) * math.factorial(p), const * scale ** j) * factor * out[p])
    return ans


def reciprocal(lam, const, d):
    # Functional on (Y+lambda) falling factorial, independent of binomial transform.
    p = [Q(1)]
    a = []
    for j in range(len(d)):
        a.append(Q(const, math.factorial(j)) * sum(x * y for x, y in zip(p, d)))
        z = lam - j
        p = plus([0] + p, [z * u for u in p] + [0])
        p = list(p)
    return tuple(a)


def cert(t, ell, n):
    lam, const, d = kernel(n, t, ell)
    need(d[:9] == residue_moments(8, t, ell), "signed residue moments")
    delta = lam - math.floor(lam)
    x = 2 * t + 1
    for j in range(1, n + 1):
        s = Q(j * (j + 1), 2) - j * delta
        margin = d[j] - s * d[j - 1]
        need(margin >= 0 if j == 1 else margin > 0, "moment")
        if ell is None:
            if j == 1:
                need(d[1] + lam == t, "first G")
            else:
                need(4 * x * (2 * j - 1) >= 10 * (j + 1), "G rational comparison")
        elif t >= 2:
            gamma = 1 - Q((ell + 1) ** 2, x ** 2)
            need(2 * x * gamma * (2 * j + 1) > 10 * (j + 1), "X rational comparison")
        elif j == 1:
            need(d[1] == s == Q(23, 24), "trefoil equality")
        else:
            need(2 * x * (2 * j + 1) >= 10 * (j + 1), "trefoil comparison")
    return reciprocal(lam, const, d)


# Listed reciprocal coefficients of G from GJKO v2 Table 7, for testing its unsigned pattern.
ROWS = (
    (1, 1, 3, 11, 50, 280, 1892, 15052, 137957),
    (1, 2, 8, 42, 293, 2630, 29054, 380894, 5773064),
    (1, 3, 15, 103, 977, 12137, 186601, 3411009, 72158001),
    (1, 4, 24, 204, 2454, 39000, 768720, 18028512),
    (1, 5, 35, 355, 5180, 100346, 2413318, 69085190),
)


def dilation_check():
    # Formal dilation identity X_4^(2)(q) = 3 * X_1^(0)(q^3) at q = 1 - T.
    lhs = direct(8, 4, 2)
    base = direct(8, 1, 0)
    z = plus(basis(8), scal(-1, power_q(8, 3)))
    rhs = basis(8, 0)
    zp = basis(8)
    for c in base:
        rhs = plus(rhs, scal(3 * c, zp))
        zp = times(zp, z)
    need(lhs == rhs, "dilation identity")


def verify():
    cases = [(m, ell) for m in range(1, 8) for ell in range(m)] + [(k, None) for k in range(1, 9)]
    for t, ell in cases:
        v = direct(9, t, ell)
        a = cert(t, ell, 15)
        rec = transform(v, 1, 1)
        mob = transform(v, 2, 1)
        need(all(u > 0 for u in v + rec + mob), "integer positivity")
        need(rec == a[:10], "independent kernel versus nested polynomial")
        need(mob == transform(a[:10], 2, -1), "Mobius composition")
        if ell is None and t <= 5:
            row = ROWS[t - 1]
            need(transform(v, 1, -1)[:len(row)] == row, "printed pattern")
            need(rec[2] != row[2], "reciprocal is not unsigned")
    dilation_check()
    lam, _, d = kernel(5, 1, None)
    need(lam == Q(1, 3) and d[1] == Q(2, 3), "G equality")
    need(transform(direct(5, 1, None), 2, 1) == (1, 2, 6, 34, 278, 2978), "AKL Mobius")
    need(direct(5, 1, None) == (1, 1, 2, 6, 25, 135), "AKL first row")
    need(direct(5, 2, None) == (1, 2, 6, 28, 189, 1680), "AKL second row")
    need(transform(direct(8, 1, None), 1, 1) == (1, 1, 1, 3, 12, 64, 420, 3276, 29581), "true row")
    need(22 ** 2 < 10 * 7 ** 2, "pi rational bound")


# MUTATION MANIFEST
EDITS = [
    ("Q(-1, 2)", "Q(+1, 2)"),
    ("3 * m + b)", "3 * m - b)"),
    ("period - t - 1)", "period - t + 1)"),
    ("step * (a - b)", "step * b"),
    ("i == ell", "i != ell"),
    ("2 * s * (s + 1)", "2 * s * s + s"),
    ("int(i > ell)", "int(i >= ell)"),
    ("shift = top if g", "shift = 0 if g"),
    ("2 * top + 1 if g", "2 * top + 2 if g"),
    ("(-signed) **", "(signed) **"),
    ("weight ** h", "weight ** (h-1)"),
    ("m - b) ** 2", "m + b) ** 2"),
    ("m if g else 8 * m", "m if g else 4 * m"),
    ("const = 1 if g else ell + 1", "const = 1 if g else 1"),
    ("num[j] - sum", "num[j] + sum"),
    ("z = lam - j", "z = lam + j"),
    ("margin >= 0 if j", "margin > 0 if j"),
    ("s == Q(23, 24)", "s == Q(22, 24)"),
    ("d[1] == Q(2, 3)", "d[1] == Q(1, 3)"),
    ("Q((ell + 1) ** 2, x ** 2)", "Q((ell + 1) ** 2, x)"),
    ("4 * x * (2 * j - 1)", "2 * x * (2 * j - 1)"),
]


def sourcecheck(raw):
    need(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "ASCII/LF")
    need(not raw.startswith(b"#!") and max(map(len, raw.splitlines())) <= 115, "layout")
    tree = ast.parse(raw)
    bad = "fl" + "oat"
    for node in ast.walk(tree):
        need(not isinstance(node, (ast.Assert, ast.Div)), "forbidden syntax")
        if isinstance(node, ast.Constant):
            need(type(node.value).__name__ != bad, "disallowed constant")


def mutate(raw):
    s = raw.decode("ascii")
    head, tail = s.split("# MUTATION MANIFEST\n", 1)
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(EDITS):
            need(head.count(old) == 1, "mutation anchor " + str(i))
            path = os.path.join(tmp, "variant_" + str(i) + ".py")
            with open(path, "wb") as f:
                f.write((head.replace(old, new) + "# MUTATION MANIFEST\n" + tail).encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            p = subprocess.run([sys.executable] + flags + [path], capture_output=True, timeout=90)
            need(p.returncode != 0 and b"ValueError:" in p.stderr, "surviving/invalid mutant " + str(i))
    print("physical source mutations rejected:", len(EDITS))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    args = sys.argv[1:]
    need(args in ([], ["--mutate"]), "usage: [--mutate]")
    raw = pathlib.Path(__file__).read_bytes()
    sourcecheck(raw)
    verify()
    print("PASS: 36 parameter cases; direct jets to degree 9; moment tests through 15; five printed rows.")
    if args:
        mutate(raw)


if __name__ == "__main__":
    main()
