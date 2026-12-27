"""Exact comparisons of Jordan polytopes, orbit forests and a multivariate Euler product."""
import itertools as it
import math
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def check(b, msg):
    if not b:
        raise Failure(msg)


def parts(n, least=1):
    if not n:
        yield ()
    for i in range(least, n + 1):
        for tail in parts(n - i, i):
            yield (i,) + tail


def bozec(w, d, h):
    # Original Prop. 4.1. r[k] is the number of blocks of size k (not row k).
    w = tuple(sorted(w, reverse=True)) + (0,)
    n = sum(w)
    s = len(w) - 1
    r = (0,) + tuple(w[k - 1] - w[k] for k in range(1, s + 1))
    budget = d + h * sum(k * (k - 1) * r[k] for k in range(1, s + 1))
    tests = [[] for _ in r]
    for mask in range(1, 1 << (s - 1)):
        inc = [0, 0] + [(mask >> j) & 1 for j in range(s - 1)]
        reg = tuple(it.accumulate(inc))
        j = reg.index(1)
        rd = sum(v * b for v, b in zip(reg, r)) * d
        low = rd + n * h * sum(v * (v - 1) * b for v, b in zip(reg, r))
        high = rd + n * h * sum(v * (2 * k - v - 1) * r[k] for k, v in enumerate(reg))
        tests[j].append((reg, low, high))
    deg = [0] * (s + 1)

    def visit(j, tail):
        if j == 1:
            one = budget - sum(k * deg[k] for k in range(2, s + 1))
            return int(r[1] > 0 or one >= 0)
        rd = d * sum(r[j:])
        lo = -((-rd) // n) - tail
        hi = (rd + n * 2 * h * sum((k - 1) * r[k] for k in range(j, s + 1))) // n - tail
        count = 0
        for v in range(lo if r[j] else max(0, lo), hi + 1):
            deg[j] = v
            if all(a <= n * sum(R[k] * deg[k] for k in range(j, s + 1)) <= b for R, a, b in tests[j]):
                count += visit(j - 1, tail + v)
        return count

    return visit(s, 0)


def cycles(w):
    colors = sorted(Counter(w).items())
    for choice in it.product(*(tuple(parts(m)) for _, m in colors)):
        cc = tuple((k, ell) for (k, _), p in zip(colors, choice) for ell in p)
        den = math.prod(ell for _, ell in cc) * math.prod(math.factorial(x) for x in Counter(cc).values())
        yield cc, den


@lru_cache(None)
def tree_value(C, h):
    # Sum of lattice multiplicities of all spanning trees, by weighted Matrix Tree.
    if len(C) == 1:
        return 1
    r = len(C)
    Q = [[0] * (r - 1) for _ in range(r - 1)]
    lens = [l for _, l in C]
    for i, (a, u) in enumerate(C):
        for j in range(i):
            b, v = C[j]
            e = 2 * h * min(a, b) * u * v
            Q[j][j] += e
            if i < r - 1:
                Q[i][i] += e
                Q[i][j] -= e
                Q[j][i] -= e
    # Fraction-free Bareiss; positive definite for h>0.
    if h == 0:
        return 0
    old = 1
    for i in range(r - 2):
        p = Q[i][i]
        check(p != 0, "tree pivot")
        for j in range(i + 1, r - 1):
            for k in range(i + 1, r - 1):
                t = p * Q[j][k] - Q[j][i] * Q[i][k]
                q, rem = divmod(t, old)
                check(rem == 0, "Bareiss exact")
                Q[j][k] = q
        old = p
    z, rem = divmod(Q[-1][-1] * math.gcd(*lens), math.prod(lens))
    check(rem == 0, "tree index")
    return z


@lru_cache(None)
def forests(C, h):
    if not C:
        return 1
    total = 0
    for mask in range(1 << (len(C) - 1)):
        here = (C[0],) + tuple(c for j, c in enumerate(C[1:]) if mask & (1 << j))
        rest = tuple(c for j, c in enumerate(C[1:]) if not mask & (1 << j))
        total += tree_value(here, h) * forests(rest, h)
    return total


def orbit(w, d, h):
    ans = Fraction(0)
    for C, den in cycles(w):
        if d == 0:
            z = forests(C, h)
        else:
            z = tree_value(C, h) if math.gcd(*(ell for _, ell in C)) == 1 else 0
        ans += Fraction(z, den)
    check(ans.denominator == 1, "Burnside integral")
    return ans.numerator


def euler(ones, top):
    series = {(): 1}
    for w, exponent in ones.items():
        if exponent == 0:
            continue
        new = dict(series)
        for p, c in series.items():
            for m in range(1, (top - sum(p)) // sum(w) + 1):
                dest = tuple(sorted(p + m * w))
                coef = math.comb(exponent + m - 1, m)
                new[dest] = new.get(dest, 0) + c * coef
        series = new
    return series


def main(quick):
    totals = [0, 0, 0]
    for h, top in ((0, 9), (1, 7), (2, 6), (3, 5), (4, 4)):
        if quick:
            top = min(top, 5)
        ones = {}
        zeros = {(): 1}
        for n in range(1, top + 1):
            for w in parts(n):
                for d, bank in ((0, zeros), (1, ones)):
                    z = orbit(w, d, h)
                    if h:
                        independent = bozec(w, d, h)
                    else:
                        independent = int(not d or len(w) == 1)
                    check(z == independent, "polytope vs forest h=%d d=%d w=%s" % (h, d, w))
                    bank[w] = z
                    totals[0] += 1
        e = euler(ones, top)
        for w in zeros:
            check(e.get(w, 0) == zeros[w], "colored Euler product")
            totals[1] += 1
        for n in range(2, top + 1):
            sub = (1,) * (n - 2) + (2,)
            conv = sum(ones[(1,) * (k - 2) + (2,)] * zeros[(1,) * (n - k)] for k in range(2, n + 1))
            check(conv == zeros[sub], "subregular convolution")
            totals[2] += 1
    return tuple(totals)


# The mutation table uses strings split at runtime to avoid changing the test specification itself.
def mutations():
    pairs = [
        ("n = sum(w)", "n = 1"),
        ("w[k - 1] - w[k]", "w[k - 1] + w[k]"),
        ("budget = d + h", "budget = d - h"),
        ("sum(k * deg[k]", "sum((k + 1) * deg[k]"),
        ("or one >= 0", "or one > 0"),
        ("lo if r[j]", "lo + 1 if r[j]"),
        ("max(0, lo)", "max(1, lo)"),
        ("hi + 1):", "hi):"),
        ("rd = d * sum(r[j:])", "rd = (d + 1) * sum(r[j:])"),
        ("-((-rd) // n)", "-((-rd) // n) + 1"),
        ("2 * k - v - 1", "2 * k - v - 2"),
        ("v * (v - 1) * b", "v * (v + 1) * b"),
        ("a <= n * sum", "a < n * sum"),
        ("<= b for R", "< b for R"),
        ("count += visit(j - 1, tail + v)", "count += visit(j - 1, tail - v)"),
        ("min(a, b) * u * v", "max(a, b) * u * v"),
        ("e = 2 * h", "e = 3 * h"),
        ("Q[j][j] += e", "Q[j][j] += 2 * e"),
        ("Q[i][j] -= e", "Q[i][j] += e"),
        ("Q[j][i] -= e", "Q[j][i] = 0"),
        ("* math.gcd(*lens)", "* (1 + math.gcd(*lens))"),
        ("in Counter(cc).values()", "in [1]"),
        ("z = forests(C, h)", "z = tree_value(C, h)"),
        ("in C)) == 1 else", "in C)) >= 1 else"),
        ("if not mask & (1 << j)", "if mask & (1 << j) and j > 0"),
        ("total += tree_value", "total += 2 * tree_value"),
        ("exponent + m - 1, m", "exponent + m, m"),
        ("new.get(dest, 0) + c * coef", "new.get(dest, 0) + coef"),
        ("math.prod(ell for _, ell in cc)", "math.prod(1 for _, ell in cc)"),
        ("sum(w) + 1):", "sum(w)):"),
    ]
    src = Path(__file__).read_text(encoding="ascii")
    body, marker, tail = src.partition("# The mutation table")
    check(bool(marker), "mutation boundary")
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for i, (a, b) in enumerate(pairs):
            check(body.count(a) == 1, "unique mutation site %d" % (i + 1))
            new = body.replace(a, b, 1) + marker + tail
            p = Path(tmp, "mutation_%02d.py" % (i + 1))
            p.write_bytes(new.encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [str(p), "--quick"]
            run = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            check(run.returncode == 3 and not run.stderr and run.stdout.startswith(b"FAIL "),
                  "mutant %d rc=%d output=%r %r" % (i + 1, run.returncode, run.stdout, run.stderr[:100]))
            killed += 1
    return killed


if __name__ == "__main__":
    try:
        quick = sys.argv[1:] == ["--quick"]
        check(quick or sys.argv[1:] in ([], ["--mutations"]), "arguments")
        n, m, k = main(quick)
        print("PASS geometric coefficients=%d multidegrees=%d convolutions=%d" % (n, m, k))
        if sys.argv[1:] == ["--mutations"]:
            print("PASS independent physical mathematical rejections=%d" % mutations())
    except Failure as exc:
        print("FAIL " + str(exc))
        sys.exit(3)
