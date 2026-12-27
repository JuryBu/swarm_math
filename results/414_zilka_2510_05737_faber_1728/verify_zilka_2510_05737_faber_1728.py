from __future__ import annotations

import argparse
import hashlib
import math
import subprocess
import sys
import tempfile
from functools import lru_cache
from pathlib import Path


class Mismatch(ValueError):
    pass


def check(value, why):
    if not value:
        raise Mismatch(why)


def product(a, b, n):
    return tuple(sum(a[j] * b[i - j] for j in range(i + 1)) for i in range(n + 1))


def unit(n):
    return (1,) + (0,) * n


def inverse(a, n):
    check(a[0] == 1, "unit inverse")
    b = [1]
    for i in range(1, n + 1):
        b.append(-sum(a[j] * b[i - j] for j in range(1, i + 1)))
    return tuple(b)


def powers(a, last, n):
    ans = [unit(n)]
    for _ in range(last):
        ans.append(product(ans[-1], a, n))
    return ans


def eisenstein(weight, n):
    table = {4: 240, 6: -504, 8: 480, 10: -264, 14: -24}
    a = [0] * (n + 1)
    a[0] = 1
    for d in range(1, n + 1):
        term = table[weight] * d ** (weight - 1)
        for h in range(d, n + 1, d):
            a[h] += term
    return tuple(a)


def delta0(n):
    # Multiply by (1-q^h)^24 using the binomial expansion at each h.
    a = unit(n)
    for h in range(1, n + 1):
        factor = list(unit(n))
        for j in range(1, min(24, n // h) + 1):
            factor[h * j] = (-1) ** j * math.comb(24, j)
        a = product(a, factor, n)
    return a


class Series:
    def __init__(self, n):
        self.n = n
        self.ek = {w: eisenstein(w, n) for w in (4, 6, 8, 10, 14)}
        self.ek[0] = unit(n)
        e4, e6 = self.ek[4], self.ek[6]
        self.e4pow = powers(e4, 3, n)
        self.d0 = delta0(n)
        self.ine6 = inverse(e6, n)
        self.inpi = powers(inverse(self.d0, n), n, n)
        self.j0 = product(self.e4pow[3], self.inpi[1], n)
        self.jpow = powers(self.j0, n, n)
        self.ie = {w: inverse(a, n) for w, a in self.ek.items()}
        self.einvpow = powers(self.ine6, 2 * n + 2, n)

    def identities(self):
        n = self.n
        e4, e6 = self.ek[4], self.ek[6]
        e62 = product(e6, e6, n)
        diff = tuple(x - y for x, y in zip(self.e4pow[3], e62))
        check(diff == (0,) + tuple(1728 * t for t in self.d0[:-1]), "Jacobi")
        numerator = product(self.e4pow[2], e6, n)
        deriv = product(numerator, self.inpi[1], n)
        check(tuple((i - 1) * t for i, t in enumerate(self.j0)) == tuple(-v for v in deriv), "derivative")
        check(self.j0[:4] == (1, 744, 196884, 21493760), "j prefix")
        check(self.inpi[1][:4] == (1, 24, 324, 3200), "partition prefix")
        check(self.ine6[:3] == (1, 504, 270648), "reciprocal E6 prefix")
        check(all(x > 0 for a in (e4, self.inpi[1], self.ine6) for x in a), "positive factors")
        for w, (a, b) in EXPONENTS.items():
            check(self.ek[w] == product(self.e4pow[a], (unit(n), e6)[b], n), "weight factorization")

    @lru_cache(None)
    def target(self, ell, w):
        return product(self.inpi[ell], self.ie[w], self.n)

    def direct(self, ell, w, m):
        # Triangular cancellation in j, not in j-1728, via its Laurent principal part.
        degree = ell - m
        target = self.target(ell, w)
        coeff = [0] * (degree + 1)
        for s in range(degree, -1, -1):
            cross = sum(coeff[i] * self.jpow[i][i - s] for i in range(s + 1, degree + 1))
            coeff[s] = target[degree - s] - cross
        return coeff

    @lru_cache(None)
    def denominator(self, w, r):
        a, b = EXPONENTS[w]
        return product(self.e4pow[2 - a], self.einvpow[2 * r + 1 + b], self.n)

    def residue(self, ell, w, m, r):
        h = ell - m - r
        p = self.inpi[ell - r]
        b = self.denominator(w, r)
        return sum(p[i] * b[h - i] for i in range(h + 1))


EXPONENTS = {0: (0, 0), 4: (1, 0), 6: (0, 1), 8: (2, 0), 10: (1, 1), 14: (2, 1)}


def horner_shift(cs):
    out = []
    for c in reversed(cs):
        new = [0] * (len(out) + 1)
        for i, a in enumerate(out):
            new[i] += 1728 * a
            new[i + 1] += a
        new[0] += c
        out = new
    return out


def inspect(ser, ell, w, m, compare):
    d = ell - m
    cs = horner_shift(ser.direct(ell, w, m))
    check(len(cs) == d + 1 and cs[-1] == 1, "degree and leading term")
    check(all(v > 0 for v in cs), "Taylor positivity")
    if compare:
        for r, v in enumerate(cs):
            h = d - r
            exponent = 2 * r + 1 + EXPONENTS[w][1]
            lower = math.comb(exponent + h - 1, h) * 504 ** h
            check(v == ser.residue(ell, w, m, r), "independent Taylor coefficient")
            check(v >= lower, "coefficient lower bound")
    return cs


def probes():
    # High-weight direct search: perform no residue computation in this pass.
    s = Series(80)
    count = entries = 0
    digest = hashlib.sha256()
    for ell in range(15, 81):
        ms = range(ell + 1)
        for w in EXPONENTS:
            for m in ms:
                cs = inspect(s, ell, w, m, False)
                digest.update((str((ell, w, m, cs)) + "\n").encode("ascii"))
                count += 1
                entries += len(cs)
    print("high direct", count, entries, digest.hexdigest())


def finite():
    ser = Series(15)
    ser.identities()
    check(ser.direct(2, 0, 0) == [125280, -1440, 1], "weight 24 gap form")
    check(ser.direct(3, 0, 0) == [-27302400, 965520, -2160, 1], "weight 36 gap form")
    check(horner_shift([-984, 1]) == [744, 1], "translation calibration")
    count = entries = 0
    digest = hashlib.sha256()
    for ell in range(16):
        for w in EXPONENTS:
            for m in range(ell + 1):
                cs = inspect(ser, ell, w, m, True)
                digest.update((str((ell, w, m, cs)) + "\n").encode("ascii"))
                count += 1
                entries += len(cs)
    check((count, entries) == (816, 4896), "exhaustive box")
    print("finite dual", count, entries, digest.hexdigest())


def mutations():
    return [
        ("4: 240", "4: 241"),
        ("6: -504", "6: 504"),
        ("8: 480", "8: 479"),
        ("10: -264", "10: -265"),
        ("14: -24", "14: -23"),
        ("d ** (weight - 1)", "d ** (weight - 2)"),
        ("d, n + 1, d", "d, n, d"),
        ("a[h] += term", "a[h] -= term"),
        ("(-1) ** j", "1 ** j"),
        ("math.comb(24, j)", "math.comb(23, j)"),
        ("range(1, min(24, n // h) + 1)", "range(1, min(24, n // h))"),
        ("range(1, i + 1)))", "range(1, i)))"),
        ("self.e4pow[3], self.inpi[1]", "self.e4pow[2], self.inpi[1]"),
        ("product(self.inpi[ell], self.ie[w]", "product(self.inpi[ell], self.ek[w]"),
        ("degree = ell - m", "degree = ell"),
        ("target[degree - s] - cross", "target[degree - s] + cross"),
        ("self.jpow[i][i - s]", "self.jpow[s][i - s]"),
        ("new[i] += 1728 * a", "new[i] += 1727 * a"),
        ("new[i + 1] += a", "new[i + 1] -= a"),
        ("new[0] += c", "new[0] -= c"),
        ("for c in reversed(cs)", "for c in cs"),
        ("self.e4pow[2 - a], self.einvpow", "self.e4pow[a], self.einvpow"),
        ("2 * r + 1 + b]", "2 * r + b]"),
        ("h = ell - m - r", "h = ell - r"),
        ("p = self.inpi[ell - r]", "p = self.inpi[ell]"),
        ("p[i] * b[h - i]", "p[h - i] * b[h - i]"),
        ("2 * r + 1 + EXPONENTS[w][1]", "2 * r + 2 + EXPONENTS[w][1]"),
        ("* 504 ** h", "* 10000 ** h"),
        ("0: (0, 0), 4:", "0: (1, 0), 4:"),
        ("8: (2, 0), 10:", "8: (1, 0), 10:"),
        ("range(16):", "range(15):"),
        ("for m in range(ell + 1):", "for m in range(ell):"),
    ]


def attack():
    source = Path(__file__).read_bytes()
    head, sep, tail = source.partition(b"def mutations():")
    check(bool(sep), "mutation delimiter")
    kills = []
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp).joinpath("candidate.py")
        for idx, (a, b) in enumerate(mutations(), 1):
            old, new = a.encode("ascii"), b.encode("ascii")
            check(head.count(old) == 1, "unique mutation site %d" % idx)
            altered = head.replace(old, new, 1) + sep + tail
            check(altered != source, "physical change")
            path.write_bytes(altered)
            check(path.read_bytes() == altered, "mutation byte receipt")
            cmd = [sys.executable, "-B", "-S"] + ["-O"] * sys.flags.optimize + [str(path), "--finite"]
            child = subprocess.run(cmd, capture_output=True, check=False)
            check(child.returncode == 1 and b"FAIL: " in child.stderr, "nonsemantic kill or survivor %d" % idx)
            kills.append("%02d:%s" % (idx, child.stderr.decode("ascii").strip()))
    print("physical kills", len(kills), "of", len(mutations()))
    print("\n".join(kills))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutate", action="store_true")
    parser.add_argument("--finite", action="store_true")
    parser.add_argument("--high-only", action="store_true")
    args = parser.parse_args()
    try:
        if not args.finite:
            probes()
        if not args.high_only:
            finite()
        if args.mutate:
            attack()
    except Mismatch as exc:
        print("FAIL: " + str(exc), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
