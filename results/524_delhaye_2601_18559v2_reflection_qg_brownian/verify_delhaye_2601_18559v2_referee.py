"""Blind finite checks for the escaping-colours manuscript; run with Python 3.9 or later.
Default: full audit plus physical fault campaign. --core: one mathematical audit.
The finite calculations are regressions, not proofs of weak convergence or priority.
"""
import ast
import itertools
import math
import os
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Bad(Exception):
    pass


def need(cond, label):
    if not cond:
        raise Bad(label)


def plus(a, b, scale=1):
    n = max(len(a), len(b))
    g = [0] * n
    for i, x in enumerate(a):
        g[i] += x
    for i, x in enumerate(b):
        g[i] += scale * x
    while len(g) > 1 and not g[-1]:
        g.pop()
    return tuple(g)


def times(a, b):
    g = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            g[i + j] += x * y
    return tuple(g)


@lru_cache(None)
def cheb(n):
    if n == 0:
        return (1,)
    if n == 1:
        return (0, 1)
    return plus((0,) + cheb(n - 1), cheb(n - 2), -1)  # M01


@lru_cache(None)
def by_runs(w):
    if not w:
        return (1,)
    accum = 0
    p = (1,)
    for c in w:
        accum += 1
        if c:
            p = times(p, cheb(accum))
            accum = 0
        accum += 1
    p = times(p, cheb(accum))
    need(not any(p[1::2]), "even total run parity")
    return p[::2]  # M02


@lru_cache(None)
def by_ring(w):
    if not w:
        return (1,)
    r = w[-1]
    elt = (-int(r == 0), 1)  # M03
    if len(w) == 1:
        return elt
    u, b = w[:-2], w[-2]
    p = times(by_ring(w[:-1]), elt)
    total = b + r
    p = plus(p, by_ring(u + (total,)), -1)  # M04
    if total == 0:
        p = plus(p, by_ring(u), -1)  # M05
    return p


def val(p, n):
    return sum(a * n ** j for j, a in enumerate(p))


def prime(p, n):
    return sum(j * p[j] * n ** (j - 1) for j in range(1, len(p)))  # M06


def star(w, s=0):
    return tuple(norm(-r, s) for r in reversed(w))  # M07


def norm(r, s):
    return r % s if s else r


def append(w, r, s=0):
    r = norm(r, s)
    if not w:
        return ((r,),)
    new = norm(w[-1] + r, s)  # M08
    tail = (w[:-1],) if new == 0 else ()  # M09
    return (w + (r,), w[:-1] + (new,)) + tail  # M10


@lru_cache(None)
def all_fuse(a, b, s=0):
    # Independently sum over cancellable common dual prefixes (BV Theorem 7.3).
    out = []
    for k in range(min(len(a), len(b)) + 1):
        split = len(a) - k
        if star(a[split:], s) != b[:k]:  # M11
            continue
        u, v = a[:split], b[k:]
        out.append(u + v)
        if u and v:
            out.append(u[:-1] + (norm(u[-1] + v[0], s),) + v[1:])  # M12
    return tuple(out)


def fold(w, s=0):
    d = {(): 1}
    for r in w:
        e = Counter()
        for v, mult in d.items():
            for out in append(v, r, s):
                e[out] += mult
        d = e
    return d


def times_char(a, b, s=0):
    d = Counter()
    for v, nv in a.items():
        for w, nw in b.items():
            for z in all_fuse(v, w, s):
                d[z] += nv * nw
    return d


def balanced(w):
    if not w:
        return {(): 1}
    if len(w) == 1:
        return {w: 1}
    k = len(w) // 2
    return times_char(balanced(w[:k]), balanced(w[k:]))


def merge_at(d, e, sign):
    for w, n in e.items():
        d[w] += sign * n
    return {w: n for w, n in d.items() if n}


@lru_cache(None)
def quotient(w, s):
    if not w:
        return {(): 1}
    r = w[-1]
    rr = r % s
    one = {(rr,): 1}
    if r != 0 and rr == 0:
        one[()] = 1  # M13
    if len(w) == 1:
        return one
    d = times_char(quotient(w[:-1], s), one, s)
    pre, total = w[:-2], w[-2] + r
    d = Counter(merge_at(d, quotient(pre + (total,), s), -1))
    if total == 0:
        d = merge_at(d, quotient(pre, s), -1)
    return dict(d)


def generic(w):
    prefix = 0
    seen = {0}
    for r in w:
        prefix += r
        if prefix in seen:  # M14
            return False
        seen.add(prefix)
    return True


def parts(w):
    # Choose cuts at gaps, independently of the representation ring.
    d = Counter()
    for flags in itertools.product((0, 1), repeat=len(w) - 1):
        edges = [0] + [i for i, flag in enumerate(flags, 1) if flag] + [len(w)]
        seq = tuple(sum(w[a:b]) for a, b in zip(edges, edges[1:]))
        d[seq] += 1  # M15
    return d


def label(w, n):
    p = by_runs(w)
    dim = val(p, n)
    rate = F(prime(p, n), dim)  # M16
    return rate, dim


def signature(mult, n, den):
    # map rate -> coefficient of exp(-rate*t); no evaluation at rounded t
    d = Counter()
    for w, c in mult.items():
        rate, dim = label(w, n)
        d[rate] += F(c * dim, den)  # M17
    return d


def dimensional_tests():
    need(by_runs(()) == (1,) and by_runs((0,)) == (-1, 1), "unit versus zero")
    need(by_runs((0, 0)) == (1, -3, 1), "double zero polynomial")
    need(by_runs((0, 1, 0)) == (0, 4, -4, 1), "mixed zero polynomial")
    need(star((1, -3)) == (3, -1), "reverse and conjugate")
    for i in range(8):
        c = [0] * (i + 1)
        for j in range(i // 2 + 1):
            c[i - 2*j] = (-1) ** j * math.comb(i - j, j)
        need(cheb(i) == tuple(c), "Chebyshev binomial")
    for size in range(5):
        for w in itertools.product((-2, -1, 0, 1, 2), repeat=size):
            p = by_runs(w)
            need(p == by_ring(w), "two quotient polynomials")
            need(quotient(w, 1 + sum(map(abs, w))) ==
                 {tuple(c % (1 + sum(map(abs, w))) for c in w): 1}, "large-modulus stabilization")
            if size and all(w):
                for n in (4, 7):
                    dim = n * (n - 1) ** (size - 1)  # M18
                    rate = F(1, n) + F(size - 1, n - 1)  # M19
                    need((rate, dim) == label(w, n), "all-nonzero Fourier value")
            for r in (-1, 0, 2):
                need(Counter(append(w, r)) == Counter(all_fuse(w, (r,))), "single vs full fusion")
    need(fold((1, 2)) != fold((2, 1)), "noncommuting characters")
    need(fold((1, 1, -2))[()] == 1, "odd Haar example")
    for s in (2, 3, 4, 7):
        need(quotient((s,), s) == {(0,): 1, (): 1}, "cyclic vacuum mismatch")
        need(quotient((s - 1, 1), s) == {(s - 1, 1): 1}, "zero collision cancellation test")
    for n in (1, 2, 3):
        counts = {sum(i == v for i, v in enumerate(p)) for p in itertools.permutations(range(n))}
        poly = (1,)
        for c in counts:
            poly = times(poly, (-c, 1))
        need(val(poly, n) == 0 and prime(poly, n) != 0, "small-rank derivative obstruction")


@lru_cache(None)
def nc(w):
    # Noncrossing zero-colour partitions. Choose the block of site zero;
    # its consecutive gaps and final suffix carry independent partitions.
    if not w:
        return 1
    out = 0
    for k in range(len(w)):
        for following in itertools.combinations(range(1, len(w)), k):
            block = (0,) + following
            if sum(w[i] for i in block) != 0:  # M28
                continue
            ends = block[1:] + (len(w),)
            out += math.prod(nc(w[i+1:j]) for i, j in zip(block, ends))  # M29
    return out


def moment_tests():
    counters = []
    for m in (1, 2):
        colors = tuple(r for r in range(-m, m + 1) if r)
        ll = len(colors)
        radial = {(c,): 1 for c in colors}
        powers = {(): 1}
        for k in range(1, 6):
            total, good, bad = Counter(), 0, 0
            for w in itertools.product(colors, repeat=k):
                left = fold(w)
                need(left.get((), 0) == nc(w), "independent noncrossing Haar count")
                total.update(left)
                direct = all(sum(w[a:b]) for a in range(k) for b in range(a + 1, k + 1))
                need(direct == generic(w), "two collision tests")
                if not direct:
                    bad += 1
                    continue
                good += 1
                blocks = parts(w)
                need(dict(blocks) == dict(left), "generic representations with multiplicity")
                lens = Counter()
                for v, c in blocks.items():
                    lens[len(v)] += c
                for j in range(1, k + 1):
                    need(lens[j] == math.comb(k - 1, j - 1), "binomial length distribution")
            bound = k * (k + 1) * ll ** (k - 1) // 2  # M20
            need(bound == sum(ll ** (k - 1) for a in range(k) for b in range(a + 1, k + 1)), "union bound")
            need(good + bad == ll ** k and bad <= bound, "coverage")
            # Balanced full-fusion product of two word sums vs tuple-by-tuple left append.
            half = k // 2
            lsum, rsum = Counter(), Counter()
            for w in itertools.product(colors, repeat=half):
                lsum.update(balanced(w))
            for w in itertools.product(colors, repeat=k-half):
                rsum.update(balanced(w))
            separate = times_char(lsum, rsum)
            need(total == separate, "independent moment expansions")
            powers = times_char(powers, radial)
            need(total == powers, "powers of radial sum")
            sig = signature(total, 4, ll ** k)
            # Independently evaluate coefficient and derivative by extracting the linear
            # coefficient of Q(n+h) using a binomial translation of the ring polynomial.
            alt = Counter()
            for w, mult in separate.items():
                p = by_ring(w)
                d = sum(v * 4 ** j for j, v in enumerate(p))
                g = sum(p[j] * math.comb(j, 1) * 4 ** (j - 1) for j in range(1, len(p)))
                alt[F(g, d)] += F(mult * d, ll ** k)
            need(sig == alt and sum(sig.values()) == 4 ** k, "exact exponential-sum coefficients")
            if k == 2:
                expected = {F(7, 12): 12, F(1, 4): F(4 * (ll - 1), ll),
                            F(1, 3): F(3, ll), F(0): F(1, ll)}  # M30
                need(sig == expected and total[()] == ll, "finite second moment and ordered zero pairs")
            if m == 1 and k == 4:
                anchors = ((0, 1, 7, 8), (1, 4, 11, 2), (1, 3, 27, 8),
                           (7, 12, 45, 1), (3, 4, 4, 1), (11, 12, 54, 1),
                           (1, 1, 5, 4), (13, 12, 24, 1), (5, 4, 118, 1))
                need(sig == {F(i, j): F(u, v) for i, j, u, v in anchors}, "fourth-moment fingerprint")
            if m == 2:
                need(good == (4, 12, 30, 70, 160)[k-1], "exact generic tally")
                need(total[()] == (0, 4, 6, 68, 220)[k-1], "unnormalized Haar fingerprint")
            if m == 1 and k > 2:
                counters.append((k, total[()], len(sig)))
            if k == 1:
                need(bad == 0 and total[()] == 0, "single Haar coefficient")
    return counters


def limit_tests():
    for n in (4, 5, 9, 21):
        for q in (F(0), F(1, 5), F(7, 9), F(1)):
            # q=exp(-t/[n(n-1)]). q=0 is an optional boundary value.
            a = n * q ** (n - 1)  # M21
            b = (n - 1) * q ** n  # M22
            z = 1 + b  # M23
            p = a * F(1, z)  # M24
            gap = (1-q)**2 * sum((i + 1) * q ** i for i in range(n-1))  # M25
            need(z - a == gap and 0 <= p <= 1 and 1 <= z <= n, "positive law and support")
            need((gap == 0) == (q == 1), "strict away from time zero")
            need((q == 1 and (p, z) == (1, n)) or q != 1, "time-zero counit")
            for k in range(1, 10):
                from_blocks = sum(math.comb(k-1, j-1) * a * b ** (j-1) for j in range(1, k+1))
                need(from_blocks == p * z ** k, "generic law vs probability moments")
            # y=e^(-c); a finite window has q^(n-1)=y/n. Do not approximate the logarithm.
            y = n * q ** (n - 1)
            window_b = F(n - 1, n) * y * q  # M26
            need(window_b == b and y == a, "profile-window identities")
    for y in (F(1, 17), F(1), F(17, 3)):
        v = y * F(1, 1+y)  # M27
        need(v * (1 + F(1, y)) == 1, "reciprocal logistic algebra")


def core():
    dimensional_tests()
    limit_tests()
    return moment_tests()


FAULTS = [
    ("-1)", "1)"),
    ("p[::2]", "p[1::2]"),
    ("-int(", "int("),
    ("-1)", "-2)"),
    ("-1)", "1)"),
    ("j * p[j]", "(j + 1) * p[j]"),
    ("norm(-r", "norm(r"),
    ("w[-1] + r", "w[-1] - r"),
    ("new == 0", "new != 0"),
    ("w + (r,)", "(r,) + w"),
    ("!= b[:k]", "== b[:k]"),
    ("u[-1] + v[0]", "u[-1] - v[0]"),
    ("one[()] = 1", "one[()] = 2"),
    ("prefix in seen", "prefix not in seen"),
    ("+= 1", "+= 2"),
    ("prime(p, n), dim", "prime(p, n) + 1, dim"),
    ("c * dim", "c + dim"),
    ("(size - 1)", "size"),
    ("F(size - 1,", "F(size,"),
    ("(k + 1)", "(k + 2)"),
    ("(n - 1)", "n"),
    ("q ** n", "q ** (n+1)"),
    ("1 + b", "2 + b"),
    ("a * F(1, z)", "a * F(1, z+1)"),
    ("i + 1", "i + 2"),
    ("y * q", "y * q*q"),
    ("1+y", "2+y"),
    ("!= 0", "== 0"),
    ("i+1:j", "i+1:j-1"),
    ("F(3, ll)", "F(2, ll)"),
]


def source_checks(raw):
    need(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "source bytes")
    rows = raw.splitlines()
    need(max(map(len, rows)) <= 115 and not rows[0].startswith(b"#!"), "source layout")
    tree = ast.parse(raw)
    for node in ast.walk(tree):
        need(type(node).__name__ not in ("Div", "Assert"), "source syntax")
        if isinstance(node, ast.Constant):
            need(not isinstance(node.value, float), "source number")


def run_child(path, optimized):
    flags = ["-B", "-S"] + (["-O"] if optimized else [])
    return subprocess.run([sys.executable] + flags + [path, "--core"], capture_output=True, check=False)


def campaign():
    with open(__file__, "rb") as f:
        raw = f.read()
    source_checks(raw)
    original = raw.decode("ascii").splitlines(keepends=True)
    modes = [run_child(__file__, o) for o in (False, True)]
    need(all(r.returncode == 0 and r.stderr == b"" for r in modes), "baseline subprocess")
    need(modes[0].stdout == modes[1].stdout and modes[0].stdout.startswith(b"CORE "), "baseline stdout")
    rejections = []
    with tempfile.TemporaryDirectory(prefix="blind-dh-") as d:
        for i, (old, new) in enumerate(FAULTS, 1):
            tag = "# M%02d" % i
            locs = [j for j, row in enumerate(original) if row.rstrip().endswith(tag)]
            need(len(locs) == 1, "fault location")
            j = locs[0]
            need(original[j].count(old) == 1 and new != old, "fault definition %d" % i)
            changed = original[:]
            changed[j] = changed[j].replace(old, new)
            need(sum(a != b for a, b in zip(changed, original)) == 1, "single-line mutant")
            path = os.path.join(d, "mutation_%02d.py" % i)
            with open(path, "wb") as f:
                f.write("".join(changed).encode("ascii"))
            checks = [run_child(path, o) for o in (False, True)]
            for r in checks:
                need(r.returncode == 23 and not r.stderr and r.stdout.startswith(b"REJECT "), "mutant %d" % i)
            need(checks[0].stdout == checks[1].stdout, "mutant diagnostic equality")
            rejections.append("%02d:%s" % (i, checks[0].stdout.decode("ascii").strip()[7:]))
    print(modes[0].stdout.decode("ascii").strip())
    print("30 physical one-line edits; 60 semantic rejections; normal and optimized stderr empty")
    print("; ".join(rejections))


def main():
    try:
        if sys.argv[1:] == ["--core"]:
            values = core()
            print("CORE PASS: m=1 higher (degree, unnormalized Haar count, distinct rates):", values)
        elif not sys.argv[1:]:
            campaign()
        else:
            raise Bad("arguments")
        return 0
    except Bad as error:
        print("REJECT", str(error))
        return 23


if __name__ == "__main__":
    sys.exit(main())
