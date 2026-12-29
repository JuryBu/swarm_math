"""Exact finite audits of the algebra, records, and dilation products in the proof."""
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", errors="strict", newline="\n")


class Inconsistent(Exception):
    pass


def check(ok, name):
    if not ok:
        raise Inconsistent(name)


def facmoment(j, z):
    return math.factorial(j) * F(z, 1 - z) ** j  # !01


def geom_raw(n, z):
    # Stirling numbers of the second kind, then factorial moments.
    a = [1]
    for _ in range(n):
        a = [0] + [i * a[i] + a[i - 1] for i in range(1, len(a))] + [a[-1]]  # !02
    return sum(a[j] * facmoment(j, z) for j in range(len(a)))


def geom_tests():
    for z in (F(1, 2), F(2, 3), F(9, 10), F(49, 50)):
        raw = [geom_raw(n, z) for n in range(5)]
        u = F(z, 1 - z)  # !03
        s2 = F(z, (1 - z) ** 2)  # !04
        check(raw[1] == u and raw[2] - u * u == s2, "geometric mean/variance")
        m4 = sum(math.comb(4, i) * (-u) ** (4 - i) * raw[i] for i in range(5))  # !05
        kurt = 9 + F((1 - z) ** 2, z)  # !06
        check(m4 == kurt * s2 ** 2, "geometric centered fourth")
        four = 1 + 2 + kurt  # !07
        check(four == 12 + F((1 - z) ** 2, z) and four <= 13, "rank-one Frobenius budget")


def gram_tests():
    for t in itertools.product(range(3), repeat=4):
        if not sum(t):
            continue
        a = sum(t)
        b = sum(i * w for i, w in enumerate(t))  # !08
        c = sum(i * i * w for i, w in enumerate(t))  # !09
        det = a * c - b * b  # !10
        wedge = sum(t[i] * t[j] * (j - i) ** 2 for i in range(4) for j in range(i))  # !11
        check(wedge == det, "pairwise determinant")
        mu, sig = F(7, 4), F(5, 3)
        us = [F(i - mu, sig) for i in range(4)]  # !12
        b1 = sum(w * v for w, v in zip(t, us))
        c1 = sum(w * v * v for w, v in zip(t, us))
        check((a * c1 - b1 * b1) * sig ** 2 == det, "whitened speed")
    rows = ((1, -2), (3, 4), (2, -1))
    def outer(vec):
        x, y = vec
        return (x * x, x * y, x * y, y * y)  # !13
    mat = [outer(v) for v in rows]
    sq = 0
    for signs in itertools.product((-1, 1), repeat=len(rows)):
        coord = [sum(s * v[k] for s, v in zip(signs, mat)) for k in range(4)]  # !14
        sq += sum(t * t for t in coord)
    expected = sum((x * x + y * y) ** 2 for x, y in rows)  # !15
    check(sq == (2 ** len(rows)) * expected, "independent rank one mean square")
    for n in range(2, 12):
        # Test the spectral lower bound using rational eigenvalues and a rotated first axis.
        e, cos2 = F(1, n), F(9, 25)
        lo, hi = 1 - e, 1 + e  # !16
        num = lo * hi
        den = lo * cos2 + hi * (1 - cos2)
        check(num == 1 - e ** 2 and num >= (1 - 2 * e) ** 2 * den ** 2, "spectral ratio")
        q = F(1, 4 * n)
        b = F(n - 1, n)
        check((1 + b) ** 2 == (1 - b * b) * F(1 + b, 1 - b), "cutoff identity")
        check((1 - q) ** n >= 1 - n * q == F(3, 4), "no spike bound")


def record_tests():
    for m in range(2, 6):
        sr = 0
        for order in itertools.permutations(range(m)):
            records = [i for i in range(m) if i == 0 or order[i] < min(order[:i])]  # !17
            sr += len(records)
            # Take integer exponents and vary the test points as in the proof.
            base = 4 * m + 1
            last = None
            for k in records:
                d = base ** (1 + order[k])  # !18
                point = 2 * d  # !19
                check(point == 2 * base ** (order[k] + 1), "test point exponent")
                check(last is None or last > point, "test point order")
                last = point
                for i in range(k):
                    before = -base ** (1 + order[i]) + (1 + 2 * (k - i)) * d  # !20
                    exact = -base ** (1 + order[i]) - point * i + d + point * k
                    check(before == exact and before < 0, "earlier record domination")
                for j in range(1, 4):
                    after = (1 - 2 * j) * d  # !21
                    check(after == d + point * k - point * (k + j) and after <= -j, "tail cap")
            tot = 0
            for signs in itertools.product((-1, 1), repeat=len(records)):
                tot += sum(a != b for a, b in zip(signs, signs[1:]))  # !22
            check(tot == (len(records) - 1) * 2 ** (len(records) - 1), "fair signs")
        harmonic = sum(F(1, i) for i in range(1, m + 1))  # !23
        check(sr == math.factorial(m) * harmonic, "record frequency")


def dilution_tests():
    q = F(2, 7)
    p = 1 - q
    for n in range(1, 12):
        counted = sum(k * p ** k * q for k in range(n + 1))  # !24
        full = F(p, q)  # !25
        rem = p ** (n + 1) * (n + 1 + full)  # !26
        check(counted + rem == full, "geometric truncation")
    for j in range(2, 9):
        q = F(1, j * j)
        tail4 = q * j ** 4  # !27
        check(tail4 == F(1, q), "fourth moment price")


def dilation_tests():
    # Two symmetric toy laws of variance one: Rademacher and 0,+/-2 of nonzero mass 1/4.
    for r in (2, 3):
        for k in range(13):
            basea = F(0 if k % 2 else 1)
            baseb = F(0) if k % 2 else (F(2 ** k, 4) if k else F(1))  # !28
            levels = tuple(range(2, 7))
            mass = F(0)
            pa, pb = F(0), F(0)
            for bits in itertools.product((0, 1), repeat=len(levels)):
                indices = [j for j, bit in zip(levels, bits) if bit]
                d = r ** len(indices)  # !29
                w = F(1, r ** (2 * sum(indices)))  # !30
                a, b = (baseb, basea) if len(indices) % 2 else (basea, baseb)  # !31
                at = w * d ** k  # !32
                pa += at * a
                pb += at * b
                mass += at
            pos = math.prod(1 + F(r) ** (k - 2 * j) for j in levels)  # !33
            neg = math.prod(1 - F(r) ** (k - 2 * j) for j in levels)  # !34
            check(mass == pos, "absolute product")
            check(pa - pb == (basea - baseb) * neg and pa == pb, "moment matching")
        # A missing factor must be detected. Its coefficient in the base difference is nonzero.
        for h in range(2, 7):
            k = 2 * h
            rest = math.prod(1 - F(r) ** (k - 2 * j) for j in range(2, 7) if j != h)
            check((1 - F(2 ** k, 4)) * rest != 0, "missing zero factor")
        for t in (0, 2, 3):
            budget = F(F(r) ** (t - 4), 1 - F(r) ** -2)  # !35
            direct = sum(F(r) ** (t - 2 * j) for j in range(2, 8))
            check(budget * (1 - F(r) ** -12) == direct, "Euler product budget")


def audit():
    geom_tests()
    gram_tests()
    record_tests()
    dilution_tests()
    dilation_tests()


# Each entry changes one operation in a tagged, executable mathematical source line.
EDITS = (
    ("** j", "** (j + 1)"),
    ("i * a[i]", "(i + 1) * a[i]"),
    ("1 - z", "1 + z"),
    ("** 2", "** 3"),
    ("(-u)", "(u)"),
    ("9 +", "8 +"),
    ("1 + 2", "1 + 3"),
    ("i * w", "(i + 1) * w"),
    ("i * i", "i + i"),
    ("- b * b", "+ b * b"),
    ("(j - i)", "(j + i)"),
    ("i - mu, sig", "i - mu, 2 * sig"),
    ("x * x,", "x * y,"),
    ("s * v[k]", "v[k]"),
    ("x * x + y * y", "x * x - y * y"),
    ("1 + e", "1 + 2 * e"),
    ("< min", "> max"),
    ("1 + order[k]", "2 + order[k]"),
    ("2 * d", "3 * d"),
    ("k - i", "k + i"),
    ("1 - 2", "1 - 3"),
    ("a != b", "a == b or a == -b"),
    ("m + 1", "m"),
    ("p ** k", "p ** (k + 1)"),
    ("F(p, q)", "F(q, p)"),
    ("n + 1 + full", "n + full"),
    ("j ** 4", "j ** 3"),
    ("2 ** k, 4", "2 ** k, 3"),
    ("len(indices)", "2 * len(indices)"),
    ("2 * sum(indices)", "3 * sum(indices)"),
    ("len(indices) % 2", "len(indices) % 3"),
    ("w * d ** k", "w * d ** (k + 1)"),
    ("k - 2 * j", "k - 3 * j"),
    ("1 - F(r)", "1 + F(r)"),
    ("t - 4", "t - 3"),
)


def mode():
    return (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)


def mutation():
    src = Path(__file__).read_bytes().decode("ascii").splitlines(True)
    flags = (["-B"] if mode()[0] else []) + (["-S"] if mode()[1] else []) + ["-O"] * mode()[2]
    wanted = ",".join(str(int(x)) for x in mode())
    with tempfile.TemporaryDirectory() as td:
        f = Path(td).joinpath("case.py")
        def child(lines):
            f.write_bytes("".join(lines).encode("ascii"))
            return subprocess.run([sys.executable] + flags + [str(f), "--child", wanted], capture_output=True)
        control = child(src)
        good = control.returncode == 0 and control.stdout == b"control ok\n"
        check(good and not control.stderr, "baseline child")
        for i, (old, new) in enumerate(EDITS, 1):
            tag = "# !%02d" % i
            matches = [n for n, line in enumerate(src) if line.rstrip().endswith(tag)]
            check(len(matches) == 1 and src[matches[0]].count(old) == 1, "mutation site %d" % i)
            n = matches[0]
            lines = list(src)
            lines[n] = src[n].replace(old, new)
            p = child(lines)
            check(p.returncode == 7 and p.stdout.startswith(b"math failure: ") and not p.stderr, "survivor %d" % i)
    print("physical mathematical mutants killed: %d/%d" % (len(EDITS), len(EDITS)))


def main():
    if sys.version_info < (3, 9):
        raise SystemExit("requires Python 3.9+")
    if sys.argv[1:2] == ["--child"]:
        if tuple(map(int, sys.argv[2].split(","))) != mode():
            raise SystemExit(9)
        try:
            audit()
        except Inconsistent as err:
            print("math failure: " + str(err))
            raise SystemExit(7)
        print("control ok")
    elif sys.argv[1:] == ["--mutate"]:
        mutation()
    elif not sys.argv[1:]:
        audit()
        print("PASS: geometric Gram bound; record crossings; sparse multiplicity; parity dilation products.")
    else:
        raise SystemExit("usage: verify_kac_nonuniversal.py [--mutate]")


if __name__ == "__main__":
    main()
