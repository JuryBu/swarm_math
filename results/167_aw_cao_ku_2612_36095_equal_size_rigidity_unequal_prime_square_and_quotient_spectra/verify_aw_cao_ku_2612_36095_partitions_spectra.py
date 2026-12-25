from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations as C, permutations
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
import sys


def check(ok):
    if not ok:
        raise ValueError("mismatch")


def div(a, b):
    return divmod(a, b)[0]


def bits(k):
    return bin(k).count("1")


def sign(seq):
    d = sum(a > b for a, b in C(seq, 2))
    return 1 - 2 * (d % 2)


@lru_cache(None)
def universal(n, s):
    rows = [i for i in range(n) if s & (1 << i)]
    roots = {
        4: ((1, 0), (0, 1), (-1, 0), (0, -1)),
        6: ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)),
    }
    check(tuple(map(sum, zip(*roots[n]))) == (0, 0))
    for cols in C(range(n), len(rows)):
        x = y = 0
        for t in permutations(cols):
            e = sum(a * b for a, b in zip(rows, t)) % n
            u, v = roots[n][e]
            x += sign(t) * u
            y += sign(t) * v
        if (x, y) == (0, 0):
            return False
    return True


def partitions(n):
    if not n:
        yield ()
        return
    last = 1 << (n - 1)
    for g in partitions(n - 1):
        yield g + (last,)
        for i in range(len(g)):
            yield g[:i] + (g[i] | last,) + g[i + 1:]


def fourier():
    for n, want in [(4, (4, 1)), (6, (41, 0))]:
        full = (1 << n) - 1
        check(all(universal(n, s) == universal(n, full ^ s) for s in range(1, full)))
        good = total = 0
        for g in partitions(n):
            if min(map(bits, g)) < 2:
                continue
            total += 1
            forced = [s for s in range(1, full)
                      if all(n * bits(s & b) == bits(b) * bits(s) for b in g)]
            if all(universal(n, s) for s in forced):
                good += 1
                check(n == 4 and set(g) == {5, 10})
        check((total, good) == want)


def capacity():
    for p in (3, 5, 7, 11):
        core = p - 1
        q = p + div(core, 2)
        check(2 * q == 3 * p - 1)
        cuts = sorted({F(i, d) for d in (2, p, core) for i in range(d + 1)})
        probes = set(cuts[1:-1]) | {F(a + b, 2) for a, b in zip(cuts, cuts[1:])}
        for t in probes:
            k = int(core * t)
            for d in (core, p):
                delta = int(d == core)
                lowmax = int(d * t) + delta
                highmin = p - int(d * (1 - t)) - delta
                check(lowmax <= k + 1 and highmin >= k)


def spectra():
    for p, n in ((2, 4), (2, 8), (3, 9), (3, 27)):
        q = div(n, p)
        for d in range(1, n):
            for a in range(q):
                left = [0] * n
                right = [0] * n
                for b in range(p):
                    left[((a + b * q) * d) % n] += 1
                if d % p == 0:
                    right[(a * d) % n] += p
                z = [x - y for x, y in zip(left, right)]
                check(all(z[j] == z[j % q] for j in range(n)))
    for b in (2, 3, 11):
        v = (F(b), F(1, b), F(b), F(-1, b))
        for j in range(1, 4):
            check(sum(F(v[(i + j) % 4], v[i]) for i in range(4)) == 0)
        check(v[0] * v[1] * v[2] * v[3] == -1)
    lam = [3 if j == 0 else -1 for j in range(4)]
    check([(lam[a] + lam[a + 2]) % 8 for a in range(2)] == [2, 6])


TESTS = {f.__name__: f for f in (fourier, capacity, spectra)}

OPS = [
    ("fourier", "2 * (d % 2)", "0 * (d % 2)"),
    ("fourier", "a * b for a, b in zip(rows, t)", "a + b for a, b in zip(rows, t)"),
    ("fourier", "(-1, 1), (-1, 0)", "(1, 1), (-1, 0)"),
    ("fourier", "if (x, y) == (0, 0)", "if x == 0 or y == 0"),
    ("fourier", "min(map(bits, g)) < 2", "min(map(bits, g)) < 3"),
    ("fourier", "n * bits(s & b)", "(n - 1) * bits(s & b)"),
    ("capacity", "q = p + div(core, 2)", "q = p - div(core, 2)"),
    ("capacity", "int(d * t) + delta", "int(d * t) + 2 * delta"),
    ("capacity", "p - int(d * (1 - t)) - delta", "p - int(d * (1 - t)) - 2 * delta"),
    ("spectra", "(a + b * q) * d", "(a + b) * d"),
    ("spectra", "if d % p == 0:", "if d % p != 0:"),
    ("spectra", "right[(a * d) % n] += p", "right[(a * d) % n] += q"),
    ("spectra", "F(b), F(-1, b)", "F(b), F(1, b)"),
    ("spectra", "[3 if j == 0 else -1", "[3 if j == 0 else 1"),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2:
        key = sys.argv[1]
        try:
            TESTS[key]()
        except ValueError as e:
            if str(e) != "mismatch":
                raise
            print("REJECT:" + key)
            return 19
        print("PASS:" + key)
        return 0
    for f in TESTS.values():
        f()
    raw = Path(__file__).read_bytes()
    check(raw.isascii() and 13 not in raw and raw.endswith(bytes([10])))
    check(not any(c in raw for c in [bytes([47]), bytes([92]), bytes([42, 42])]))
    check(max(map(len, raw.splitlines())) <= 115)
    code = raw.decode("ascii")
    head, data = code.split(chr(10) + "OPS = [", 1)
    with TemporaryDirectory() as td:
        for num, (key, old, new) in enumerate(OPS, 1):
            check(head.count(old) == 1 and old != new)
            dest = Path(td).joinpath("variant" + str(num) + ".py")
            dest.write_bytes((head.replace(old, new) + chr(10) + "OPS = [" + data).encode("ascii"))
            for options in ([], ["-O"]):
                args = [sys.executable, "-B", "-S"] + options + [str(dest), key]
                proc = run(args, stdout=PIPE, stderr=PIPE, timeout=60)
                target = ("REJECT:" + key + chr(10)).encode("ascii")
                if (proc.returncode, proc.stdout, proc.stderr) != (19, target, b""):
                    raise RuntimeError("variant " + str(num))
    print("AW_CAO_KU_PARTITIONS_SPECTRA_OK", len(TESTS), "suites", len(OPS), "mutants x 2 modes")
    return 0


if __name__ == "__main__":
    sys.exit(main())
