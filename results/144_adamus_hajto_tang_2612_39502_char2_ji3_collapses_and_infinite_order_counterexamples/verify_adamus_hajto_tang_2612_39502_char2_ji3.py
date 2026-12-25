import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def need(truth, tag):
    if not truth:
        print("FAIL " + tag)
        raise SystemExit(41)


def exponent_sum(a, b):
    return tuple(x + y for x, y in zip(a, b))


ZERO = (0, 0, 0)
X, Y, Z = (frozenset({v}) for v in ((1, 0, 0), (0, 1, 0), (0, 0, 1)))
ONE = frozenset({ZERO})
UNIT = (X, Y, Z)


def times(a, b):
    c = set()
    for v in a:
        for w in b:
            c.symmetric_difference_update([exponent_sum(v, w)])
    return frozenset(c)


def square(a):
    return frozenset(tuple(2 * x for x in v) for v in a)


def sub(a, f):
    res = frozenset()
    for v in a:
        t = ONE
        for x, k in zip(f, v):
            while k:
                if k % 2:
                    t = times(x, t)
                x = square(x)
                k >>= 1
        res ^= t
    return res


def comp(f, g):
    return tuple(sub(a, g) for a in f)


def iterate(f, n):
    g = UNIT
    for _ in range(n):
        g = comp(f, g)
    return g


def diff(a, j):
    return frozenset(tuple(x - (i == j) for i, x in enumerate(v)) for v in a if v[j] % 2)


def isidjac(f):
    return all(diff(f[i], j) == (ONE if i == j else frozenset()) for i in range(3) for j in range(3))


def order8():
    return X ^ ONE, Y ^ square(X), Z ^ times(square(X), square(Y))


def shear_pair():
    u = X ^ square(Y)
    return u, Y ^ square(u), Z


def degree(a):
    return max(sum(v) for v in a)


def test(group):
    if group == "ring":
        need(times(X ^ Y, X ^ Y) == frozenset({(2, 0, 0), (0, 2, 0)}), group)
        need(square(X ^ Z) == frozenset({(2, 0, 0), (0, 0, 2)}), group)
        h = times(X, Y)
        need(diff(h, 0) == Y and diff(h, 1) == X and diff(square(X), 0) == frozenset(), group)
        need(sub(h, (X ^ ONE, Z, Y)) == times(X, Z) ^ Z, group)
    elif group == "order":
        g = order8()
        need(isidjac(g) and iterate(g, 4) == (X, Y, Z ^ ONE) and iterate(g, 8) == UNIT, group)
        bad = (X ^ ONE, Y ^ X, Z ^ times(X, Y))
        need(not isidjac(bad) and iterate(bad, 4) == (X, Y, Z ^ ONE) and iterate(bad, 8) == UNIT, group)
        for first in (X, X ^ ONE):
            f = (first, Y ^ square(X), Z ^ square(Y))
            need(isidjac(f) and iterate(f, 4) == UNIT and iterate(f, 2) != UNIT, group)
    elif group == "growth":
        f = shear_pair()
        a = (X, Y, Z ^ square(X))
        need(comp(a, a) == UNIT and isidjac(f), group)
        conj = comp(a, comp(f, a))
        need(sub(a[2], conj) == a[2] and conj[2] != Z, group)
        for k in range(1, 6):
            g = iterate(f, k)
            need((degree(g[0]), degree(g[1])) == (1 << (2 * k - 1), 1 << (2 * k)), group)
    else:
        raise ValueError(group)


MUTANTS = [
    ("ring", "x + y for x, y", "max(x, y) for x, y"),
    ("ring", "c.symmetric_difference_update", "c.update"),
    ("ring", "2 * x for x in v", "3 * x for x in v"),
    ("ring", "if v[j] % 2", "if v[j] > 0"),
    ("ring", "t = times(x, t)", "t = times(square(x), t)"),
    ("order", "Y ^ square(X), Z ^ times", "Y ^ X, Z ^ times"),
    ("order", "Z ^ times(square(X), square(Y))", "Z ^ square(Y)"),
    ("order", "for _ in range(n):", "for _ in range(n - 1):"),
    ("growth", "u = X ^ square(Y)", "u = X ^ Y"),
    ("growth", "Y ^ square(u)", "Y ^ square(X)"),
    ("growth", "max(sum(v) for v in a)", "min(sum(v) for v in a)"),
]

def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) > 1:
        test(sys.argv[1])
        return
    source = Path(__file__).read_bytes()
    need(all(x < 128 for x in source) and 13 not in source, "ascii-lf")
    need(all(len(line) <= 115 for line in source.splitlines()), "width")
    need(not any(bytes([x]) in source for x in (47, 92)), "slash")
    need(bytes([42, 42]) not in source, "power")
    for group in sorted({m[0] for m in MUTANTS} | set()):
        test(group)
    header, sep, tail = source.decode("ascii").partition("MUTANTS =")
    with TemporaryDirectory() as tmp:
        for idx, (group, old, new) in enumerate(MUTANTS, 1):
            need(header.count(old) == 1, "mutation-anchor-" + str(idx))
            file = Path(tmp).joinpath("mutant_" + str(idx) + ".py")
            file.write_bytes((header.replace(old, new) + sep + tail).encode("ascii"))
            runs = []
            for flags in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + flags + [str(file), group]
                out = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=120)
                runs.append((out.returncode, out.stdout, out.stderr))
            want = (41, ("FAIL " + group + chr(10)).encode("ascii"), b"")
            need(runs == [want, want], "mutation-result-" + str(idx))
            print("KILL", idx, group, 41)
    print("ADAMUS_HAJTO_TANG_39502_VERIFIED", len(MUTANTS))


if __name__ == "__main__":
    main()
