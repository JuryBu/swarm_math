"""Finite checks for equivariant corner cocycles; no finite calculation proves the infinite selection lemma."""
import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile


class Failure(Exception):
    pass


def check(value, message):
    if not value:
        raise Failure(message)


def cap(m):
    return (1 << m) - 1


def opposite(x, m):
    return x ^ cap(m)


def rep(x, m):
    return min(x, opposite(x, m))


def bit(x, i):
    return (x >> i) & 1


def change(x, i, j):
    return bit(x, i) ^ bit(x, j)


def cup(x, m):
    a = 1
    for i in range(m - 1):
        a *= change(x, i, i + 1)
    return a


def parity(a):
    return bin(a).count("1") % 2


def flip(x, i):
    return x ^ (1 << i)


def delete(x, i):
    return (x & ((1 << i) - 1)) | ((x >> (i + 1)) << i)


def boundary(i, m, chosen, reps):
    s = 0
    for x in reps:
        if rep(delete(x, i), m - 1) == chosen:
            s |= 1 << x
    return s


def eliminate(columns):
    pivots = {}
    for y in columns:
        while y:
            p = y.bit_length() - 1
            if p in pivots:
                y ^= pivots[p]
            else:
                pivots[p] = y
                break
    return len(pivots)


def word(x, m):
    return tuple((x // (2 ** j)) % 2 for j in range(m))


def opposite_word(t):
    return tuple(1 - a for a in t)


def transition_test(m):
    for x in range(1 << m):
        t = word(x, m)
        z = opposite(x, m)
        check(word(z, m) == opposite_word(t), "deck map")
        check(opposite(z, m) == x and z != x, "free involution")
        check(rep(x, m) == min(x, z), "representative")
        check(cup(x, m) == int(all(a != b for a, b in zip(t, t[1:]))), "alternation")
        for i in range(m):
            check(word(flip(x, i), m) == t[:i] + (1 - t[i],) + t[i + 1:], "single flip")
            check(word(delete(x, i), m - 1) == t[:i] + t[i + 1:], "omission")
            for j in range(i + 1, m):
                check(change(x, i, j) == (t[i] + t[j]) % 2, "torsor labels")
                check(change(z, i, j) == change(x, i, j), "deck invariance")
                for h in range(j + 1, m):
                    check(change(x, i, j) ^ change(x, j, h) == change(x, i, h), "cocycle")


def top_test(m):
    reps = sorted({rep(x, m) for x in range(1 << m)})
    dim = 1 << (m - 1)
    check(reps == list(range(dim)), "size of quotient")
    cols = []
    for i in range(m):
        for p in range(1 << (m - 2)):
            y = boundary(i, m, p, reps)
            support = [x for x in reps if (y >> x) & 1]
            check(len(support) == 2, "boundary fiber size")
            x, z = support
            check(rep(flip(x, i), m) == z and rep(flip(z, i), m) == x, "omitted edge")
            check(parity(y) == 0, "boundary trace")
            cols.append(y)
    aw = sum(cup(x, m) << x for x in reps)
    check(sum(cup(x, m) for x in range(1 << m)) == 2, "lift has two alternating words")
    expected_word = sum(2 ** j for j in range(1, m, 2))
    check(aw == 1 << rep(expected_word, m), "alternating orbit indicator")
    check(parity(aw) == 1, "orbit trace")
    check(eliminate(cols) == dim - 1, "codimension one")
    check(eliminate(cols + [aw]) == dim, "cup survives")
    return len(cols), dim


def choose(sizes, bad):
    picked = [None] * len(sizes)
    for i in reversed(range(len(sizes))):
        left = [range(t) for t in sizes[:i]]
        right = [[v] for v in picked[i + 1:]]
        exceptional = set()
        for y in itertools.product(*(left + right)):
            exceptional.update(bad(i, y))
        good = [a for a in range(sizes[i]) if a not in exceptional]
        if not good:
            return None
        picked[i] = good[0]
    return tuple(picked)


def selector_test():
    sizes = (3, 7, 31, 113)
    for shift in range(5):
        def bad(i, y):
            return {(sum((j + 1) * (a + 1) for j, a in enumerate(y)) + shift) % sizes[i]}

        out = choose(sizes, bad)
        check(out is not None, "selection exists in test")
        for i, a in enumerate(out):
            for left in itertools.product(*(range(t) for t in sizes[:i])):
                check(a not in bad(i, left + out[i + 1:]), "uniform on remaining coordinates")
    check(choose((1, 1), lambda i, y: {0}) is None, "saturated finite-size control")


def baseline():
    seen = []
    for m in range(2, 10):
        transition_test(m)
        seen.append(top_test(m))
    check(seen == [(m * 2 ** (m - 2), 2 ** (m - 1)) for m in range(2, 10)], "face enumeration")
    selector_test()
    print("orbit-cube checks: degrees 1..8; boundary ranks: 1,3,7,15,31,63,127,255")
    print("infinite-cardinal selection: proved in text; finite tests only")


MUT = (
    ("(1 << m) - 1", "(1 << m) - 2"),
    ("return x ^ cap(m)", "return x & cap(m)"),
    ("min(x, opposite(x, m))", "max(x, opposite(x, m))"),
    ("(x >> i) & 1", "(x << i) & 1"),
    ("bit(x, i) ^ bit(x, j)", "bit(x, i) & bit(x, j)"),
    ("    a = 1", "    a = 0"),
    ("for i in range(m - 1):", "for i in range(m - 2):"),
    ("a *= change(x, i, i + 1)", "a *= change(x, i, i)"),
    ('bin(a).count("1") % 2', 'bin(a).count("1") % 3'),
    ("x ^ (1 << i)", "x | (1 << i)"),
    ("((x >> (i + 1)) << i)", "((x >> i) << i)"),
    ("rep(delete(x, i), m - 1)", "rep(delete(x, i), m)"),
    ("== chosen:", "!= chosen:"),
    ("s |= 1 << x", "s |= 1 << (x + 1)"),
    ("return len(pivots)", "return len(pivots) + 1"),
    ("for p in range(1 << (m - 2)):", "for p in range((1 << (m - 2)) - 1):"),
    ("dim = 1 << (m - 1)", "dim = 1 << m"),
    ("aw = sum(cup(x, m) << x", "aw = sum((1 - cup(x, m)) << x"),
    ("cols.append(y)", "cols.append(y ^ 1)"),
    ("exceptional.update(bad(i, y))", "exceptional.intersection_update(bad(i, y))"),
    ("[range(t) for t in sizes[:i]]", "[range(1) for t in sizes[:i]]"),
    ("if a not in exceptional]", "if a in exceptional]"),
    ("picked[i] = good[0]", "picked[i] = 0"),
    ("return tuple(picked)", "return tuple(reversed(picked))"),
)


def mutate():
    src = Path(__file__).read_bytes().decode("ascii")
    text, tail = src.split("\nMUT = (", 1)
    opts = ["-B", "-S"] + ["-O"] * sys.flags.optimize
    mode = str((sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize))
    with tempfile.TemporaryDirectory() as d:
        f = Path(d, "candidate.py")
        for a, b in MUT:
            check(text.count(a) == 1, "mutation anchors must be unique: " + a)
            changed = text.replace(a, b) + "\nMUT = (" + tail
            check(sum(x != y for x, y in zip(src.splitlines(), changed.splitlines())) == 1, "physical line")
            f.write_bytes(changed.encode("ascii"))
            env = dict(os.environ, CHECK_PARENT_FLAGS=mode)
            run = subprocess.run([sys.executable, *opts, str(f)], env=env, capture_output=True, timeout=25)
            check(run.returncode == 12 and run.stdout == b"" and run.stderr.startswith(b"rejected: "), a)
    print("mathematical one-line mutants rejected: %s/%s" % (len(MUT), len(MUT)))


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    expected = os.environ.get("CHECK_PARENT_FLAGS")
    if expected and str((sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)) != expected:
        return 18
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        elif not sys.argv[1:]:
            baseline()
        else:
            return 2
    except Failure as exc:
        print("rejected: " + str(exc), file=sys.stderr)
        return 12
    return 0


if __name__ == "__main__":
    sys.exit(main())
