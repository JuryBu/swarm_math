"""Exact finite tests for the two-partition argument, not a proof of quantifier elimination."""
import itertools
import pathlib
import subprocess
import sys
import tempfile
from bisect import bisect_left
from fractions import Fraction

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(condition):
    if not condition:
        raise ValueError("invariant")


def layout(word):
    first = []
    second = []
    for j, sign in enumerate(word):
        middle = 8 * j + 4
        first.append(middle - sign)
        second.append(middle + sign)
    return tuple(first), tuple(second)


def upper(cuts, x, stop):
    index = bisect_left(cuts, x)
    return cuts[index] if index < len(cuts) else stop


def count_runs(bits):
    return sum(x and not y for x, y in zip(bits, (False,) + bits))


def changes(bits):
    return sum(a != b for a, b in zip(bits, bits[1:]))


def compare(word):
    n = len(word)
    first, second = layout(word)
    stop = 8 * n + 2
    domain = tuple(range(stop + 1))
    flags = tuple(upper(first, x, stop) < upper(second, x, stop) for x in domain)
    sample = []
    split = 0
    for j, sign in enumerate(word):
        core = 8 * j
        gap = core + 4
        sample.append(core)
        check(flags[core] == (sign == 1))
        check(bisect_left(first, core) == j)
        check(bisect_left(second, core) == j)
        if sign:
            split += 1
            sample.append(gap)
            check(flags[gap] != flags[core])
            check(bisect_left(first, gap) == j + (sign > 0))
            check(bisect_left(second, gap) == j + (sign < 0))
    sample.append(8 * n)
    sampled = tuple(flags[x] for x in sample)
    runs = count_runs(flags)
    transitions = changes(sampled)
    check(split <= transitions <= 2 * runs)
    check(sample == sorted(set(sample)))
    check(len(sample) == n + split + 1)
    check(not flags[-1])
    return (sum(flags), runs, transitions, split)


def relational(word):
    # Independent oracle: first/second cut ranks obtained from signed pairs,
    # without the endpoint test, bisection or run counter of the algorithm.
    n = len(word)
    domain = range(8 * n + 3)
    cutpairs = [(8 * j + (3 if s > 0 else 5 if s < 0 else 4),
                 8 * j + (5 if s > 0 else 3 if s < 0 else 4)) for j, s in enumerate(word)]
    # Form the classes by membership signatures, then the actual initial-segment masks.
    initials = []
    for side in (0, 1):
        classes = {}
        labels = []
        for x in domain:
            key = tuple(x <= pair[side] for pair in cutpairs)
            labels.append(key)
            classes[key] = classes.get(key, 0) | (1 << x)
        initials.append([((1 << (x + 1)) - 1) | classes[key] for x, key in zip(domain, labels)])
    positives = set()
    for x in domain:
        left, right = (side[x] for side in initials)
        if left != right and (left & right) == left:
            positives.add(x)
    sample = [x for x in domain if x % 8 == 0 or (x % 8 == 4 and word[x // 8] != 0)]
    runs = len({x for x in positives if x - 1 not in positives})
    edges = len([i for i in range(len(sample) - 1)
                 if (sample[i] in positives) != (sample[i + 1] in positives)])
    return len(positives), runs, edges, len([s for s in word if s != 0])


def rational_probes():
    # Exact endpoint convention on a continuum grid; includes the two cut points themselves.
    checked = 0
    for cuts in [(), (3,), (5,), (3, 13), (5, 11, 20)]:
        for numerator in range(-3, 91):
            x = Fraction(numerator, 4)
            expected = min([c for c in cuts if c >= x] + [24])
            check(upper(cuts, x, 24) == expected)
            checked += 1
    return checked


def suite():
    total = 0
    aggregate = [0, 0, 0, 0]
    for n in range(7):
        size = 0
        for w in itertools.product((-1, 0, 1), repeat=n):
            actual = compare(w)
            check(actual == relational(w))
            size += 1
            for j, x in enumerate(actual):
                aggregate[j] += x
        check(size == 3 ** n)
        total += size
    check(total == 1093)
    check(rational_probes() == 470)
    check(count_runs(()) == 0)
    check(count_runs((True, True, False, True)) == 2)
    check(changes((True, False, False, True)) == 2)
    return total, aggregate


def variants():
    return [
        ("middle = 8 * j + 4", "middle = 8 * j + 5"),
        ("first.append(middle - sign)", "first.append(middle + sign)"),
        ("second.append(middle + sign)", "second.append(middle - sign)"),
        ("return tuple(first), tuple(second)", "return tuple(second), tuple(first)"),
        ("index = bisect_left(cuts, x)", "index = bisect_left(cuts, x + 1)"),
        ("else stop", "else stop - 1"),
        ("sum(x and not y", "sum(x and y"),
        ("zip(bits, (False,) + bits)", "zip(bits, (True,) + bits)"),
        ("sum(a != b", "sum(a == b"),
        ("for a, b in zip(bits, bits[1:])", "for a, b in zip(bits, bits[2:])"),
        ("< upper(second, x, stop)", "<= upper(second, x, stop)"),
        ("core = 8 * j", "core = 8 * j + 6"),
        ("gap = core + 4", "gap = core + 2"),
        ("sample.append(core)", "sample.append(core + 7)"),
        ("(sign == 1)", "(sign == -1)"),
        ("if sign:", "if sign > 0:"),
        ("split += 1", "split += 2"),
        ("sample.append(gap)", "sample.append(core)"),
        ("(sign > 0))", "(sign >= 2))"),
        ("(sign < 0))", "(sign <= -2))"),
        ("sample.append(8 * n)", "sample.append(0)"),
        ("tuple(flags[x] for x in sample)", "tuple(not flags[x] for x in sample[:-1])"),
        ("runs = count_runs(flags)", "runs = count_runs(flags[7:])"),
        ("transitions = changes(sampled)", "transitions = changes(sampled[1:])"),
        ("split <= transitions", "split < transitions"),
        ("2 * runs)", "1 * runs)"),
        ("n + split + 1)", "n + split)"),
        ("check(not flags[-1])", "check(flags[-1])"),
        ("return (sum(flags), runs", "return (sum(flags[1:]), runs"),
        ("if c >= x] + [24]", "if c > x] + [24]"),
        ("range(-3, 91):", "range(-3, 90):"),
        ("for n in range(7):", "for n in range(6):"),
        ("size += 1", "size += 2"),
    ]


def mutations():
    original = pathlib.Path(__file__).read_bytes()
    head, tail = original.split(b"\ndef variants():", 1)
    joined = b"\ndef variants():" + tail
    flags = ["-B", "-S"] + ["-O"] * sys.flags.optimize
    hashes = set()
    with tempfile.TemporaryDirectory() as td:
        for i, (old, new) in enumerate(variants()):
            a, b = old.encode("ascii"), new.encode("ascii")
            check(head.count(a) == 1)
            altered = head.replace(a, b) + joined
            check(altered.count(b"\n") == original.count(b"\n"))
            check(sum(x != y for x, y in zip(altered.splitlines(), original.splitlines())) == 1)
            check(altered not in hashes)
            hashes.add(altered)
            path = pathlib.Path(td, "changed_%02d.py" % i)
            path.write_bytes(altered)
            run = subprocess.run([sys.executable] + flags + [str(path), "--child"], capture_output=True)
            if (run.returncode, run.stdout, run.stderr) != (1, b"FAIL\n", b""):
                raise ValueError("live mutation %d" % i)
    return len(hashes)


def main():
    if sys.argv[1:] == ["--child"]:
        suite()
        return
    check(sys.argv[1:] == [])
    n, values = suite()
    k = mutations()
    print("PASS: %d orientation words; 470 rational probes." % n)
    print("Positive sample points / runs / sampled changes / split boundaries:", *values)
    print("Physical one-line mutants rejected:", k)


if __name__ == "__main__":
    try:
        main()
    except Exception:
        print("FAIL")
        sys.exit(1)
