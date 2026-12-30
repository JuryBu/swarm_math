"""Offline finite cross-checks; these tests do not decide infinite elementary equivalence."""
import hashlib
import itertools
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(ok, tag):
    if not ok:
        raise ValueError(tag)


def rot(x, n):
    return ((x << 1) & ((1 << n) - 1)) | (x >> (n - 1))


def atoms(x, n):
    return frozenset(j for j in range(n) if x & (1 << j))


def suc(x, n):
    return frozenset((i + 1) % n for i in x)


def ring_checks():
    pairs = 0
    for n in range(1, 8):
        top = (1 << n) - 1
        sets = [atoms(x, n) for x in range(top + 1)]
        universe = sets[-1]
        witnesses = 0
        singleton_pairs = set()
        for x, a in enumerate(sets):
            check(sets[rot(x, n)] == suc(a, n), "direction")
            check(sets[top ^ x] == universe - a, "complement")
            is_atom = x != 0 and (x & (x - 1)) == 0
            check(is_atom == (len(a) == 1), "singleton")
            witnesses += rot(x, n) == (top ^ x)
            for y, b in enumerate(sets):
                check(sets[x & y] == a & b and sets[x | y] == a | b, "boolean")
                check(((x & y) == x) == (a <= b), "inclusion")
                if is_atom and rot(x, n) == y:
                    singleton_pairs.add((next(iter(a)), next(iter(b))))
                pairs += 1
        check(singleton_pairs == {(i, (i + 1) % n) for i in range(n)}, "atom edge")
        check(witnesses == (2 if n % 2 == 0 else 0), "alternation")
    return pairs


def mult(a, b):
    rows = []
    for mask in a:
        row = 0
        for k, val in enumerate(b):
            if mask & (1 << k):
                row |= val
        rows.append(row)
    return tuple(rows)


def walk_reach(a, length, start):
    states = {start}
    for _ in range(length):
        states = {j for i in states for j in range(len(a)) if (a[i] >> j) & 1}
    return sum(1 << j for j in states)


def semigroups():
    total = 0
    steps = 0
    for d in range(1, 4):
        eye = tuple(1 << i for i in range(d))
        for a in itertools.product(range(1 << d), repeat=d):
            seq = []
            seen = {}
            m = eye
            while m not in seen:
                seen[m] = len(seq)
                seq.append(m)
                m = mult(m, a)
            base = seen[m]
            period = len(seq) - base
            for t in range(len(seq) + 2 * period + 1):
                expected = seq[t] if t < len(seq) else seq[base + (t - base) % period]
                actual = tuple(walk_reach(a, t, j) for j in range(d))
                check(expected == actual, "arithmetic progression of powers")
                steps += 1
            total += 1
    return total, steps


def circular_colourings():
    cases = 0
    for rows in itertools.product(range(4), repeat=2):
        power = (1, 2)
        for n in range(1, 8):
            power = mult(power, rows)
            diag = any((power[i] >> i) & 1 for i in range(2))
            # A two-colouring is exactly one quantified subset of a directed cycle.
            good = False
            for mask in range(1 << n):
                colours = tuple((mask >> j) & 1 for j in range(n))
                ok = all(rows[colours[j]] & (1 << colours[(j + 1) % n]) for j in range(n))
                good = good or ok
            check(good == diag, "closed-walk colouring")
            cases += 1
    return cases


def witness_splits(x, y, chosen, r):
    small = 1 << (r - 1)
    if x == y or chosen < small:
        return chosen
    if x - chosen < small:
        return y - (x - chosen)
    return small


def indist(a, b, q):
    return a == b or min(a, b) >= (1 << q)


def game():
    cases = 0
    for r in range(1, 6):
        # Include sizes just below, at and strictly above each threshold.
        bound = 2 + (1 << r)
        for a, b in itertools.product(range(bound + 1), repeat=2):
            if not indist(a, b, r):
                continue
            for j in range(a + 1):
                k = witness_splits(a, b, j, r)
                ok = 0 <= k <= b and indist(j, k, r - 1) and indist(a - j, b - k, r - 1)
                check(ok, "counting strategy")
                cases += 1
    return cases


def run():
    print("finite subset pairs:", ring_checks())
    total, steps = semigroups()
    print("unary Boolean matrices:", total, "power comparisons:", steps)
    print("two-colour cyclic sentence comparisons:", circular_colourings())
    print("one-move coloured-cell split checks:", game())


MUTATIONS = [
    ("((x << 1) &", "((x >> 1) &"),
    ("| (x >> (n - 1))", "| (x >> n)"),
    ("(i + 1) % n for i in x", "(i - 1) % n for i in x"),
    ("sets[top ^ x] ==", "sets[x] =="),
    ("is_atom = x != 0 and", "is_atom = x == 0 or"),
    ("witnesses += rot(x, n) ==", "witnesses += rot(x, n) !="),
    ("sets[x & y] == a & b", "sets[x | y] == a & b"),
    ("sets[x | y] == a | b", "sets[x ^ y] == a | b"),
    ("((x & y) == x)", "((x & y) == y)"),
    ("if is_atom and rot(x, n) == y:", "if is_atom and x == y:"),
    ("if mask & (1 << k):", "if not mask & (1 << k):"),
    ("row |= val", "row ^= val"),
    ("m = mult(m, a)", "m = mult(m, m)"),
    ("eye = tuple(1 << i", "eye = tuple(0 << i"),
    ("seq[base + (t - base) % period]", "seq[base + (t - base + 1) % period]"),
    ("states = {start}", "states = {0}"),
    ("if (a[i] >> j) & 1}", "if (a[j] >> i) & 1}"),
    ("if x == y or chosen < small:", "if x == y or chosen > small:"),
    ("return y - (x - chosen)", "return y - (x - chosen) - 1"),
    ("diag = any((power[i] >> i)", "diag = any((power[i] >> (1 - i))"),
    ("colours[(j + 1) % n]", "colours[j]"),
    ("good = good or ok", "good = good and ok"),
    ("    return small", "    return small - 1"),
    ("min(a, b) >= (1 << q)", "min(a, b) >= q"),
]


def child_args():
    args = [sys.executable]
    if sys.flags.dont_write_bytecode:
        args.append("-B")
    if sys.flags.no_site:
        args.append("-S")
    if sys.flags.optimize:
        args.append("-" + "O" * sys.flags.optimize)
    return args


def mutate():
    source = Path(__file__).read_bytes()
    head, tail = source.decode("ascii").split("\nMUTATIONS =", 1)
    expected = (sys.flags.optimize, sys.flags.no_site, sys.flags.dont_write_bytecode)
    env = dict(os.environ, CHECK_MODE=":".join(map(str, map(int, expected))))
    with tempfile.TemporaryDirectory(prefix="shift-abs-tests-") as where:
        tmp = Path(where, "model.py")
        def start(data):
            tmp.write_bytes(data)
            return subprocess.run(child_args() + [str(tmp)], env=env, capture_output=True, timeout=60)
        baseline = start(source)
        check(baseline.returncode == 0 and not baseline.stderr, "baseline child")
        for i, (old, new) in enumerate(MUTATIONS):
            check(head.count(old) == 1, "ambiguous mutation " + str(i))
            data = head.replace(old, new) + "\nMUTATIONS =" + tail
            out = start(data.encode("ascii"))
            check(out.returncode != 0 and b"ValueError:" in out.stderr, "survivor or invalid mutant " + str(i))
            check(b"ValueError: child mode" not in out.stderr, "flags")
        print("physical mathematical mutants killed:", len(MUTATIONS))
        print("pristine child stdout sha256:", hashlib.sha256(baseline.stdout).hexdigest())


if __name__ == "__main__":
    actual = (sys.flags.optimize, sys.flags.no_site, sys.flags.dont_write_bytecode)
    if "CHECK_MODE" in os.environ:
        check(os.environ["CHECK_MODE"] == ":".join(map(str, map(int, actual))), "child mode")
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    elif not sys.argv[1:]:
        run()
    else:
        raise SystemExit("Usage: verify_shift_absorption.py [--mutate]")
