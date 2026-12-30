"""Finite exact checks for a sparse-height subshift. No network or third-party modules."""
import argparse
import itertools
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def equal(actual, expected, name):
    if actual != expected:
        raise Mismatch(name)


def allowed(d):
    d = abs(d)
    if d == 0:
        return True
    j = 1
    start = 4
    while start <= d:
        if d <= start + j:
            return True
        j += 1
        start *= 4
    return False


def mul(x, y):
    out = list(x)
    for letter, exponent in y:
        if out and out[-1][0] == letter:
            exponent += out.pop()[1]
        if exponent:
            out.append((letter, exponent))
    return tuple(out)


def inv(x):
    return tuple((letter, -amount) for letter, amount in reversed(x))


def ht(x):
    return sum(amount for letter, amount in x if letter == "a")


def legal(points):
    return all(allowed(ht(x) - ht(y)) for x, y in itertools.combinations(points, 2))


def move(g, points):
    return frozenset(mul(g, x) for x in points)


def glue(radius):
    j = max(1, 4 * radius)
    return 4 ** j + 2 * radius


def heights(n):
    return {d: math.comb(2 * n, n + d) for d in range(-n, n + 1)}


def step(table):
    new = {}
    for d, v in table.items():
        for increment, weight in ((-1, 1), (0, 2), (1, 1)):
            z = d + increment
            new[z] = new.get(z, 0) + weight * v
    return new


def sparse_bound(n):
    level = 0
    while 4 ** (level + 1) <= n:
        level += 1
    return 1 + level * (level + 3)


def powerset(xs):
    for n in range(len(xs) + 1):
        for sub in itertools.combinations(xs, n):
            yield frozenset(sub)


def checks():
    accepted = {0}
    for j in range(1, 7):
        for t in range(4 ** j, 4 ** j + j + 1):
            accepted.update((t, -t))
    equal({d for d in range(-4200, 4201) if allowed(d)}, accepted, "D-range")
    e = ()
    a, b = (("a", 1),), (("b", 1),)
    gens = (a, inv(a), b, inv(b))
    equal(inv(mul(a, b)), (("b", -1), ("a", -1)), "inverse")
    equal(mul(a, a), (("a", 2),), "power")
    equal(mul(a, inv(a)), (), "cancellation")
    equal(mul(b, a), (("b", 1), ("a", 1)), "left-order")
    equal(move(a, [b]), frozenset(((("a", 1), ("b", 1)),)), "left-action")
    equal([ht(w) for w in gens], [1, -1, 0, 0], "step-heights")
    table = {e: 1}
    walk_states = 0
    for n in range(7):
        by_height = {}
        good = 0
        for w, v in table.items():
            k = ht(w)
            equal(mul(w, inv(w)), e, "inverse-product")
            equal(move(w, [e]), frozenset((w,)), "singleton")
            equal(legal([e, w]), k in accepted, "two-site")
            by_height[k] = by_height.get(k, 0) + v
            if legal([e, w]):
                good += v
        equal(by_height, heights(n), "free-walk-projection")
        equal(good, sum(v for k, v in heights(n).items() if k in accepted), "clopen-return")
        walk_states += len(table)
        nxt = {}
        for w, v in table.items():
            for s in gens:
                u = mul(w, s)
                nxt[u] = nxt.get(u, 0) + v
        table = nxt
    # Distinct zero-height sites give a direct check that the action does not factor through height.
    equal(legal([e, b]), True, "equal-level")
    equal(move(b, [e]) == frozenset((e,)), False, "vertical-fidelity")
    radius = 2
    win = (e, b, a, inv(a), (("a", 2),), (("a", -2),), mul(a, b), mul(b, a))
    legal_sets = [s for s in powerset(win) if legal(s)]
    expected_sets = [s for s in powerset(win)
                     if all(abs(ht(x) - ht(y)) in (0, 4) for x in s for y in s)]
    equal(legal_sets, expected_sets, "internal-patterns")
    m = glue(radius)
    equal(m, 65540, "center")
    g = (("a", m),)
    translated = move(g, win)
    equal(len(translated.intersection(win)), 0, "windows-separated")
    glued = 0
    for x in legal_sets:
        for y in legal_sets:
            z = move(g, x) | y
            equal(legal(z), True, "cross-differences")
            equal(z.intersection(win), y, "target-zeros")
            equal(move(inv(g), z).intersection(win), x, "source-zeros")
            glued += 1
    for radius in range(10):
        m = glue(radius)
        equal(all(allowed(d) for d in range(m - 2 * radius, m + 2 * radius + 1)), True, "thickness")
    for n in range(1, 4210):
        size = 1 + 2 * sum(1 for k in accepted if 0 < k <= n)
        equal(size <= sparse_bound(n), True, "sparse-upper")
        if n in [4 ** j + j for j in range(1, 7)]:
            equal(size, sparse_bound(n), "block-end")
    line = {0: 1}
    for n in range(129):
        exact = heights(n)
        equal(exact, line, "independent-convolution")
        total = 4 ** n
        equal(sum(exact.values()), total, "total")
        equal(max(exact.values()), exact[0], "central")
        equal((n + 1) * exact[0] ** 2 <= total ** 2, True, "central-atom-bound")
        mass = sum(v for k, v in exact.items() if allowed(k))
        equal((n + 1) * mass ** 2 <= sparse_bound(n) ** 2 * total ** 2, True, "return-upper")
        line = step(line)
    return walk_states, glued


# Each triplet changes one line in a real temporary source file (not a monkey patch).
CHANGES = [
    ("d = abs(d)", "d = d", "signed distances"),
    ("if d == 0:", "if d == 1:", "zero level"),
    ("j = 1", "j = 2", "block length"),
    ("start = 4", "start = 3", "first block"),
    ("while start <= d:", "while start < d:", "left endpoint"),
    ("if d <= start + j:", "if d < start + j:", "right endpoint"),
    ("j += 1", "j += 2", "block growth"),
    ("start *= 4", "start *= 5", "block base"),
    ("out = list(x)", "out = []", "remove prefix"),
    ("for letter, exponent in y:", "for letter, exponent in reversed(y):", "reverse suffix"),
    ("if out and out[-1][0] == letter:", "if out and out[-1][0] != letter:", "syllable match"),
    ("exponent += out.pop()[1]", "exponent -= out.pop()[1]", "cancel sign"),
    ("if exponent:", "if exponent >= 0:", "keep zero syllable"),
    ("return tuple(out)", "return tuple(reversed(out))", "swap word"),
    ("return tuple((letter, -amount) for letter, amount in reversed(x))",
     "return tuple((letter, amount) for letter, amount in reversed(x))", "inverse sign"),
    ('return sum(amount for letter, amount in x if letter == "a")',
     'return sum(amount for letter, amount in x if letter == "b")', "different height"),
    ("return all(allowed(ht(x) - ht(y)) for x, y in itertools.combinations(points, 2))",
     "return all(allowed(ht(x) + ht(y)) for x, y in itertools.combinations(points, 2))", "pair sum"),
    ("return frozenset(mul(g, x) for x in points)", "return frozenset(mul(x, g) for x in points)", "right shift"),
    ("j = max(1, 4 * radius)", "j = max(1, 3 * radius)", "short block"),
    ("return 4 ** j + 2 * radius", "return 4 ** j + radius", "off center"),
    ("return {d: math.comb(2 * n, n + d) for d in range(-n, n + 1)}",
     "return {d: math.comb(2 * n, n + d) for d in range(-n, n)}", "endpoint atom"),
    ("for increment, weight in ((-1, 1), (0, 2), (1, 1)):",
     "for increment, weight in ((-1, 1), (0, 1), (1, 1)):", "middle weight"),
    ("z = d + increment", "z = 2 * d + increment", "walk increments"),
    ("new[z] = new.get(z, 0) + weight * v", "new[z] = new.get(z, 0) + v", "drop multiplicity"),
    ("while 4 ** (level + 1) <= n:", "while 4 ** (level + 1) < n:", "block threshold"),
    ("return 1 + level * (level + 3)", "return 1 + level * (level + 2)", "missing spacings"),
    ("z = move(g, x) | y", "z = move(g, x) & y", "intersection instead of union"),
]


def mutate():
    source = Path(__file__).read_bytes().decode("ascii")
    implementation, delim, suffix = source.partition("# Each triplet")
    if not delim:
        raise RuntimeError("missing separator")
    flags = []
    if sys.flags.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    if sys.flags.optimize:
        flags.append("-" + "O" * sys.flags.optimize)
    env = dict(os.environ)
    env["VERIFY_FLAGS"] = ",".join(str(v) for v in (sys.flags.dont_write_bytecode, sys.flags.no_site,
                                                     sys.flags.optimize))
    with tempfile.TemporaryDirectory(prefix="hmo-shift-mut-") as tmp:
        for i, (old, new, label) in enumerate(CHANGES):
            rows = implementation.splitlines(keepends=True)
            where = [j for j, line in enumerate(rows) if line.strip() == old]
            if len(where) != 1:
                raise RuntimeError("bad mutation selector: " + label)
            j = where[0]
            rows[j] = rows[j].replace(old, new)
            mutant = Path(tmp, "case_%02d.py" % i)
            mutant.write_bytes(("".join(rows) + delim + suffix).encode("ascii"))
            run = subprocess.run([sys.executable] + flags + [str(mutant), "--child"],
                                 capture_output=True, env=env, timeout=30)
            if run.returncode != 23 or not run.stdout.startswith(b"REJECT ") or run.stderr:
                raise RuntimeError("mutation survived or died outside an explicit check: " + label)
    print("physical one-line mutants killed by explicit mathematical checks: %d/%d" % (len(CHANGES), len(CHANGES)))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutate", action="store_true")
    parser.add_argument("--child", action="store_true")
    args = parser.parse_args()
    if args.child:
        flags = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if os.environ.get("VERIFY_FLAGS") != ",".join(str(v) for v in flags):
            raise RuntimeError("flag inheritance mismatch")
    try:
        walks, glued = checks()
    except Mismatch as exc:
        if args.child:
            print("REJECT " + str(exc))
            return 23
        raise
    print("free-group walk states across times 0..6: %d; legal paired patterns: %d" % (walks, glued))
    print("exact height convolution times 0..128; sparse bound through 4209; full limit is analytic")
    if args.mutate:
        mutate()
    return 0


if __name__ == "__main__":
    sys.exit(main())
