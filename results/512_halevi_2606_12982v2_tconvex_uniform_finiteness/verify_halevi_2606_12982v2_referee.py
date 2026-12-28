"""Finite order oracles. No finite ordered field simulates elementarity, QE or external definability."""
import ast
import bisect
import itertools
import os
import subprocess
import sys
import tempfile


for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Disagreement(Exception):
    pass


def check(test, reason):
    if not test:
        raise Disagreement(reason)


def small(v):
    return v <= (0, 0)


def large(v):
    return v[0] <= 0


def product(v, w):
    return (v[0] + w[0], v[1] + w[1])


def positive_sum(v, w):
    return max(v, w)


def box_norm(u):
    return max(map(abs, u))


def envelope(s, points, f):
    box = [abs(f(*u)) for u in points if box_norm(u) <= s]
    return s + max(box)


def polynomial(x, y):
    return 2 * x - 5 * y + 3


def test_extensions():
    # Exponents, ordered by growth: t^i b^j with 1 << b << t^q for old q>0.
    powers = list(itertools.product(range(-2, 3), repeat=2))
    for v in powers:
        i, j = v
        check(small(v) == (i < 0 or i == 0 and j <= 0), "convex hull boundary")
        check(large(v) == (i < 0 or i == 0), "upper prolongation boundary")
        if not j:
            check(small(v) == large(v), "old trace")
        for w in powers:
            a, b = w
            check(product(v, w) == (i + a, j + b), "leading power of product")
            check(positive_sum(v, w) == sorted((v, w))[-1], "positive sum without cancellation")
            for pred in (small, large):
                if pred(v) and pred(w):
                    check(pred(product(v, w)) and pred(positive_sum(v, w)), "subring tests")
                if pred(w) and v <= w:
                    check(pred(v), "initial segment")
        for pred in (small, large):
            check(pred(v) or pred((-i, -j)), "valuation alternative")
    check(not small((0, 1)) and large((0, 1)), "boundary realizer")
    points = list(itertools.product(range(-4, 5), repeat=2))
    check([box_norm(u) for u in points] == [max(abs(x), abs(y)) for x, y in points], "box norm")
    for s in range(5):
        check(envelope(s, points, polynomial) == 8 * s + 3, "cube extrema")
        check(envelope(s, points, lambda x, y: -7) == 7 + s, "strict even on constant functions")
        check(envelope(s, points, lambda x, y: -1 - x * x - y * y) == s + 1 + 2 * s * s, "corners")


def table_bit(table, x):
    return (table >> x) & 1


def signed_bit(x, k, sign):
    return ((x >> k) & 1) ^ sign


def test_boolean():
    # Old left/right atom vectors; a truth change requires a switching coordinate.
    cases = 0
    for table in range(256):
        for left in range(8):
            for right in range(8):
                old = (table_bit(table, left), table_bit(table, right))
                ref = tuple(int(format(table, "08b")[-1 - j]) for j in (left, right))
                check(old == ref, "truth table restrictions")
                if old[0] == old[1]:
                    continue
                switches = [k for k in range(3) if ((left ^ right) >> k) & 1]
                check(bool(switches), "cut must be an atom boundary")
                for k in switches:
                    sign = old[0] ^ ((left >> k) & 1)
                    check((signed_bit(left, k, sign), signed_bit(right, k, sign)) == old, "atom orientation")
                    # Under transferred local equivalence the result follows the chosen literal,
                    # not arbitrary post-split evaluations of the rest of the Boolean expression.
                    twins = (signed_bit(0, k, sign), signed_bit(1 << k, k, sign))
                    check(twins == (sign, 1 - sign), "simultaneous split")
                cases += 1
    # Old lanes 00 and 11 satisfy that AND equals their first coordinate. New 01 need not.
    check(table_bit(8, 1) != signed_bit(1, 0, 0), "transfer is indispensable")
    return cases


def signatures(cuts, x):
    return tuple(x <= c for c in cuts)


def equiv(a, b):
    return a == b


def down(domain, parts, x):
    return frozenset(z for z in domain if z <= x or equiv(parts[z], parts[x]))


def in_trace(first, second):
    return first < second


def boundaries(word):
    return sum(a != b for a, b in zip(word, word[1:]))


def runs(word):
    return sum(b and (i == 0 or not word[i - 1]) for i, b in enumerate(word))


def single_case(pa, pb, width):
    n = len(pa)
    domain = range(width * n + 1)
    first = [signatures(pa, x) for x in domain]
    second = [signatures(pb, x) for x in domain]
    ups = []
    for cuts, parts in ((pa, first), (pb, second)):
        ends = list(cuts) + [domain[-1]]
        groups = [bisect.bisect_left(cuts, x) for x in domain]
        check(len(set(parts)) == n + 1, "number of classes")
        ref = [frozenset(range(ends[g] + 1)) for g in groups]
        got = [down(domain, parts, x) for x in domain]
        check(got == ref, "downward closures including endpoints")
        for x in domain:
            check(sum(parts[x]) == n - groups[x], "cut membership signature")
        ups.append(got)
    s = [in_trace(a, b) for a, b in zip(*ups)]
    refword = [max(a) < max(b) for a, b in zip(*ups)]
    check(s == refword, "proper inclusion")
    sample = []
    for j, (a, b) in enumerate(zip(pa, pb)):
        p = j * width
        q = p + width
        w = min(a, b) + 1
        check(p < w < q, "interior split witness")
        check(s[p] != s[w], "each split produces a flip")
        check((q in ups[0][w]) == (a < b), "which class swallows the witness")
        check((q in ups[1][w]) == (b < a), "other class remains adjacent")
        sample.extend([s[p], s[w]])
    sample.append(s[-1])
    check(not s[-1], "last classes both reach the top")
    check(boundaries(sample) >= n, "sample flips")
    check(boundaries(sample) <= 2 * runs(s), "component bound")
    return n == 2 * runs(s) and n != 0


def test_partitions():
    count = 0
    sharp = 0
    for width, maxn in ((2, 7), (3, 3), (4, 2)):
        options = list(itertools.permutations(range(width), 2))
        for n in range(maxn + 1):
            for picks in itertools.product(options, repeat=n):
                pa = tuple(j * width + a for j, (a, b) in enumerate(picks))
                pb = tuple(j * width + b for j, (a, b) in enumerate(picks))
                sharp += single_case(pa, pb, width)
                count += 1
    check(sharp > 0, "factor two is attainable on finite orders")
    return count, sharp


def delim(word):
    edges = []
    for j, b in enumerate(word):
        if b and (j == 0 or not word[j - 1]):
            edges.append((j, 0))
        if b and (j + 1 == len(word) or not word[j + 1]):
            edges.append((j + 1, 1))
    return edges


def recover(edges, x):
    ls = [c for c, flag in edges if flag == 0]
    rs = [c for c, flag in edges if flag == 1]
    return any(a <= x < b for a, b in zip(ls, rs))


def test_codes():
    tested = 0
    for m in range(9):
        for word in itertools.product(range(2), repeat=m):
            dx = delim(word)
            check(tuple(int(recover(dx, x)) for x in range(m)) == word, "component delimiters")
            oracle = len([g for bit, g in itertools.groupby(word) if bit])
            check(runs(word) == oracle, "convex components")
            check(len(dx) == 2 * oracle, "two delimiters per nonempty component")
            alt = sum(word[i] != word[i - 1] for i in range(1, m))
            check(boundaries(word) == alt, "changes on a sample")
            tested += 1
    # All 256 collections of subsets of a three-point line, quotient by identical extension.
    all_words = list(itertools.product(range(2), repeat=3))
    for code in range(256):
        originals = [w for j, w in enumerate(all_words) if (1 << j) & code]
        pooled = {c for w in originals for c, _ in delim(w)}
        atoms = {tuple(x < c for c in pooled) for x in range(3)}
        check(len(set(originals)) <= 1 << len(atoms), "Boolean algebra size from actual atoms")
        check(len(atoms) <= len(pooled) + 1, "nested cuts")
        check(len(originals) <= 1 << (1 << len(pooled)), "coarse cut-code bound")
    # Multiple old representatives and extra new names are not multiple quotient elements.
    for mult in (1, 2, 5):
        reps = [(k, copy) for k in range(4) for copy in range(mult)]
        for x in range(5):
            for y in range(5):
                same = all((x <= k) == (y <= k) for k, copy in reps)
                check(same == (x == y), "imaginary codes versus representatives")
    return tested


def quotient(u):
    return u[:-1]


def value_of(q):
    # Zero is represented by a marker above every negative level, not by a finite negative value.
    return next((i - len(q) for i, a in enumerate(q) if a), 0)


def in_ball(v, d, closed):
    return v >= d if closed else v > d


def reversed_log(v):
    return tuple(-a for a in v)


def test_spine():
    # Exact finite window of the ordered direct sum: quotient discards the final (unit) tail.
    size = 7
    space = list(itertools.product((0, 1), repeat=size))
    sampled = list(range(-size + 1, 0, 2))
    codes = []
    for delta in sampled:
        for plus in (False, True):
            support = frozenset(j for j, v in enumerate(space) if in_ball(value_of(v), delta, plus))
            forbidden = size + delta + (not plus)
            expected = frozenset(j for j, v in enumerate(space) if not any(v[:forbidden]))
            check(support == expected, "open versus closed subgroup")
            codes.append((support, plus, delta))
    codes.sort(key=lambda a: len(a[0]))
    for a, b in zip(codes, codes[1:]):
        check(a[0] < b[0], "distinct subgroup cylinders")
    for j in range(0, len(codes), 2):
        lo, hi = codes[j:j + 2]
        check(lo[2] == hi[2] and not lo[1] and hi[1], "twins are consecutive")
    check(runs([c[1] for c in codes]) == len(sampled), "plus groups isolated")
    vecs = list(itertools.product(range(-1, 2), repeat=3))
    for a in vecs:
        for tail in range(-2, 3):
            q = quotient(a + (tail,))
            check(q == a, "unit kernel")
            check(value_of(q) == next((j for j in (-3, -2, -1) if a[j]), 0), "leading non-unit level")
        for b in vecs:
            add = tuple(x + y for x, y in zip(a, b))
            ra, rb = reversed_log(a), reversed_log(b)
            check((a < b) == (ra > rb), "order reversal")
            check(reversed_log(add) == tuple(x + y for x, y in zip(ra, rb)), "additive anti-order map")
    # Adding a unit changes only the discarded tail; cancellation never disturbs an earlier leading term.
    for a in vecs:
        if a == (0, 0, 0):
            continue
        for t in range(-3, 4):
            for e in range(-3, 4):
                check(value_of(quotient(a + (t,))) == value_of(quotient(a + (t + e,))), "log representative")
    return len(codes)


def suite():
    test_extensions()
    b = test_boolean()
    p, sharp = test_partitions()
    w = test_codes()
    s = test_spine()
    return "OK boolean=%d partitions=%d sharp=%d words=%d spine_codes=%d" % (b, p, sharp, w, s)


# Exact mathematical code lines are located by stripped equality, never by occurrence in these strings.
def changes():
    return [
        ("return v <= (0, 0)", "return v < (0, 0)"),
        ("return v[0] <= 0", "return v[0] < 0"),
        ("return (v[0] + w[0], v[1] + w[1])", "return (v[0] - w[0], v[1] + w[1])"),
        ("return max(v, w)", "return min(v, w)"),
        ("return max(map(abs, u))", "return min(map(abs, u))"),
        ("return s + max(box)", "return max(box)"),
        ("return s + max(box)", "return s + min(box)"),
        ("return 2 * x - 5 * y + 3", "return 2 * x - 4 * y + 3"),
        ("return (table >> x) & 1", "return (table >> (x + 1)) & 1"),
        ("return ((x >> k) & 1) ^ sign", "return (x >> k) & 1"),
        ("return tuple(x <= c for c in cuts)", "return tuple(x < c for c in cuts)"),
        ("return a == b", "return a != b"),
        ("return first < second", "return first <= second"),
        ("return first < second", "return second < first"),
        ("return sum(a != b for a, b in zip(word, word[1:]))",
         "return sum(a == b for a, b in zip(word, word[1:]))"),
        ("return sum(b and (i == 0 or not word[i - 1]) for i, b in enumerate(word))", "return sum(word)"),
        ("w = min(a, b) + 1", "w = min(a, b)"),
        ("w = min(a, b) + 1", "w = max(a, b) + 1"),
        ("edges.append((j, 0))", "edges.append((j + 1, 0))"),
        ("edges.append((j + 1, 1))", "edges.append((j, 1))"),
        ("return any(a <= x < b for a, b in zip(ls, rs))", "return any(a <= x <= b for a, b in zip(ls, rs))"),
        ("return u[:-1]", "return u[1:]"),
        ("return v >= d if closed else v > d", "return v > d if closed else v >= d"),
        ("return tuple(-a for a in v)", "return tuple(a for a in v)"),
    ] + [
        ("return frozenset(z for z in domain if z <= x or equiv(parts[z], parts[x]))",
         "return frozenset(z for z in domain if z <= x and equiv(parts[z], parts[x]))"),
        ("box = [abs(f(*u)) for u in points if box_norm(u) <= s]",
         "box = [f(*u) for u in points if box_norm(u) <= s]"),
        ("return next((i - len(q) for i, a in enumerate(q) if a), 0)",
         "return next((i - len(q) for i, a in enumerate(q) if a), -1)"),
        ("rs = [c for c, flag in edges if flag == 1]", "rs = [c for c, flag in edges if flag == 0]"),
    ]


def launch(path, opt):
    args = [sys.executable, "-B", "-S"] + opt + [path, "suite"]
    return subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)


def physical():
    with open(__file__, "rb") as f:
        raw = f.read()
    source = raw.decode("ascii")
    lines = source.splitlines()
    check(b"\r" not in raw and raw.endswith(b"\n"), "LF source")
    check(not source.startswith("#!") and max(map(len, lines)) <= 115, "source dimensions")
    tree = ast.parse(source)
    for node in ast.walk(tree):
        check(not isinstance(node, (ast.Assert, ast.Div)), "exact grammar")
        check(not isinstance(node, ast.Constant) or not isinstance(node.value, float), "no real approximations")
    opts = ([], ["-O"])
    controls = [launch(os.path.abspath(__file__), opt) for opt in opts]
    check(all(r.returncode == 0 and not r.stderr for r in controls), "controls")
    check(controls[0].stdout == controls[1].stdout and controls[0].stdout.startswith(b"OK "), "control bytes")
    with tempfile.TemporaryDirectory(prefix="cut-referee-") as tmp:
        path = os.path.join(tmp, "physical.py")
        for before, after in changes():
            at = [j for j, line in enumerate(lines) if line.strip() == before]
            check(len(at) == 1 and before != after, "unique physical mutation")
            tape = list(lines)
            j = at[0]
            tape[j] = tape[j].replace(before, after)
            mutated = "\n".join(tape) + "\n"
            ast.parse(mutated)
            with open(path, "wb") as f:
                f.write(mutated.encode("ascii"))
            hits = [launch(path, opt) for opt in opts]
            rejects = [r.returncode == 3 and r.stdout.startswith(b"COUNTEREXAMPLE ") and not r.stderr
                       for r in hits]
            check(all(rejects), "surviving or non-mathematical mutation: " + before)
            check(hits[0].stdout == hits[1].stdout, "mode-dependent rejection")
    print(controls[0].stdout.decode("ascii").strip())
    total = len(changes())
    print("physical single-line mutants: %d/%d killed in each of two isolated modes" % (total, total))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["suite"]:
            print(suite())
        elif not sys.argv[1:]:
            physical()
        else:
            raise SystemExit("usage: python verify.py [suite]")
    except Disagreement as err:
        print("COUNTEREXAMPLE " + str(err))
        sys.exit(3)
