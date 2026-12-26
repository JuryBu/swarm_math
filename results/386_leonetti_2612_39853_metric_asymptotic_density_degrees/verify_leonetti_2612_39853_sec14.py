"""Exact finite regression witnesses for joint asymptotic degrees (Python 3.9+)."""

import ast
import itertools
import os
from fractions import Fraction as Q
from pathlib import Path
import subprocess
import sys
import tempfile


class Failure(Exception):
    pass


def need(test, label):
    if not test:
        raise Failure(label)


def sums_ok(lo, hi, den, compact):
    r = den - sum(lo)  # m01
    u = tuple(b - a for a, b in zip(lo, hi))  # m02
    if min(u) < 0:  # m19
        return False
    if r < 0 or max(u) > r:  # m03
        return False
    return not compact or all(sum(u) - v >= r for v in u)  # m04


def mixed_systems_only(lo, hi, den):
    # Checks only the two displayed mixed inequalities without requiring lo <= hi.
    low_ok = all(lo[i] + sum(hi) - hi[i] >= den for i in range(len(lo)))
    high_ok = all(hi[i] + sum(lo) - lo[i] <= den for i in range(len(lo)))
    return low_ok and high_ok


def lattice(n, d):
    if n == 1:
        yield (d,)
    else:
        for i in range(d + 1):
            for tail in lattice(n - 1, d - i):
                yield (i,) + tail


def pinned(lo, hi, den, i, t):
    p = list(lo)
    p[i] = t  # m05
    room = den - sum(p)
    for j in range(len(p)):
        if j != i:
            take = min(room, hi[j] - p[j])  # m06
            p[j] += take
            room -= take
    return tuple(p)


def in_box(p, lo, hi):
    return all(a <= v <= b for a, v, b in zip(lo, p, hi))


def oracle(law, lo, hi):
    pts = [p for p in law if in_box(p, lo, hi)]
    if not pts:
        return False
    cols = list(zip(*pts))
    return tuple(map(min, cols)) == lo and tuple(map(max, cols)) == hi


def finite_boxes():
    nboxes = 0
    nwits = 0
    nopen = 0
    for m, den in [(2, 5), (3, 4), (4, 2)]:
        closed_law = list(lattice(m, den))
        open_law = [p[:-1] for p in lattice(m + 1, den)]
        intervals = [(a, b) for a in range(den + 1) for b in range(a, den + 1)]
        for box in itertools.product(intervals, repeat=m):
            lo, hi = map(tuple, zip(*box))
            for compact, law in [(True, closed_law), (False, open_law)]:
                ok = sums_ok(lo, hi, den, compact)
                need(ok == oracle(law, lo, hi), "simplex-oracle")
                if compact and ok:
                    for i in range(m):
                        for t in (lo[i], hi[i]):
                            p = pinned(lo, hi, den, i, t)
                            need(sum(p) == den and in_box(p, lo, hi) and p[i] == t, "pinned")
                            nwits += 1
                if not compact and ok:
                    nopen += 1
            nboxes += 1
    need(not sums_ok((0, 1), (2, 0), 3, True), "reversed")
    # Reversed-interval counterexamples showing mixed inequalities alone do not imply g <= f.
    lo4, hi4, d4 = (1, 0, 0, 0), (0, 5, 5, 5), 10
    need(mixed_systems_only(lo4, hi4, d4) and sum(lo4) <= d4 <= sum(hi4), "mixed4-holds")
    need(not sums_ok(lo4, hi4, d4, True) and not oracle(list(lattice(4, d4)), lo4, hi4), "mixed4-reject")
    lo2, hi2, d2 = (1, 1), (0, 0), 1
    need(mixed_systems_only(lo2, hi2, d2) and sum(lo2) > d2 and sum(hi2) < d2, "mixed2-holds")
    need(not sums_ok(lo2, hi2, d2, True), "mixed2-reject")
    return nboxes, nwits, nopen


def eval_set(p, mask):
    return sum(v for j, v in enumerate(p) if mask & (1 << j))  # m07


def envelope(laws, mask):
    vals = [eval_set(p, mask) for p in laws]
    return min(vals), max(vals)  # m08


def boolean():
    laws = [(2, 1, 0, 0), (0, 3, 0, 0), (1, 2, 0, 0)]
    d = 3
    full = 15
    null = []
    for a in range(16):
        low, high = envelope(laws, a)
        need(low == d - envelope(laws, full ^ a)[1], "conjugate")
        need(high == max(sum(p[i] for i in range(4) if (a >> i) % 2) for p in laws), "bit-mass")
        if high == 0:
            null.append(a)
    need(null == [0, 4, 8, 12], "finite-null-carrier")
    for a, b in itertools.product(range(16), repeat=2):
        if a in null and b in null:
            need(a | b in null, "union")
        if a in null and (a & b) == b:
            need(b in null, "downward")
    return 256


def closed_ball(dist, x, radius):
    return tuple(j for j, v in enumerate(dist[x]) if v <= radius)  # m09


def metric_tests():
    pairs = list(itertools.combinations(range(4), 2))
    ultr = 0
    ordinary = 0
    for edges in itertools.product((1, 2), repeat=len(pairs)):
        d = [[0] * 4 for _ in range(4)]
        for (a, b), v in zip(pairs, edges):
            d[a][b] = d[b][a] = v
        us = True
        for x, y, z in itertools.product(range(4), repeat=3):
            need(d[x][z] <= d[x][y] + d[y][z], "triangle")
            if d[x][z] > max(d[x][y], d[y][z]):
                us = False
        for x in range(4):
            need(closed_ball(d, x, 0) == (x,), "singleton-ball")
            need(closed_ball(d, x, 2) == (0, 1, 2, 3), "full-ball")
            need(closed_ball(d, x, 1) == tuple(i for i in range(4) if d[x][i] < 2), "cofinal")
        ordinary += 1
        ultr += int(us)
    need((ordinary, ultr) == (64, 15), "four-point-partitions")
    return ordinary, ultr


def tail_push(vals, cutoff):
    return tuple(v if 0 < v <= cutoff else 0 for v in vals)  # m10


def up_types(fixed, candidate):
    return candidate != fixed and candidate & fixed == candidate  # m11


def cb_quotients():
    # In K^k, a type mask marks coordinates at the limiting point.
    # Arbitrarily close distinct types come from freeing a nonempty subset
    # of those coordinates. Isolated coordinates stay fixed locally.
    n = 0
    for k in range(1, 7):
        types = set(range(1 << k))
        for rank in range(k + 2):
            expected = {p for p in range(1 << k) if bin(p).count("1") >= rank}
            need(types == expected, "product-cb")
            types = {p for p in types if any(up_types(p, v) for v in types)}
            n += len(expected)
    for vals in itertools.product(range(7), repeat=3):
        for c in range(5):
            want = tuple(v if v in range(1, c + 1) else 0 for v in vals)
            need(tail_push(vals, c) == want, "clopen-projection")
            for h in range(c + 1):
                need(tail_push(tail_push(vals, c), h) == tail_push(vals, h), "nested-partitions")
    return n


def blend(p, q, t):
    return tuple(t * a + (1 - t) * b for a, b in zip(p, q))  # m12


def dirac(xs, x):
    return tuple(Q(int(x == p)) for p in xs)


def support_distance(x, a):
    return min(abs(x - v) for v in a)  # m13


def reservoir():
    xs = [Q(0), Q(1, 10), Q(1, 2), Q(1)] + [Q(1, 2 ** n) for n in range(2, 11)]
    sets = [xs[:2], xs[2:4]]
    ps = [tuple(Q(int(x in a), 2) for x in xs) for a in sets]
    sep = min(abs(v - w) for v, w in itertools.product(*sets))
    need(sep == Q(2, 5), "separation")
    laws = list(ps)
    for x in xs:
        for a, p in zip(sets, ps):
            far = 2 * support_distance(x, a) >= sep  # m14
            need(far == all(2 * abs(x - v) >= sep for v in a), "guard")
            if far:
                laws.append(blend(dirac(xs, x), p, Q(1, 2)))
    for j in range(len(xs)):
        need(envelope(laws, 1 << j) == (0, Q(1, 2)), "guarded-atom")
    need(blend((1, 0), (0, 1), Q(1, 3)) == (Q(1, 3), Q(2, 3)), "asymmetric-mix")
    near = blend(dirac(xs, 0), ps[0], Q(1, 2))
    need(near[0] == Q(3, 4), "unguarded-overshoot")
    # At projection cutoff c all 2^(-n), n>c, merge into the 0 cell.
    for c in range(4, 10):
        x = Q(1, 2 ** (c + 1))
        b = blend(dirac(xs, x), ps[1], Q(1, 2))
        a = blend(dirac(xs, x), ps[0], Q(1, 2))
        mask = sum(1 << j for j, z in enumerate(xs) if z < Q(1, 2 ** c))
        need(eval_set(b, mask) == Q(1, 2) and eval_set(a, mask) == Q(3, 4), "tail-merge")
    return len(laws)


def dyadic_tail(n):
    return Q(1, 2 ** n)  # m15


def remainder_weight(t):
    return 1 - t  # m16


def endpoints():
    for n in range(1, 20):
        prefix = sum(Q(1, 2 ** k) for k in range(1, n + 1))
        need(prefix < 1 and prefix + dyadic_tail(n) == 1, "infinite-boundary")
        # Missing boundary point in (0,1]; closed clopen-tail model of K instead retains it.
        need(tail_push((n + 1,), n) == (0,), "boundary-atom")
        for k in range(1, n + 1):
            need(Q(1, 2) + prefix - Q(1, 2 ** k) + dyadic_tail(n) >= 1, "delete-leaf")
    need(not sums_ok((0, 0, 0), (2, 0, 0), 2, True), "delete-limit")
    need(sums_ok((0, 0, 0), (2, 0, 0), 2, False), "genuine-escape")
    for t in (Q(0), Q(1, 3), Q(1)):
        need((t, remainder_weight(t)) == (t, 1 - t), "escape-normalized")
    base = (Q(1, 4), Q(1, 4), Q(0))
    r = 1 - sum(base)
    h = (Q(1), Q(1), Q(0))
    laws = [tuple(a + r * b for a, b in zip(base, p)) for p in ((1, 0, 0), (0, 1, 0))]
    for i in range(3):
        need(envelope(laws, 1 << i) == (base[i], base[i] + r * h[i]), "baseline")
    return 19


def block_mix(old, new, left, right):
    return tuple(Q(left * a + right * b, left + right) for a, b in zip(old, new))  # m17


def rank_one_usc(at_limit, repeating):
    return max(repeating) <= at_limit  # m18


def extra_witnesses():
    # The two preliminary counterexamples and a separate four-coordinate tight box.
    for lo, hi, d in [((1, 0), (1, 1), 2), ((0, 0, 0), (2, 2, 2), 5)]:
        need(not oracle(list(lattice(len(lo), d)), lo, hi), "old-counterexample")
        need(not sums_ok(lo, hi, d, True) and sums_ok(lo, hi, d, False), "old-deletion")
    lo, hi = (1, 0, 1, 0), (4, 3, 4, 2)
    pts = [pinned(lo, hi, 6, i, v) for i in range(4) for v in (lo[i], hi[i])]
    need(oracle(pts, lo, hi) and all(sum(p) == 6 for p in pts), "eight-endpoints")
    # An eventually periodic tail on K: each entry recurs in every tail.
    need(rank_one_usc(2, [1]) and rank_one_usc(2, [0]), "separate-usc")
    need(not rank_one_usc(0, [1]) and rank_one_usc(1, [0, 1]), "difference-usc")
    old_word, word = [0, 1, 1], [1, 2, 2, 0]
    law = lambda w: tuple(Q(w.count(v), len(w)) for v in range(3))
    past = old_word * 9
    nold = len(past)
    tests = 0
    for j in range(1, 70):
        sample = past + (word * 18)[:j]
        ideal = block_mix(law(past), law(word), nold, j)
        for mask in range(8):
            error = abs(eval_set(law(sample), mask) - eval_set(ideal, mask))
            need(error <= Q(len(word), nold + j), "prefix-discrepancy")
            if j % len(word) == 0:
                need(error == 0, "full-period")
            tests += 1
    return tests


def source_checks(src):
    need(src.isascii() and b"\r" not in src and src.endswith(b"\n"), "ascii-lf")
    need(not src.startswith(b"#!") and max(map(len, src.splitlines())) <= 115, "style")
    tree = ast.parse(src.decode("ascii"), feature_version=9)
    need(not any(isinstance(t, (ast.Assert, ast.Div)) for t in ast.walk(tree)), "tree")
    literals = (t.value for t in ast.walk(tree) if isinstance(t, ast.Constant))
    need(all(type(v).__name__ != "fl" + "oat" for v in literals), "literal")
    for name in ["bit_" + "count", "fl" + "oat"]:
        need(name.encode("ascii") not in src, "token")


def normal():
    return ("boxes/pins/escape", finite_boxes(), "boolean", boolean(), "metric/ultra", metric_tests(),
            "cb-incidences", cb_quotients(), "reservoir-laws", reservoir(), "tail-depths", endpoints(),
            "block-events", extra_witnesses())


def mutations(src):
    # Alter one production expression, never a fixture, expected result or checker.
    specs = [
        ("01", "den - sum(lo)", "den"),
        ("02", "b - a", "b + a"),
        ("03", "max(u) > r", "max(u) >= r"),
        ("04", "sum(u) - v", "sum(u)"),
        ("05", "= t", "= lo[i]"),
        ("06", "min(room,", "max(room,"),
        ("07", "mask &", "mask ^"),
        ("08", "min(vals), max(vals)", "max(vals), min(vals)"),
        ("09", "v <= radius", "v < radius"),
        ("10", "v <= cutoff", "v < cutoff"),
        ("11", "candidate != fixed", "candidate == fixed"),
        ("12", "(1 - t) * b", "t * b"),
        ("13", "return min(", "return max("),
        ("14", ">= sep", "< sep"),
        ("15", "2 ** n", "2 ** (n + 1)"),
        ("16", "return 1 - t", "return t"),
        ("17", "left * a + right * b", "right * a + left * b"),
        ("18", "max(repeating) <= at_limit", "max(repeating) < at_limit"),
        ("19", "min(u) < 0", "min(u) < -2"),
    ]
    with tempfile.TemporaryDirectory(prefix="degrees-mutants-") as folder:
        for number, old, new in specs:
            lines = src.decode("ascii").splitlines(True)
            ids = [i for i, line in enumerate(lines) if line.rstrip().endswith("# m" + number)]
            need(len(ids) == 1 and lines[ids[0]].count(old) == 1, "mutation-target")
            i = ids[0]
            lines[i] = lines[i].replace(old, new, 1)
            path = Path(folder, "m" + number + ".py")
            path.write_bytes("".join(lines).encode("ascii"))
            outputs = []
            for flags in [[], ["-O"]]:
                cmd = [sys.executable, "-B", "-S"] + flags + [os.fspath(path)]
                result = subprocess.run(cmd, capture_output=True, timeout=90)
                need(result.returncode == 1 and result.stderr.startswith(b"REJECT "), "mutant-" + number)
                need(b"Traceback" not in result.stderr and not result.stdout, "physical-refusal")
                outputs.append((result.stdout, result.stderr))
            need(outputs[0] == outputs[1], "mode-agreement")
    return len(specs)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    try:
        need(sys.argv[1:] in ([], ["--mutate"]), "usage")
        src = Path(__file__).read_bytes()
        source_checks(src)
        record = normal()
        if sys.argv[1:]:
            count = mutations(src)
            print("PASS physical mutants in both modes:", count)
        print("PASS", *record)
    except Failure as exc:
        print("REJECT", str(exc), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
