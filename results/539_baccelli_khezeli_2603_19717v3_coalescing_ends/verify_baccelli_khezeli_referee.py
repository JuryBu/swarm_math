"""Exact independent finite witnesses; run with python3.9 -B -S (optionally -O)."""
import ast
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile
from collections import defaultdict
from fractions import Fraction as Q

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Wrong(Exception):
    pass


def ck(ok, label):
    if not ok:
        raise Wrong(label)


def mean(xs):
    return Q(sum(xs), len(xs))  # m01


def mul(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]  # m02


def eye(n):
    return [[Q(i == j) for j in range(n)] for i in range(n)]  # m03


def trap_cycle(b):
    n = len(b)
    rows = []
    for i in range(n):
        edge = Q(1, 8) * Q(1, b[i])  # m04
        row = [Q(0)] * n
        row[(i - 1) % n] = edge
        row[(i + 1) % n] = edge
        row[i] = 1 - 2 * edge  # m05
        rows.append(row)
    return rows


def reversible():
    b = [Q(1, 2), Q(3, 2), Q(6), Q(24)]
    n = len(b)
    k = trap_cycle(b)
    ck(k[0] == [Q(1, 2), Q(1, 4), 0, Q(1, 4)], "holding walk")
    p = eye(n)
    nonvacuous = 0
    tests = 0
    for t in range(5):
        ck(all(sum(r) == 1 and min(r) >= 0 for r in p), "probability rows")
        ret = mul(p, p)
        for j in range(n):
            tilted = sum(b[i] * p[i][j] for i in range(n))  # m06
            ck(tilted == b[j], "biased stationarity on singletons")
        if t == 1:
            ck(sum(p[i][0] for i in range(n)) != 1, "unweighted is not stationary")
        for i in range(n):
            reverse = sum(Q(b[i], b[j]) * p[i][j] ** 2 for j in range(n))  # m07
            ck(reverse == ret[i][i], "return identity")
        for a, cap, delta in itertools.product((Q(1, 2), Q(2)), (Q(1), Q(8), Q(24)), (Q(1, 4), Q(3, 4))):
            small = mean([Q(x < a) for x in b])  # m08
            tail = mean([x * (x > cap) for x in b])  # m09
            moment = mean([ret[i][i] for i in range(n)])  # m10
            bad = good = hi = Q(0)
            small_exact = tail_check = moment_check = Q(0)
            for i, j in itertools.product(range(n), repeat=2):
                mass = Q(p[i][j], n)  # m11
                bad += mass * (p[i][j] > delta)  # m12
                hi += mass * (b[i] >= a and b[j] > cap)
                good += mass * (b[i] >= a and b[j] <= cap and p[i][j] > delta)
                small_exact += mass * (b[i] < a)
                tail_check += mass * b[i] * (b[j] > cap)
                moment_check += mass * p[j][i]
            ck((small, tail, moment) == (small_exact, tail_check, moment_check), "truncation ingredients")
            ck(hi * a <= tail and good * a * delta <= cap * moment, "two event charges")
            bound = small + Q(tail, a) + Q(cap * moment, a * delta)  # m13
            ck(bound == small_exact + Q(tail_check, a) + Q(cap * moment_check, a * delta), "upper formula")
            ck(bad <= small + hi + good and bad <= bound, "truncation inequality")
            oracle = sum(v for r in p for v in r if v > delta)
            ck(bad * n == oracle, "joint probability of threshold event")
            nonvacuous += 0 < bad < 1
            tests += 1
        p = mul(p, k)
    ck(nonvacuous > 0 and tests == 60, "nontrivial events")
    # A nonvacuous upper bound: b=a=M=1 and delta=2/3 give 3/4 <= 15/16 < 1.
    r = [[Q(3, 4), Q(1, 4)], [Q(1, 4), Q(3, 4)]]
    bound = Q(mean([mul(r, r)[i][i] for i in range(2)]), Q(2, 3))
    lhs = mean([sum(x for x in row if x > Q(2, 3)) for row in r])
    ck(lhs == Q(3, 4) and lhs <= bound == Q(15, 16) < 1, "nonvacuous bound")


def sparse(row, graph):
    out = defaultdict(Q)
    for x, mass in row.items():
        for y, prob in graph(x):
            out[y] += mass * prob  # m14
    return dict(out)


def plain(x):
    return ((x - 1, Q(1, 2)), (x + 1, Q(1, 2)))  # m15


def depth(x):
    val = abs(3 * x - 1)
    index = (val & -val).bit_length() - 1  # m16
    return 2 ** (1 + index // 2)  # m17


def traps(x):
    hop = Q(1, 2 * depth(x))  # m18
    return ((x - 1, hop), (x, 1 - 2 * hop), (x + 1, hop))


def line():
    row = {0: Q(1)}
    for t in range(65):
        if t % 2:
            ck(row.get(0, 0) == 0, "period two vanishing")
        else:
            ck(row.get(0, 0) == Q(math.comb(t, t // 2), 2 ** t), "line exact even returns")
        row = sparse(row, plain)
    ck([depth(x) for x in (0, 3, 11, 171)] == [2, 4, 8, 32], "dyadic traps")
    # U Haar on Z_2 and b(i)=2^(1+floor(v_2(U+3i)/2)); here U=-1.
    for h in range(1, 5):
        mod = 4 ** h
        deep = sum((3 * i - 1) % mod == 0 for i in range(mod))
        ck(deep == 1, "Haar tail density")
    for root in (0, 3, 171):
        rows = [{root: Q(1)}]
        for unused in range(32):
            rows.append(sparse(rows[-1], traps))
        prev = Q(2)
        for t in range(17):
            result = rows[2 * t][root]  # m19
            via = sum(Q(depth(root), depth(x)) * q * q for x, q in rows[t].items())  # m20
            ck(via == result and 0 < result < prev, "reversible infinite-trap moments")
            ck(sum(rows[t].values()) == 1, "finite light cone has all mass")
            prev = result
        ck(rows[1][root] == 1 - Q(1, depth(root)), "holding at trap")
    # This infinite-support translation kernel has E(indegree)=1; geometric tail is exact.
    for radius in (1, 2, 6, 11):
        inside = 2 * sum(Q(1, 2 ** (k + 1)) for k in range(1, radius + 1))  # m21
        ck(inside + Q(1, 2 ** radius) == 1, "indegree from near and far sites")


def opts(x, d):
    i, j = divmod(x, 2)
    u = Q(i + 1, d + 2)  # m22
    left = u if not j else 1 - u  # m23
    first = 2 * ((i + 1) % d)  # m24
    return ((first, left), (first + 1, 1 - left))


def images(d, subset):
    ans = defaultdict(Q)
    for choices in itertools.product(*(opts(x, d) for x in subset)):
        targets = tuple(sorted(set(y for y, q in choices)))  # m25
        ans[targets] += math.prod(q for y, q in choices)  # m26
    return ans


def cyclic(d):
    full = tuple(range(2 * d))
    trans = {s: images(d, s) for r in range(d, 2 * d + 1) for s in itertools.combinations(full, r)
             if len({x // 2 for x in s}) == d}
    p = {full: Q(1)}
    reps = {s: Q(1, 2 ** d) for s in trans if len(s) == d}
    q = []
    for i in range(d):
        a = Q(i + 1, d + 2)
        q.append(a * a + (1 - a) ** 2)  # m27
        ck(opts(2 * i, d)[0] == (2 * ((i + 1) % d), a), "next class atom")
    for t in range(5):
        survive = [math.prod(q[(i + h) % d] for h in range(t)) for i in range(d)]  # m28
        all_single = sum(w for s, w in p.items() if len(s) == d)
        ck(all_single == math.prod(1 - a for a in survive), "full image: all classes reduced")
        expected = sum(len(s) * w for s, w in p.items())  # m29
        ck(expected == d + sum(survive), "full image: mean survivor count")
        new = defaultdict(Q)
        for s, w in p.items():
            for z, f in trans[s].items():
                new[z] += w * f  # m30
        p = new
    rr = defaultdict(Q)
    for s, w in reps.items():
        for dst, f in trans[s].items():
            rr[dst] += w * f
    ck(dict(rr) == reps, "stationary survivors exact distribution")
    # One independent representative per class, uniform root, integer D computed from arrows.
    for past in (reps, {full: Q(1)}):
        sent = recv = occupied = collisions = Q(0)
        preweights = [Q(0)] * (2 * d)
        for s, w in past.items():
            sent += w * Q(len(s), 2 * d)  # m31
            for opts_now in itertools.product(*(opts(x, d) for x in s)):
                wt = w * math.prod(v for y, v in opts_now)
                for root in full:
                    count = sum(y == root for y, v in opts_now)  # m32
                    preweights[root] += wt * count
                    recv += Q(wt * count, 2 * d)
                    occupied += Q(wt * (count > 0), 2 * d)  # m33
                    collisions += Q(wt * (count > 1), 2 * d)
        ck(sent == recv and recv - occupied == collisions, "MTP with collision deficit")
        if past is reps:
            ck(preweights == [Q(1, 2)] * (2 * d) and sent == occupied and not collisions, "bijection")
        else:
            ck(preweights == [1] * (2 * d) and collisions > 0, "finite-past nonstationarity")
    if d >= 3:
        y = opts(0, d)[0][0]
        ck(0 not in dict(opts(y, d)), "directed irreducible, not reversible")


def contrasts():
    n = 7
    # Every global sign word is a bijection on Z, not just on the residue cycle.
    for word in itertools.product((-1, 1), repeat=5):
        v = list(range(n))
        for s in word:
            v = [(x + s) % n for x in v]  # m34
        ck(len(set(v)) == n and v[0] == sum(word) % n, "common sign")
    # Independent +/- arrows on the line can meet after one step from 0,2.
    meet = sum(x == 2 + y for x, y in itertools.product((-1, 1), repeat=2))  # m35
    ck(Q(meet, 4) == Q(1, 4), "independent signs")
    # Deterministic translation on Z is injective; origin cannot return in t>0 steps.
    for t in range(1, 8):
        ck([x + t for x in range(-t, 1)] == list(range(t + 1)), "translation")
    # Nonreversible on Z itself: positive jumps {-1, +2} have no reverse edges, period three.
    for t in range(1, 6):
        dist = {sum(w) for w in itertools.product((-1, 2), repeat=t)}
        ck(dist == set(range(-t, 2 * t + 1, 3)), "whole-line directed support")
    # Reducible infinite contrast: disjoint closed pairs, independent complete resampling within each pair.
    for t in (1, 2, 3, 4):
        left = [Q(1, 2), Q(1, 2)]
        sep = Q(1)
        for unused in range(t):
            sep *= left[0] * left[1] + left[1] * left[0]
        ck(sep == Q(1, 2 ** t), "closed pairs coalesce internally")
    for a, b in itertools.product((0, 1), repeat=2):
        ck(a // 2 != (2 + b) // 2, "two closed pairs cannot meet")


def suite():
    reversible()
    line()
    for d in (1, 2, 3):
        cyclic(d)
    contrasts()


CHANGES = (
    ("01", "len(xs)", "len(xs) + 1"),
    ("02", "x * y", "x + y"),
    ("03", "i == j", "i != j"),
    ("04", "Q(1, 8)", "Q(1, 4)"),
    ("05", "2 * edge", "edge"),
    ("06", "b[i] * p[i][j]", "b[j] * p[i][j]"),
    ("07", "Q(b[i], b[j])", "Q(b[j], b[i])"),
    ("08", "x < a", "x <= a"),
    ("09", "x > cap", "x >= cap"),
    ("10", "ret[i][i]", "p[i][i]"),
    ("11", "Q(p[i][j], n)", "Q(p[j][i], n)"),
    ("12", "> delta", ">= delta"),
    ("13", "cap * moment", "a * moment"),
    ("14", "mass * prob", "mass + prob"),
    ("15", "x + 1", "x - 1"),
    ("16", "bit_length() - 1", "bit_length()"),
    ("17", "index // 2", "index // 3"),
    ("18", "2 * depth(x)", "4 * depth(x)"),
    ("19", "2 * t", "t"),
    ("20", "depth(root), depth(x)", "depth(x), depth(root)"),
    ("21", "k + 1", "k + 2"),
    ("22", "i + 1", "i + 2"),
    ("23", "else 1 - u", "else u"),
    ("24", "(i + 1) % d", "i % d"),
    ("25", "set(y for y, q in choices)", "set(y - y % 2 for y, q in choices)"),
    ("26", "math.prod(q for y, q in choices)", "math.prod(q * q for y, q in choices)"),
    ("27", "a * a", "a"),
    ("28", "range(t)", "range(t + 1)"),
    ("29", "len(s) * w", "(len(s) - 1) * w"),
    ("30", "w * f", "w * f * f"),
    ("31", "len(s), 2 * d", "len(s), d"),
    ("32", "y == root", "y != root"),
    ("33", "count > 0", "count > 1"),
    ("34", "x + s", "x - s"),
    ("35", "x == 2 + y", "x == 1 + y"),
)


def change(src, tag, old, new):
    rows = src.splitlines(True)
    where = [i for i, line in enumerate(rows) if line.endswith("  # m" + tag + "\n")]
    ck(len(where) == 1, "unique mutation site " + tag)
    i = where[0]
    ck(rows[i].count(old) == 1, "unique mutation expression " + tag)
    rows[i] = rows[i].replace(old, new)
    return "".join(rows)


def gates(src):
    raw = src.encode("ascii")
    ck(raw.endswith(b"\n") and b"\r" not in raw and not raw.startswith(b"#!"), "source envelope")
    ck(max(map(len, raw.splitlines())) <= 115, "width")
    banned = (getattr(ast, "As" + "sert"), getattr(ast, "Di" + "v"))
    for node in ast.walk(ast.parse(src)):
        ck(not isinstance(node, banned), "source operator")
        if isinstance(node, ast.Constant):
            ck(type(node.value) in (int, str, bytes, bool, type(None)), "inexact literal")
        if isinstance(node, ast.Attribute):
            ck(node.attr not in ("write_" + "text", "bit_" + "count"), "source method")


def mode():
    return "%d,%d,%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--child":
        if mode() != sys.argv[2]:
            raise RuntimeError("child mode mismatch")
        suite()
        return
    ck(sys.flags.dont_write_bytecode and sys.flags.no_site and sys.flags.optimize in (0, 1), "need -B -S [-O]")
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    gates(src)
    suite()
    args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    tags = set()
    with tempfile.TemporaryDirectory(prefix="blind-bk-") as tmp:
        for tag, old, new in CHANGES:
            edited = change(src, tag, old, new)
            ck(sum(x != y for x, y in zip(src.splitlines(), edited.splitlines())) == 1, "mutation distance")
            path = pathlib.Path(tmp, "mutant" + tag + ".py")
            path.write_bytes(edited.encode("ascii"))
            proc = subprocess.run(args + [os.fspath(path), "--child", mode()], capture_output=True, timeout=40)
            if proc.returncode != 23 or not proc.stderr.startswith(b"MATH:") or proc.stdout:
                raise RuntimeError("mutant " + tag + " survived or crashed: " + str(proc.stderr[:300]))
            tags.add(tag)
    ck(len(tags) == len(CHANGES) >= 30, "coverage")
    print("PASS reversible kernels: detailed balance, tilted stationarity, return identity; 60 truncation grids")
    print("PASS infinite-line exact light cones: bipartite 0..64; unbounded dyadic traps 3 roots, n=0..16")
    print("PASS exact full-occupancy and stationary representative laws: periods 1,2,3, horizons 0..4")
    print("PASS dependent signs, reducible translation, irreversible period-three walk, geometric long jumps")
    print("PASS 35/35 single-line mathematical mutations killed by mathematical checks in fresh interpreters")


if __name__ == "__main__":
    try:
        main()
    except Wrong as exc:
        sys.stderr.write("MATH:" + str(exc) + "\n")
        sys.exit(23)
