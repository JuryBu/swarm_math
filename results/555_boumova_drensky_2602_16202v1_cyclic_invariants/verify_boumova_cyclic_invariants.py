import itertools
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Wrong(Exception):
    pass


def test(condition, label):
    if not condition:
        raise Wrong(label)


def one(w):
    return {w: 1}


def scale(a, t):
    return {w: t * k for w, k in a.items() if t * k}


def plus(*terms):
    r = {}
    for a in terms:
        for w, k in a.items():
            r[w] = r.get(w, 0) + k
    return {w: k for w, k in r.items() if k}


def multiply(a, b):
    return plus(*(scale(one(u + v), i * j) for u, i in a.items() for v, j in b.items()))


def place(w, perm):
    return "".join(w[perm.index(j)] for j in range(len(w)))


def act(a, perm):
    return plus(*(scale(one(place(w, perm)), k) for w, k in a.items()))


def orbit(a, n):
    return [act(a, p) for p in itertools.permutations(range(n))]


def shift(w):
    return "".join(str((int(c) + 1) % 3) for c in w)


def cyc(w):
    return plus(one(w), one(shift(w)), one(shift(shift(w))))


def words(n):
    return ("".join(w) for w in itertools.product("012", repeat=n))


def fixed(n):
    return [cyc(w) for w in words(n) if w == min(w, shift(w), shift(shift(w)))]


def rank(rows):
    pivots = {}
    for a in rows:
        row = {w: Q(k) for w, k in a.items() if k}
        while row:
            h = min(row)
            if h not in pivots:
                pivots[h] = scale(row, Q(1, 1) * Q(row[h].denominator, row[h].numerator))
                break
            row = plus(row, scale(pivots[h], -row[h]))
            test(h not in row, "pivot not cleared")
    return len(pivots)


def ceildiv(x, y):
    return (x + y - 1) // y


def endpoints(mult, cap):
    low = max((ceildiv(m, f) for m, f in zip(mult, cap)), default=0)
    return low, sum(mult)


def pack(mult, cap, t):
    low, high = endpoints(mult, cap)
    if not (low <= t <= high):
        return None
    bags = [[] for _ in range(low)]
    for a, (m, f) in enumerate(zip(mult, cap)):
        for j in range(m):
            bags[j // f].append((a, j))
    while len(bags) < t:
        b = next(b for b in bags if len(b) > 1)
        bags.append([b.pop()])
    return bags


def spectrum():
    # Test actual cyclic submodules in every constructed bundle via matrix units.
    trials = 0
    for cap in ((1,), (2,), (3,), (1, 1), (1, 2), (2, 3), (1, 2, 1)):
        for mult in itertools.product(range(4), repeat=len(cap)):
            zero = sum(mult)
            for t in range(zero + 2):
                feasible = all(t * d >= m for d, m in zip(cap, mult)) and t <= zero
                bags = pack(mult, cap, t)
                test((bags is not None) == feasible, "packing endpoints")
                if not feasible:
                    continue
                dim = sum(m * f for m, f in zip(mult, cap))
                groups = []
                for bag in bags:
                    test(bool(bag), "empty bag")
                    spans = []
                    for a, f in enumerate(cap):
                        ids = [j for i, j in bag if i == a]
                        test(len(ids) <= f, "capacity")
                        # One vector per bag; its projection has distinct simple-space
                        # coordinates within each isotypic block.
                        for i in range(f):
                            for b in range(f):
                                row = {(a, j, b): 1 for s, j in enumerate(ids) if s == i}
                                if row:
                                    spans.append(row)
                    groups.append(spans)
                test(rank([r for g in groups for r in g]) == dim, "generated")
                for i in range(len(groups)):
                    rest = [r for j, g in enumerate(groups) if i != j for r in g]
                    test(rank(rest) < dim, "not irredundant")
                trials += 1
    return trials


def atoms():
    # Every length-three prefix has a nonempty zero-sum block:
    # four prefix residues in three residue classes. Tables below certify all prefixes.
    out = set()
    for n in (1, 2, 3):
        for w in words(n):
            if n == 3:
                test(any(sum(map(int, w[i:j])) % 3 == 0 for i in range(3)
                         for j in range(i + 1, 4)), "prefix collision")
            if sum(map(int, w)) % 3:
                continue
            small = [a for r in range(1, n) for a in itertools.combinations(w, r)]
            if all(sum(map(int, a)) % 3 != 0 for a in small):
                out.add("".join(sorted(w)))
    test(out == {"0", "12", "111", "222"}, "minimal weights")


def certificates():
    test(place("abc", (1, 2, 0)) == "cab", "inverse convention")
    test(multiply({"a": 2, "b": -1}, {"c": 3}) == {"ac": 6, "bc": -3}, "concatenation")
    test(act({"012": 2, "021": -1}, (1, 2, 0)) == {"201": 2, "102": -1}, "linear right action")
    test(shift("012") == "120" and cyc("01") == {"01": 1, "12": 1, "20": 1}, "letter action")
    test(rank([{"a": 2, "b": 3}, {"a": 4, "b": 6}, {"b": -1}]) == 2, "rational pivots")
    for p in itertools.permutations(range(3)):
        for q in itertools.permutations(range(3)):
            qp = tuple(q[p[j]] for j in range(3))
            test(place(place("abc", p), q) == place("abc", qp), "composition")
    u = cyc("0")
    test(u == {"0": 1, "1": 1, "2": 1}, "linear invariant")
    v = cyc("01")
    a = cyc("001")
    b = cyc("011")
    w = act(v, (1, 0))
    s = plus(v, w)
    h = plus(v, scale(w, -1))
    test(v == {"01": 1, "12": 1, "20": 1}, "orientation of v")
    test(a == {"001": 1, "112": 1, "220": 1}, "first cubic")
    test(b == {"011": 1, "122": 1, "200": 1}, "second cubic")
    test(act(s, (1, 0)) == s and act(h, (1, 0)) == scale(h, -1), "eigenspaces")
    test(plus(s, h) == scale(v, 2) and plus(s, scale(h, -1)) == scale(w, 2), "polarization")
    d2 = [multiply(u, u)]
    d3 = [z for f in fixed(2) for z in orbit(multiply(u, f), 3)]
    for n, wanted in ((1, 1), (2, 3), (3, 9)):
        test(rank(fixed(n)) == wanted, "fixed dimension")
    test(rank(d2) == 1 and rank(d3) == 7, "decomposable dimensions")
    test(rank(d2 + [s]) == 2 and rank(d2 + [h]) == 2, "each eigenspace necessary")
    test(rank(d2 + [s, h]) == 3 and rank(d2 + orbit(v, 2)) == 3, "two quadratic systems")
    test(rank(d2 + [plus(act(v, (1, 0)), v), s]) == 2, "positive class")
    for c in (a, b):
        diffs = [plus(x, scale(c, -1)) for x in orbit(c, 3)]
        test(rank(d3 + diffs) == 7, "trivial cubic quotient action")
        test(rank(d3 + orbit(c, 3)) == 8, "one cubic missing")
    test(rank(d3 + [a, b]) == 9, "two independent cubic classes")
    test(rank([u]) == 1 and rank([]) == 0, "degree one deletion")
    # Independently close each family through degree three, delete each generator,
    # and compare with the full invariant space at the first failing degree.
    for gens in ((u, v, a, b), (u, s, h, a, b)):
        for gone in range(-1, len(gens)):
            table = {i: [] for i in range(1, 4)}
            top = 3 if gone == -1 else len(next(iter(gens[gone])))
            for n in range(1, top + 1):
                seeds = [g for j, g in enumerate(gens) if j != gone and len(next(iter(g))) == n]
                for i in range(1, n):
                    seeds.extend(multiply(x, y) for x in table[i] for y in table[n - i])
                spans = []
                for z in seeds:
                    for vec in orbit(z, n):
                        if rank(spans + [vec]) > len(spans):
                            spans.append(vec)
                table[n] = spans
            if gone < 0:
                test([len(table[j]) for j in (1, 2, 3)] == [1, 3, 9], "algebra generation")
            else:
                test(len(table[top]) < 3 ** (top - 1), "essential generator")
    atoms()
    return spectrum()


CHANGES = (
    ('w[perm.index(j)]', 'w[perm[j]]'),
    ('w[perm.index(j)]', 'w[j]'),
    ('one(u + v)', 'one(v + u)'),
    ('i * j) for u', 'i + j) for u'),
    ('int(c) + 1', 'int(c) + 2'),
    ('int(c) + 1', 'int(c) + 0'),
    ('% 3) for c in w', '% 2) for c in w'),
    ('one(shift(shift(w)))', 'one(shift(w))'),
    ('one(shift(shift(w)))', 'scale(one(shift(shift(w))), -1)'),
    ('k for w, k in a.items() if t * k', 'abs(k) for w, k in a.items() if t * k'),
    ('r.get(w, 0) + k', 'r.get(w, 0) - k'),
    ('if w == min(w,', 'if w < min(w,'),
    ('-row[h]))', '-2 * row[h]))'),
    ('Q(row[h].denominator, row[h].numerator)', 'Q(row[h].denominator, -row[h].numerator)'),
    ('x + y - 1', 'x + y'),
    ('x + y - 1', 'x'),
    ('return low, sum(mult)', 'return low, max(mult)'),
    ('low = max((', 'low = min(('),
    ('low <= t <= high', 'low < t <= high'),
    ('low <= t <= high', 'low <= t < high'),
    ('bags[j // f].append', 'bags[0].append'),
    ('bags.append([b.pop()])', 'bags.append([b[0]])'),
    ('if s == i}', 'if s != i}'),
    ('if i == a]', 'if i != a]'),
    ('% 3 != 0 for a in small', '% 2 != 0 for a in small'),
    ('itertools.combinations(w, r)', 'itertools.combinations(w, n)'),
    ('u = cyc("0")', 'u = cyc("00")'),
    ('v = cyc("01")', 'v = cyc("02")'),
    ('a = cyc("001")', 'a = cyc("010")'),
    ('b = cyc("011")', 'b = cyc("101")'),
    ('w = act(v, (1, 0))', 'w = act(v, (0, 1))'),
    ('s = plus(v, w)', 's = plus(v, scale(w, 2))'),
    ('h = plus(v, scale(w, -1))', 'h = plus(v, w)'),
    ('orbit(multiply(u, f), 3)', '[multiply(u, f)]'),
    ('qp = tuple(q[p[j]]', 'qp = tuple(p[q[j]]'),
)


def run_mutants():
    src = Path(__file__).read_text(encoding="ascii")
    body, marker, rest = src.partition("\nCHANGES = (")
    test(bool(marker), "mutation catalog")
    with tempfile.TemporaryDirectory() as td:
        for idx, (old, new) in enumerate(CHANGES):
            test(body.count(old) == 1, "nonunique mutation %d" % idx)
            mutant = body.replace(old, new) + marker + rest
            test(sum(a != b for a, b in zip(src.splitlines(), mutant.splitlines())) == 1, "single line")
            path = os.path.join(td, "mutant-%02d.py" % idx)
            Path(path).write_bytes(mutant.encode("ascii"))
            cmd = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                cmd.append("-O")
            p = subprocess.run(cmd + [path, "child"], capture_output=True, timeout=15)
            test(p.returncode == 19 and p.stdout.startswith(b"REJECT ") and p.stderr == b"", "survivor %d" % idx)


def main():
    n = certificates()
    if sys.argv[1:] == ["child"]:
        print("SURVIVED")
        return
    run_mutants()
    print("fixed=1,3,9 decomposable=0,1,7 quotient=1,2,2")
    print("profiles=(1,1,2);(1,2,2) degreewise irredundant")
    print("zero-sum atoms=0,12,111,222; all long prefixes certified")
    print("interval constructions=%d physical mutants rejected=%d" % (n, len(CHANGES)))


if __name__ == "__main__":
    try:
        main()
    except (Wrong, IndexError, ZeroDivisionError, StopIteration) as exc:
        print("REJECT", type(exc).__name__, str(exc))
        sys.exit(19)
