"""Independent exact tests. Usage: python3.9 -B -S [-O] this_file [--mutate]."""
import ast
import hashlib
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
P = itertools.product
ONE = (0, 0)
FAIL = 73


class Mismatch(Exception):
    pass


def ck(pred, label):
    if not pred:
        raise Mismatch(label)


def group(n, q, r, twist=0):
    # Normal forms a^x g^i; g^q=a^twist. Includes non-split groups.
    ck(pow(r, q, n) == 1 and (r - 1) * twist % n == 0, "action")
    powers = [pow(r, i, n) for i in range(q)]

    def mul(s, t):
        x, i = s
        y, j = t
        coord = x + powers[i] * y  # M01
        wrap = (i + j) // q  # M02
        return ((coord + wrap * twist) % n, (i + j) % q)  # M03

    def inv(s):
        x, i = s
        j = (-i) % q  # M04
        y = -powers[j] * (x + twist * int(i != 0))  # M05
        result = (y % n, j)
        ck(mul(s, result) == ONE and mul(result, s) == ONE, "inverse")
        return result

    return mul, inv


def check_triple(mul, inv, sets, q):
    quot = []
    for subset in sets:
        quot.append(Counter(mul(a, inv(b)) for a, b in P(subset, repeat=2)))  # M06
    a, b, c = quot
    ck(all(h[ONE] == len(ss) for h, ss in zip(quot, sets)), "diagonal count")
    table = [[0] * q for _ in range(q)]
    hits = 0
    for y, z in P(b, c):
        x = inv(mul(y, z))  # M07
        ck(mul(x, mul(y, z)) == ONE, "inverse of ordered product")
        if x in a:
            ck(mul(mul(x, y), z) == ONE, "entity")
            table[y[1]][z[1]] += 1
            hits += a[x] * b[y] * c[z]  # M08
            ck(x == y == z == ONE, "nontrivial collision")
    ck(hits == math.prod(map(len, sets)), "multiplicities")
    ck(set(b) & set(c) == {ONE}, "two-term collision")
    ck(table[0][0] == sum(map(sum, table)) == 1, "layer counts")
    return [[sum(t[1] == i for t in h) for i in range(q)] for h in quot]


def lift(coords, q):
    return list(P(coords, range(q)))


def witness():
    n = 1295  # M09
    r = 36  # M10
    ck(n == 6 ** 4 - 1 and 1 < r < n - 1 and pow(r, 2, n) == 1, "witness order")
    mul, inv = group(n, 2, r)
    xy = [a + 6 * b for a, b in P(range(2, 6), range(5))]  # M11
    yy = [36 * c for c in range(5)]  # M12
    zz = [216 * h for h in range(1, 6)]  # M13
    sets = [lift(s, 2) for s in (xy, yy, zz)]
    ck(list(map(len, sets)) == [40, 10, 10], "sizes")
    # Asymmetric pair detects left vs right even if a collision test is invariant.
    aa, bb = (2, 1), (3, 0)
    ck(mul(aa, inv(bb)) == (1189, 1) and mul(inv(bb), aa) == (1294, 1), "right quotient orientation")
    sizes = check_triple(mul, inv, sets, 2)
    ck([sum(s) for s in sizes] == [455, 34, 34], "quotient sizes")
    ck(4000 * 3 > (2 * n) * 4 and 4000 * 259 == 400 * 2 * n, "ratio")
    return "order2590: pairs=1600,100,100 tuples=16000000 identities=4000 per-layer=" + str(sizes)


def radix(m, q):
    length = 2 * q  # M14
    n = m ** length - 1  # M15
    r = m ** 2  # M16
    ck(math.gcd(n, r) == 1 and pow(r, q, n) == 1, "radix unit")
    ck(all(pow(r, h, n) != 1 for h in range(1, q)), "radix order")
    ck(all((r * m ** j) % n == m ** ((j + 2) % (2 * q)) for j in range(2 * q)), "rotation")
    return n, r


def words(m, pos):
    powers = [m ** j for j in pos]
    alphabet = range(4, m - 3)  # M17
    return [sum(a * b for a, b in zip(v, powers)) for v in P(alphabet, repeat=len(pos))]


def families():
    lines = []
    for q, m in ((2, 9), (3, 8), (3, 9), (4, 9), (5, 8)):
        n, r = radix(m, q)
        coord = [words(m, pos) for pos in (range(2, 2 * q), [0], [1])]
        ck(all(len(v) == len(set(v)) and min(v) >= 0 and max(v) < n for v in coord), "word injection")
        ck(list(map(len, coord)) == [(m - 7) ** (2 * q - 2), m - 7, m - 7], "alphabet")
        sets = [lift(v, q) for v in coord]
        s = check_triple(*group(n, q, r), sets, q)
        lines.append((q, m, list(map(len, sets)), list(map(sum, s))))
    return "family direct: " + str(lines)


def origin(j):
    if j == 0:
        return 1
    if j == 1:
        return 2
    return 0


def shifts(q, d, ell):
    L = 2 * q
    bins = [[] for _ in range(L)]
    # label: word kind A,B,C=0,1,2; primed and unprimed encoded by sign.
    schedules = [(0, 0, 1), (2, 0, -1), (1, d, 1), (0, d, -1), (2, ell, 1), (1, ell, -1)]  # M18
    for j, (kind, rot, sign) in P(range(L), schedules):
        if origin(j) == kind:
            bins[(j + 2 * rot) % L].append(sign)  # M19
    # Independently go backwards from destination to sources by their own color tests.
    for j, items in enumerate(bins):
        k = (j - 2 * d) % L
        h = (j - 2 * ell) % L
        positives = int(j > 1) + int(k == 0) + int(h == 1)
        negatives = int(j == 1) + int(k > 1) + int(h == 0)
        ck(Counter(items) == Counter([1] * positives + [-1] * negatives), "signed sources")
        ck(len(items) <= 3, "envelope")
    if d or ell:
        target = 0 if ell else (2 * d + 1) % L  # M20
        ck(len(bins[target]) == 1, "isolated signed digit")
    return bins


def carry():
    rows = 0
    layers = 0
    for q in range(2, 21):
        for d, ell in P(range(q), repeat=2):
            v = shifts(q, d, ell)
            rows += 1
            if d or ell:
                ck(any(len(col) == 1 for col in v), "isolation")
            else:
                ck(all(sorted(col) == [-1, 1] for col in v), "zero shift")
        if q <= 5:
            counts = Counter()
            for i, a, j, b, k, c in P(range(q), repeat=6):
                if (a - i + b - j + c - k) % q == 0:  # M21
                    ck((a - i + b - j) % q == (k - c) % q, "layer conservation")
                    counts[(a - i) % q, (k - c) % q] += 1
            ck(len(counts) == q * q and set(counts.values()) == {q ** 3}, "all six layers")
            layers += sum(counts.values())
    envelopes = 0
    for m in (8, 9, 10, 17, 127):
        for prev, nxt in P(range(-3, 4), repeat=2):
            v = m * nxt - prev  # M22
            ck((v + prev) % m == 0 and (v + prev) // m == nxt, "carry recurrence")
            ck(all(abs(v) != z for z in range(4, m - 3)), "boundary collision")
            envelopes += 1
        for sign in (-1, 1):
            for z in range(4, m - 3):
                ck(min((sign * z) % m, (-sign * z) % m) >= 4, "distance")
        # Every cyclic carry loop of length 4, with signed wrap in both directions.
        for cs in P(range(-3, 4), repeat=4):
            coeff = [m * cs[j] - cs[j - 1] for j in range(4)]  # M23
            target = m ** 4 - 1
            for j in range(4):
                num = sum(coeff[(j + t + 1) % 4] * m ** t for t in range(4))  # M24
                ck(num == cs[j] * target, "cyclic reconstruction")
    automata = 0
    for q in range(2, 6):
        for m in (8, 9, 11, 17):
            for d, ell in P(range(q), repeat=2):
                # Independently compose exact carry transitions at each digit.
                # Each source digit appears once in the expression, so its choices are independent.
                columns = shifts(q, d, ell)
                choices = []
                for v in columns:
                    alphabet = [[s * x for x in range(4, m - 3)] for s in v]
                    choices.append(set(map(sum, P(*alphabet))))
                loop = False
                for mark in range(-3, 4):
                    states = {mark}
                    for values in choices:
                        states = {(v + p) // m for v, p in P(values, states) if (v + p) % m == 0}
                        ck(all(abs(c) <= 3 for c in states), "envelope invariant")
                    loop |= mark in states
                ck(loop == (d == ell == 0), "closed carry walk")
                automata += 1
    ck(automata == 216, "automaton count")
    return "automata=216 shifts=%d sextuples=%d transitions=%d cyclic_loops=12005" % (
        rows, layers, envelopes)


def small(n, q, r, twist):
    mul, inv = group(n, q, r, twist)
    els = list(P(range(n), range(q)))
    at = {u: i for i, u in enumerate(els)}
    ck(all(mul(mul(x, y), z) == mul(x, mul(y, z)) for x, y, z in P(els, repeat=3)), "group law")
    subsets = []
    # Translating each subset on the right leaves its right quotients unchanged.
    for tail in range(1 << (len(els) - 1)):
        ss = [els[0]] + [v for i, v in enumerate(els[1:]) if (tail >> i) & 1]
        qr = {at[mul(x, inv(y))] for x, y in P(ss, repeat=2)}
        subsets.append((len(ss), sum(1 << j for j in qr), qr))
    best = 0
    for (b, mb, qb), (c, mc, qc) in P(subsets, repeat=2):
        if mb & mc != 1:  # M25
            continue
        product = {at[inv(mul(els[y], els[z]))] for y, z in P(qb, qc)}
        mask = sum(1 << j for j in product)
        for a, ma, _ in subsets:
            if ma & mask == 1:
                best = max(best, a * b * c)  # M26
    ck(best < n * q ** 3, "strictness")
    return best


def groups():
    cases = [(3, 2, 2, 0), (4, 2, 3, 0), (4, 2, 3, 2), (4, 2, 1, 1), (2, 3, 1, 0)]
    nums = [small(*t) for t in cases]
    ck(nums == [8, 8, 8, 8, 6], "small exact optima")
    return "beta(S3,D8,Q8,C8,C6)=" + str(nums)


def wins(q, m):
    lhs = (2 * q - 1) * (m - 7) ** (2 * q)  # M27
    return lhs > m ** (2 * q) - 1  # M28


def threshold():
    samples = []
    for q in [2, 3, 5, 7, 11, 13, 17, 19, 23, 101]:
        a, b = 7, 100 * q
        while b - a > 1:
            mid = (a + b) // 2
            if wins(q, mid):
                b = mid
            else:
                a = mid
        # Equivalent integer condition, derived by cancelling q^2.
        ck(all(((2 * q - 1) * (m - 7) ** (2 * q) >= m ** (2 * q)) == (m == b) for m in (a, b)), "cutoff")
        samples.append((q, b))
    return "first bases: " + str(samples)


stages = {"w": witness, "f": families, "c": carry, "g": groups, "t": threshold}
# Mutate the actual marked production line, not the test oracle. Each marker occurs once in the code.
changes = [
    ("w", "powers[i]", "powers[j]"), ("g", "(i + j) // q", "0"), ("w", "(i + j) % q", "i % q"),
    ("f", "(-i) % q", "i % q"), ("g", "x + twist", "x - 2 * twist"),
    ("w", "mul(a, inv(b))", "mul(inv(b), a)"), ("f", "inv(mul(y, z))", "mul(y, z)"),
    ("w", "a[x] * b[y] * c[z]", "b[y] * c[z]"), ("w", "1295", "1296"), ("w", "36", "35"),
    ("w", "range(2, 6)", "range(1, 6)"), ("w", "36 * c", "35 * c"), ("w", "216 * h", "36 * h"),
    ("f", "2 * q", "2 * q - 1"), ("f", "length - 1", "length + 1"), ("f", "m ** 2", "m"),
    ("f", "m - 3", "m - 4"), ("c", "(2, ell, 1)", "(2, d, 1)"), ("c", "+ 2 * rot", "- 2 * rot"),
    ("c", "2 * d + 1", "2 * d"), ("c", "+ c - k", "+ c + k"), ("c", "nxt - prev", "nxt + prev"),
    ("c", "cs[j - 1]", "cs[j]"), ("c", "j + t + 1", "j + t"), ("g", "mb & mc != 1", "mb & mc == 1"),
    ("g", "a * b * c", "a + b * c"), ("t", "m - 7", "m - 6"), ("t", "m ** (2 * q)", "m ** q"),
]


def mutation():
    source = pathlib.Path(__file__).read_bytes().decode("ascii")
    flags = ["-B", "-S"] + ["-O"] * sys.flags.optimize
    modes = str((sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize))
    with tempfile.TemporaryDirectory() as temp:
        for idx, (stage, old, new) in enumerate(changes, 1):
            lines = source.splitlines(True)
            hits = [k for k, row in enumerate(lines) if row.rstrip().endswith("# M%02d" % idx)]
            ck(len(hits) == 1 and lines[hits[0]].count(old) == 1, "marker %d" % idx)
            k = hits[0]
            lines[k] = lines[k].replace(old, new)
            file = os.path.join(temp, "mutant%02d.py" % idx)
            pathlib.Path(file).write_bytes("".join(lines).encode("ascii"))
            p = subprocess.run([sys.executable] + flags + [file, "--child", stage, modes], capture_output=True)
            ck(p.returncode == FAIL and p.stderr == b"" and p.stdout.startswith(b"REJECT "), "survivor %d" % idx)
    print("physical mutations rejected: %d/%d, exit 73, all child stderr empty" % (len(changes), len(changes)))


def audit_source():
    raw = pathlib.Path(__file__).read_bytes()
    txt = raw.decode("ascii")
    ck(b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"), "file format")
    ck(max(map(len, txt.splitlines())) <= 115 and "bit_" + "count" not in txt, "lexical check")
    tree = ast.parse(txt)
    ck(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)), "forbidden AST")
    ck(not any(isinstance(n, ast.Constant) and isinstance(n.value, (float, complex)) for n in ast.walk(tree)),
       "numeric constants")
    return hashlib.sha256(raw).hexdigest()


def main():
    if len(sys.argv) == 4 and sys.argv[1] == "--child":
        mode = str((sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize))
        if mode != sys.argv[3]:
            return 91
        stages[sys.argv[2]]()
        return 0
    if sys.version_info[:2] != (3, 9) or not (sys.flags.no_site and sys.flags.dont_write_bytecode):
        return 92
    sig = audit_source()
    if sys.argv[1:] == ["--mutate"]:
        mutation()
    elif not sys.argv[1:]:
        print("source-sha256 " + sig)
        for f in stages.values():
            print(f())
    else:
        return 93
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Mismatch as err:
        print("REJECT " + str(err))
        sys.exit(FAIL)
