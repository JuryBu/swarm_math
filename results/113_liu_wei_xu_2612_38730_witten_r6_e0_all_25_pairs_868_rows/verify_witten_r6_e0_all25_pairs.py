import ast
import hashlib
import os
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations as choose
from itertools import combinations_with_replacement as multis
from itertools import product
from math import factorial as fac
from math import prod
from pathlib import Path


def need(b, msg):
    if not b:
        raise ValueError(msg)


def cached(f):
    return lru_cache(None)(f)


def plus(p, q, scale=1):
    out = dict(p)
    for k, v in q.items():
        out[k] = out.get(k, 0) + v * scale
    return {k: v for k, v in out.items() if v}


def times(p, q):
    out = Counter()
    for a, x in p.items():
        for b, y in q.items():
            out[tuple(sorted(a + b))] += x * y
    return {k: v for k, v in out.items() if v}


@cached
def flat():
    u = {}
    for i in reversed(range(5)):
        q = 5 - i
        v = {(i,): 1}
        for k in (2, 3):
            factor = Q(prod(q - 6 * j for j in range(k)), q * fac(k))
            for js in product(range(i + 1, 5), repeat=k):
                if sum(6 - j for j in js) == 6 - i:
                    t = {(): 1}
                    for j in js:
                        t = times(t, u[j])
                    v = plus(v, t, -factor)
        u[i] = v
    return u


@cached
def invden(weight):
    if weight == 0:
        return {(): 1}
    out = {}
    for j in range(1, 5):
        d = 6 - j
        if weight >= d:
            out = plus(out, times(flat()[j], invden(weight - d)), -j)
    return out


@cached
def field(a):
    out = {}
    for j, v in flat().items():
        z = {}
        for m, t in v.items():
            if a in m:
                k = m.index(a)
                key = m[:k] + m[k + 1:]
                z[key] = t * m.count(a)
        if z:
            out[j] = z
    return out


@cached
def cubic(abc):
    a, b, c = map(field, abc)
    z = {}
    for i, j, k in product(a, b, c):
        w = i + j + k - 4
        if w >= 0:
            z = plus(z, times(times(a[i], b[j]), times(c[k], invden(w))))
    return z


@cached
def primary(xs):
    n = len(xs)
    if n < 3 or sum(xs) != 6 * n - 14:
        return Q(0)
    rest = xs[3:]
    raw = cubic(xs[:3]).get(rest, 0) * prod(fac(k) for k in Counter(rest).values())
    return Q(raw, (-6) ** (n - 3))


def ppz(xs):
    n = len(xs)
    if n < 3 or sum(xs) != 6 * n - 14:
        return Q(0)
    m = {0: 1}
    for a in xs:
        z = Counter()
        for b, f in m.items():
            for h in range(abs(b - 4 + a), b + 4 - a + 1, 2):
                z[h] += f
        m = z
    return Q(m.get(0, 0) * fac(n - 3), 6 ** (n - 3))


def inputs():
    u = flat()
    need(u[2].get((4, 4)) == Q(3, 2), "flat2")
    need(u[1].get((3, 4)) == 2, "flat1")
    need(u[0] == {(0,): 1, (2, 4): 1, (3, 3): Q(1, 2), (4, 4, 4): Q(1, 3)}, "flat0")
    counts = []
    for n in range(3, 8):
        count = 0
        for xs in multis(range(5), n):
            if sum(xs) != 6 * n - 14:
                continue
            expected = ppz(xs)
            for ix in choose(range(n), 3):
                abc = tuple(xs[i] for i in ix)
                rest = tuple(x for i, x in enumerate(xs) if i not in ix)
                val = cubic(abc).get(rest, 0) * prod(fac(k) for k in Counter(rest).values())
                need(Q(val, (-6) ** (n - 3)) == expected, "residue")
            need(primary(xs) == expected, "primary")
            count += 1
        counts.append(count)
    need(primary((3, 3, 4, 4, 4, 4)) == Q(1, 36), "six-a")
    need(primary((2, 4, 4, 4, 4, 4)) == 0, "six-b")
    need(primary((4, 4, 4, 4, 4, 4, 4)) == Q(1, 54), "seven-a")
    return counts


def corr(xs):
    return trr(tuple(sorted(xs, reverse=True)))


@cached
def trr(xs):
    n = len(xs)
    if n < 3 or sum(a for d, a in xs) - 4 != 6 * (n - 3 - sum(d for d, a in xs)):
        return Q(0)
    if xs[0][0] == 0:
        return primary(tuple(sorted(a for d, a in xs)))
    d, a = xs[0]
    other = xs[3:]
    ans = Q(0)
    for mask in range(1, 1 << len(other)):
        left = [(d - 1, a)]
        right = list(xs[1:3])
        for j, v in enumerate(other):
            (left if mask & (1 << j) else right).append(v)
        cod = len(left) - 2 - sum(e for e, b in left)
        node = 6 * cod + 4 - sum(b for e, b in left)
        if 0 <= node <= 4:
            ans += corr(left + [(0, node)]) * corr(right + [(0, 4 - node)])
    return ans


def parts(c, a, b):
    return [x for x in multis(range(5), c + 3) if sum(x) == 6 * c + 4 - a - b]


def boundary(xs):
    m = len(xs) + 1
    A = B = Q(0)
    valid = 0
    visits = 0
    for mask in range(1 << len(xs)):
        visits += 1
        left = tuple(x for i, x in enumerate(xs) if mask & (1 << i))
        right = tuple(x for i, x in enumerate(xs) if not mask & (1 << i))
        k = len(left)
        if not (2 <= k <= m - 2):
            continue
        valid += 1
        node = 6 * (k + 1) - 14 - sum(left)
        if 0 <= node <= 4:
            v = primary(tuple(sorted(left + (node,)))) * primary(tuple(sorted(right + (4, 4 - node))))
            A += Q((k - 1) * (m - k - 1), m - 1) * v
            B += Q(k * (k - 1), m - 1) * v
    need(visits == (1 << len(xs)), "mask-visits")
    need(valid == (1 << len(xs)) - len(xs) - 2, "mask-count")
    return A, B


def rows():
    tab = []
    for c in range(7):
        for xs in parts(c, 4, 0):
            others = [(0, x) for x in xs]
            A = corr([(0, 4), (2, 0)] + others)
            B = corr([(1, 4), (1, 0)] + others)
            need(boundary(xs) == (A, B), "boundaries")
            need(B >= A, "negative-gap")
            tab.append((c, xs, A, B))
    need(len(parts(7, 4, 0)) == 0, "c7-vacuous-40")
    return tab


def tableline(row):
    c, xs, A, B = row
    return str(c) + " " + "".join(map(str, xs)) + " " + str(A) + " " + str(B)


def digest(s):
    return hashlib.sha256(s.encode("ascii")).hexdigest()


@cached
def splits(xs):
    z = Counter()
    for mask in range(1 << len(xs)):
        left = tuple(x for i, x in enumerate(xs) if mask & (1 << i))
        right = tuple(x for i, x in enumerate(xs) if not (mask & (1 << i)))
        z[left, right] += 1
    need(sum(z.values()) == 1 << len(xs), "all-subsets")
    return z


def average(d, a, e, b, xs):
    L = len(xs)
    acc = Q(0)
    for (ls, rs), mult in splits(xs).items():
        t = len(rs)
        if t < 2:
            continue
        for same in (0, 1):
            left = [(d - 1, a)] + [(0, j) for j in ls] + [(e, b)] * same
            if len(left) < 2:
                continue
            right = [(0, j) for j in rs] + [(e, b)] * (1 - same)
            cod = len(left) - 2 - sum(h for h, j in left)
            node = 6 * cod + 4 - sum(j for h, j in left)
            if 0 <= node <= 4:
                val = corr(left + [(0, node)]) * corr(right + [(0, 4 - node)])
                acc += t * (t - 1) * mult * val
    return Q(acc, L * (L - 1))


def scan():
    extended = []
    for c in range(9):
        for a, b in product(range(5), repeat=2):
            for xs in parts(c, a, b):
                others = [(0, x) for x in xs]
                A = corr([(0, a), (2, b)] + others)
                B = corr([(1, a), (1, b)] + others)
                need(B >= A, "full-transfer")
                need(A == average(2, b, 0, a, xs) and B == average(1, a, 1, b, xs), "averaged-trr")
                extended.append((c, a, b, xs, A, B))
    need(all(len(parts(9, a, b)) == 0 for a, b in product(range(5), repeat=2)), "c9-vacuous-all")
    return extended


def gate(stage):
    if stage == "i":
        need(inputs() == [4, 7, 5, 2, 1], "primary-shapes")
    elif stage == "w":
        w = rows()
        need(len(w) == 36, "unit-rows-36")
        need(digest(chr(10).join(map(tableline, w))) == "7c3d9ce5e1efcbfd1b45be7790105f100e9585fceafe3892f65a1537ddba5608", "row-transcript")
    elif stage == "z":
        Z = scan()
        need(len(Z) == 868, "all-orders")
        need(sum(1 << len(xs) for c, a, b, xs, A, B in Z) == 80408, "mask-census")
        need(digest(chr(10).join(str((c, a, b, xs, str(A), str(B))) for c, a, b, xs, A, B in Z)) == "6102fb095389636b5ab95d74776adfe88006c361842aa87c8e6040a0d7c2ff72", "all-transcript")
    else:
        raise ValueError("bad-stage")


MUTATIONS = [
    ["i", "5 - i", "6 - i"],
    ["i", "q - 6 * j", "q - 5 * j"],
    ["i", "in (2, 3)", "in (2,)"],
    ["i", "v = plus(v, t, -factor)", "v = plus(v, t, factor)"],
    ["i", "sum(6 - j for j in js) == 6 - i", "sum(6 - j for j in js) == 5 - i"],
    ["i", "weight == 0", "weight == 1"],
    ["i", "invden(weight - d)), -j", "invden(weight - d)), j"],
    ["i", "t * m.count(a)", "t"],
    ["i", "w = i + j + k - 4", "w = i + j + k - 3"],
    ["i", "if w >= 0:", "if w > 0:"],
    ["i", "(-6) ** (n - 3)", "6 ** (n - 3)"],
    ["i", "6 * n - 14", "6 * n - 13"],
    ["i", "t = times(t, u[j])", "t = plus(t, u[j])"],
    ["i", "m = {0: 1}", "m = {1: 1}"],
    ["i", "b + 4 - a + 1, 2", "b + 4 - a, 2"],
    ["i", "m.get(0, 0) * fac(n - 3)", "m.get(1, 0) * fac(n - 3)"],
    ["w", "range(1, 1 << len(other))", "range(2, 1 << len(other))"],
    ["w", "cod = len(left) - 2 - sum", "cod = len(left) - 1 - sum"],
    ["w", "node = 6 * cod + 4", "node = 6 * cod + 3"],
    ["w", "right + [(0, 4 - node)]", "right + [(0, node)]"],
    ["w", "sum(x) == 6 * c + 4 - a - b", "sum(x) == 6 * c + 3 - a - b"],
    ["w", "2 <= k <= m - 2", "2 < k <= m - 2"],
    ["w", "node = 6 * (k + 1) - 14", "node = 6 * (k + 1) - 13"],
    ["w", "(k - 1) * (m - k - 1)", "(k - 1) * (m - k)"],
    ["w", "Q(k * (k - 1), m - 1)", "Q(k * (k + 1), m - 1)"],
    ["w", "range(1 << len(xs))", "range(4, 1 << len(xs))"],
    ["z", "acc += t * (t - 1) * mult * val", "acc += t * t * mult * val"],
]


def mutation_tests(raw):
    prefix, marker, tail = raw.partition("MUTATIONS = ")
    env = dict(os.environ)
    env["PYTHONUTF8"] = "0"
    rejected = 0
    with tempfile.TemporaryDirectory() as p:
        for j, (stage, old, new) in enumerate(MUTATIONS):
            need(old in prefix and old != new, "bad-mutation-" + str(j))
            file = Path(p).joinpath("v" + str(j) + ".py")
            changed = prefix.replace(old, new, 1) + marker + tail
            file.write_bytes(changed.encode("ascii"))
            for opt in ([], ["-O"]):
                args = [sys.executable, "-B", "-S"] + opt + [str(file), "--probe", stage]
                v = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env, timeout=120)
                need(v.returncode == 3 and v.stdout.startswith(b"REJECT:") and not v.stderr, "mutation-" + str(j) + "-" + str(v.returncode))
                rejected += 1
    return rejected


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 3 and sys.argv[1] == "--probe":
        try:
            gate(sys.argv[2])
        except ValueError as exc:
            print("REJECT:" + str(exc))
            return 3
        return 0
    raw = Path(__file__).read_bytes()
    need(max(raw) < 128 and not set(raw).intersection((13, 47, 92)), "source-encoding")
    tree = ast.parse(raw.decode("ascii"))
    need(not any(isinstance(n, ast.Assert) for n in ast.walk(tree)), "static-check")
    if sys.argv[1:] == ["--tables"]:
        for r in rows():
            print(tableline(r))
        for c, a, b, xs, A, B in scan():
            print("extended", c, a, b, "".join(map(str, xs)), A, B)
        return 0
    need(len(sys.argv) == 1, "unknown-option")
    for stage in "iwz":
        gate(stage)
    kills = mutation_tests(raw.decode("ascii"))
    print("WITTEN_R6_E0_ALL_25_PAIRS_PASS 868 ordered-label rows; 80408 marked subsets per averaged transfer")
    print("UNIT_BOUNDARY_40_PASS 36 partitions; 2712 subset visits; 3 independent channels")
    print("SAITO_PPZ_PRIMARY_PASS 19 primary multisets at lengths 3 to 7; all seed triples")
    print("PHYSICAL_MUTANTS", len(MUTATIONS), "REJECTIONS", kills)
    return 0


if __name__ == "__main__":
    sys.exit(main())
