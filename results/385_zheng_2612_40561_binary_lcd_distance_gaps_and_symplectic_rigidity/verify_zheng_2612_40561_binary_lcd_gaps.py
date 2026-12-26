"""Exact checks for binary complementary-pair and LCD distance gaps."""

import ast
import itertools
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(ok, label):
    if not ok:
        raise ValueError(label)


def parity(x):
    return bin(x).count("1") % 2


def rank(vectors):
    pivots = {}
    for v in vectors:
        while v:
            i = v.bit_length() - 1
            if i not in pivots:
                pivots[i] = v
                break
            v ^= pivots[i]
    return len(pivots)


def moment(k, c):
    rows = [0] * k
    for v, a in c.items():
        if a % 2:
            for i in range(k):
                if v >> i & 1:
                    rows[i] ^= v
    return rows


def shifted(c, j):
    return {v << j: a for v, a in c.items()}


def combine(*parts):
    c = Counter()
    for d in parts:
        c.update(d)
    return {v: a for v, a in c.items() if a}


def clique(t, j):
    pts = [0] + [1 << i for i in range(t - 1)]
    signs = [-1 if i < j else 1 for i in range(t)]
    return {pts[i] ^ pts[h]: signs[i] * signs[h] for i, h in itertools.combinations(range(t), 2)}


def deficit(t, j):
    return ((t - 2 * j) ** 2 - t) // 2


def elementary(b):
    if b.isdigit():
        t = int(b)
        return t - 1, clique(t, 0)
    return {
        "N": (2, clique(3, 0)), "P": (2, clique(3, 1)),
        "A": (1, {1: -1}), "D": (1, {1: 1}),
        "U": (2, {1: 1, 2: -1}), "V": (3, {1: 1, 2: 1, 4: -1, 5: -1}),
    }[b]


def assemble(seq):
    used = 0
    c = {}
    for b in seq:
        size, part = elementary(b)
        c = combine(c, shifted(part, used))
        used += size
    return used, c


def project(v, m):
    out = 0
    while v:
        out ^= v & ((1 << m) - 1)
        v >>= m
    return out


def flat(k, r):
    return {v: 1 for v in range(1, 1 << k) if project(v, k - r) == 0}


def rho(j):
    return 0 if j <= 0 else (j + 3) // 4 + int(j % 8 == 4)


def griesmer(k, d):
    return sum((d + (1 << i) - 1) >> i for i in range(k))


@lru_cache(None)
def attainable(b):
    if b == 0:
        return frozenset([0])
    return frozenset(deficit(t, j) + h for t in range(3, b + 2, 2) for j in range(t // 2 + 1)
                     for h in attainable(b - t + 1))


def walsh(k, c):
    a = [0] * (1 << k)
    for v, val in c.items():
        a[v] = val
    step = 1
    while step < len(a):
        for i in range(0, len(a), 2 * step):
            for j in range(i, i + step):
                u, v = a[j], a[j + step]
                a[j], a[j + step] = u + v, u - v
        step *= 2
    return a


def losses(k, c):
    f = walsh(k, c)
    return [(f[0] - v) // 2 for v in f]


def expand_columns(k, c):
    for v in range(1, 1 << k):
        for _ in range(1 - c.get(v, 0)):
            yield v


def check_columns(k, c, n):
    need(all(0 < v < 1 << k and a <= 1 for v, a in c.items()), "invalid multiplicity")
    need((1 << k) - 1 - sum(c.values()) == n, "column length")
    gm = moment(k, c)
    need(rank(gm) == k, "Gram rank")
    basis = []
    for v in expand_columns(k, c):
        if rank(basis + [v]) > len(basis):
            basis.append(v)
        if len(basis) == k:
            break
    need(rank(basis) == k, "column rank")
    if k <= 11:
        cols = list(expand_columns(k, c))
        need(len(cols) == n and moment(k, Counter(cols)) == gm, "literal full matrix")
        rows = [sum(((v >> i) & 1) << p for p, v in enumerate(cols)) for i in range(k)]
        words = [0]
        for row in rows:
            words.extend([x ^ row for x in words])
        need(len(set(words)) == 1 << k, "distinct codewords")
        ls = losses(k, c)
        need(all(bin(w).count("1") == (1 << (k - 1)) - ls[x] for x, w in enumerate(words) if x),
             "direct full spectrum")


def check_lcp(k, r):
    n = (1 << k) - (1 << r)
    target = n // 2
    need(griesmer(k, target) == n and griesmer(k, target + 1) > n, "Griesmer endpoint")
    f = flat(k, r)
    need(len(f) == (1 << r) - 1 and not any(moment(k, f)), "flat dimension and moment")
    # Each restriction to U has multiplicity 2^(k-r) in the message space.
    hist = Counter({1 << (k - 1): (1 << (k - r)) - 1, target: (1 << k) - (1 << (k - r))})
    need(sum(hist.values()) == (1 << k) - 1 and min(hist) == target, "LCP weights")
    used = set()
    pairs = []
    for i in range(k):
        e = 1 << i
        for u in range(1, 1 << k):
            v = u ^ e
            if u < v and u not in f and v not in f and u not in used and v not in used:
                pairs.append((u, v))
                used.update((u, v))
                break
    diff = Counter(u ^ v for u, v in pairs)
    need(len(used) == 2 * k and moment(k, diff) == [1 << i for i in range(k)], "cross Gram identity")
    if k <= 10:
        cs = list(expand_columns(k, f))
        other = cs[:]
        for u, v in pairs:
            i, j = cs.index(u), cs.index(v)
            other[i], other[j] = other[j], other[i]
        cross = [0] * k
        for u, v in zip(cs, other):
            for i in range(k):
                if u >> i & 1:
                    cross[i] ^= v
        need(cross == [1 << i for i in range(k)], "literal cross Gram")
        need(Counter((1 << (k - 1)) - l for l in losses(k, f)[1:]) == hist, "literal LCP spectrum")


H = "NPPP"
ROWS = {
    (4, 6): (1, "VV"), (4, 7): (1, "NPPA"), (4, 8): (0, "5NDD"), (4, 9): (0, "5NNA"),
    (4, 10): (0, "NNNNN"), (4, 11): (0, "5NNDAA"), (4, 12): (0, "NNNNNDA"), (4, 13): (0, "PNNNNND"),
    (5, 7): (1, "NPPA"), (5, 8): (1, H), (5, 9): (1, "NPPAU"), (5, 10): (0, "75"),
    (5, 11): (1, H + "V"), (5, 12): (0, "75DA"), (5, 13): (0, "7NNND"), (5, 14): (0, "9PAAAA"),
    (5, 17): (0, "7PNNNNA"), (6, 9): (1, "NPPAU"), (7, 9): (1, "NPPAU"),
}
DSET = (12, 17, 29, 38, 49, 52, 79, 123, 152, 157, 169, 172, 215, 223, 230, 249)


def check_seed():
    c = dict.fromkeys(DSET, 1)
    ls = losses(8, c)
    need(moment(8, c) == [204, 252, 147, 3, 134, 66, 35, 23], "seed Gram")
    need(Counter(ls) == {0: 1, 2: 6, 4: 14, 6: 40, 8: 105, 10: 90}, "seed losses")
    for k, block, n, d in [(8, "", 239, 118), (9, "A", 496, 246), (10, "P", 1008, 502)]:
        cc = combine(c, shifted(assemble(block)[1], 8))
        check_columns(k, cc, n)
        need((1 << (k - 1)) - max(losses(k, cc)[1:]) == d, "seed lifts")


def smoke():
    need(shifted({1: 1}, 2) == {4: 1} and clique(3, 0) == {1: 1, 2: 1, 3: 1}, "column labels")
    need(parity(7) == 1 and rank([3, 3, 4]) == 2, "elimination")
    need(rho(4) == 2 and rho(8) == 2 and rho(0) == 0, "parity correction")
    need(project(17, 4) == 0 and len(flat(6, 4)) == 15, "flat projection")
    need(griesmer(9, 240) == 480 and griesmer(9, 241) > 480, "Griesmer baseline")
    need(deficit(9, 1) == 20 and len(clique(5, 0)) == 10, "clique equation")
    need(assemble("AP")[0] == 3 and sum(assemble("AP")[1].values()) == -2, "signed deficit")
    need(walsh(2, {1: 1, 2: -1}) == [0, -2, 2, 0], "Walsh transform")
    need(moment(2, {1: 1, 2: 1, 3: 1}) == [2, 1], "Gram moment")
    need(30 not in attainable(8) and 32 not in attainable(8) and 16 in attainable(8), "exception")
    dim, cc = assemble(H)
    need(dim == 8 and sum(cc.values()) == 0 and max(losses(8, cc)) == 2 and rank(moment(8, cc)) == 8,
         "period block")
    check_seed()
    check_lcp(6, 4)


def records():
    for (r, k), (prefix, seq) in ROWS.items():
        dim, c = assemble(seq)
        need(dim == k, "block dimension")
        c = combine(c, flat(k, r) if prefix else {})
        n = (1 << k) - (1 << r)
        check_columns(k, c, n)
        ls = losses(k, c)
        gap = rho(k - 2) + int(k == 9 and r >= 5)
        need((1 << (k - 1)) - max(ls[1:]) == n // 2 - gap, "base optimum")
        check_lcp(k, r)
        yield r, k, c, ls


def low_supports():
    # Exhaust all 2^15 candidate supports in dimension four. Signs are immaterial for support closure.
    k = 4
    active = set()
    rows = [0] * k
    counts = Counter()
    for index in range(1, 1 << 15):
        v = (index & -index).bit_length()
        active.symmetric_difference_update([v])
        for i in range(k):
            if v >> i & 1:
                rows[i] ^= v
        if any(row >> i & 1 for i, row in enumerate(rows)) or rank(rows) != k:
            continue
        inverse = {sum(parity(row & w) << i for i, row in enumerate(rows)): w for w in range(1 << k)}
        if not all((x ^ y) in active for x in active for y in active if parity(inverse[x] & y)):
            continue
        counts[len(active)] += 1
    return counts


def general_checks():
    need(low_supports() == {6: 280, 10: 168}, "all four-dimensional supports")
    for b in range(2, 19, 2):
        e = attainable(b)
        need(max(e) == b * (b + 1) // 2 and all((v + b // 2) % 4 == 0 for v in e), "endpoint set")
        for j in range(b // 2 + 1):
            t = b + 1
            c = clique(t, j)
            need(rank(moment(b, c)) == b and sum(c.values()) == deficit(t, j), "clique rank and deficit")
            # Multiplicities of signs agree up to simultaneous negation, using vertex zero as anchor.
            from math import comb
            vals = Counter()
            for h in range(t + 1):
                vals[((t - 2 * h) ** 2 - t) // 2] += comb(t, h)
            need(all(v % 2 == 0 for v in vals.values()) and sum(vals.values()) == 2 << b, "sign count")
            need(min(vals) == -(b // 2), "minimum character value")
            if b <= 10:
                need(Counter(walsh(b, c)) == {x: v // 2 for x, v in vals.items()}, "signed clique spectrum")
    for k in range(6, 257):
        need(rho(k + 6) == rho(k - 2) + 2, "period recurrence")
    for r, want in [(4, [9]), (5, [9, 10, 12, 13, 17, 18, 20])]:
        amb = [k for k in range(r + 2, 2 * (1 << r))
               if (1 << r) - 1 > 3 * k // 2 and rho(k) != rho(k - 2)]
        need(amb == want, "theorem interval")
    for r, k, c, ls in records():
        if (r, k) in ((4, 6), (5, 7), (5, 8), (5, 10), (5, 12)):
            dim, h = assemble(H)
            cc = combine(c, shifted(h, k))
            n = (1 << (k + dim)) - (1 << r)
            check_columns(k + dim, cc, n)
            # These nested loops assign a weight to every full message, not a random sample.
            hh = losses(dim, h)
            d = (1 << (k + dim - 1)) - max(v + w for i, v in enumerate(ls)
                                            for j, w in enumerate(hh) if i or j)
            need(d == n // 2 - rho(k + dim - 2), "period lifted optimum")
    # Check the rigidity identity on actual coefficient arrays.
    for blocks in ("3", "5", "7", "PN", "5NP", "PPPP"):
        b, c = assemble(blocks)
        mat = moment(b, c)
        ident = [1 << j for j in range(b)]
        prod = [0] * b
        for i in range(b):
            for j in range(b):
                prod[i] ^= mat[j] if mat[i] >> j & 1 else 0
        need(prod == ident, "involutory block matrix")
        for v, sign in c.items():
            bv = sum(parity(row & v) << i for i, row in enumerate(mat))
            for w in range(1 << b):
                if parity(bv & w):
                    need(c.get(w ^ v, 0) == sign * c.get(w, 0), "signed transvection")


def style(data):
    data.decode("ascii")
    need(data.endswith(b"\n") and b"\r" not in data and not data.startswith(b"#!"), "source encoding")
    need(max(map(len, data.splitlines())) <= 115, "source width")
    need(("fl" + "oat").encode("ascii") not in data, "forbidden numeric type")
    tree = ast.parse(data)
    need(not any(isinstance(n, (ast.Assert, ast.Div)) for n in ast.walk(tree)), "forbidden syntax")
    need(not any(isinstance(n, ast.Constant) and type(n.value).__name__ == "fl" + "oat" for n in ast.walk(tree)),
         "literal numeric type")


MUTATIONS = [
    ('count("1") % 2', 'count("1") % 3'),
    ("return len(pivots)", "return len(pivots) + 1"),
    ("if a % 2:", "if a % 2 == 0:"),
    ("v << j: a", "v << (j + 1): a"),
    ("pts[i] ^ pts[h]:", "pts[i] | pts[h] ^ 1:"),
    ("(t - 2 * j) ** 2 - t", "(t - 2 * j) ** 2 + t"),
    ('"A": (1, {1: -1})', '"A": (1, {1: 1})'),
    ("out ^= v &", "out |= v &"),
    ("j % 8 == 4", "j % 8 == 5"),
    ("- 1) >> i for i in range(k)", "- 2) >> i for i in range(k)"),
    ("u + v, u - v", "u - v, u + v"),
    ('H = "NPPP"', 'H = "NNPP"'),
    ("12, 17, 29, 38", "13, 17, 29, 38"),
    ("diff = Counter(u ^ v", "diff = Counter(u | v"),
    ("attainable(b - t + 1)", "attainable(0)"),
]


def mutate(data):
    with tempfile.TemporaryDirectory() as temp:
        for i, (needle, repl) in enumerate(MUTATIONS):
            src = data.decode("ascii")
            # Do not replace the text of the mutation catalogue itself.
            code, rest = src.split("\nMUTATIONS = ", 1)
            need(needle in code, "mutation site")
            altered = code.replace(needle, repl, 1) + "\nMUTATIONS = " + rest
            p = pathlib.Path(temp).joinpath("altered_%02d.py" % i)
            style(altered.encode("ascii"))
            p.write_bytes(altered.encode("ascii"))
            for flags in ([], ["-O"]):
                out = subprocess.run([sys.executable, "-B", "-S"] + flags + [str(p)],
                                     stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
                need(out.returncode != 0 and b"ValueError:" in out.stderr and not out.stdout,
                     "surviving or nonsemantic mutation %s" % i)


def main():
    need(sys.argv[1:] in ([], ["--mutate"]), "usage")
    data = pathlib.Path(__file__).read_bytes()
    style(data)
    smoke()
    general_checks()
    if sys.argv[1:]:
        mutate(data)
    print("Index 16: all k >= 6 attain rho(k-2).")
    print("Index 32: all k >= 7 attain rho(k-2), except k=9 with gap 3.")
    print("LCD [496,9,246], [480,9,237], [1008,10,502]; clique criterion and period checks passed.")


if __name__ == "__main__":
    main()
