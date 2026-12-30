"""Integer checks for quotient obstructions, not an isomorphism oracle."""
import itertools
import math
import os
import re
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def ck(value):
    if not value:
        raise SystemExit(91)


def units(r):
    return tuple(x for x in range(1, r) if math.gcd(x, r) == 1)


def normal(r, w):
    c = pow(w[0], -1, r)
    return tuple(c * x % r for x in w)


def letter(r, w):
    a, b, c, d = normal(r, w)
    if len({a, b, c, d}) == 4:
        return "0"
    if a != d:
        return "?"
    pair = {b, c}
    if pair == ({2, 3} if r == 5 else {3, 7}):
        return "1"
    if r == 5 and pair == {3, 4}:
        return "2"
    if r == 5 and pair == {2, 4}:
        return "3"
    return "?"


def word(r, w):
    return "".join(letter(r, w[j:j + 4]) for j in range(len(w) - 3))


def language(w):
    return re.fullmatch(r"0*|0*1|0*(10(00)*)*0*|0*20*|0*30*", w) is not None


def alternatives(r, w):
    us = units(r)
    pool = [(1,) + tail for tail in itertools.product(us, repeat=2)]
    for ch in w:
        pool = [v + (x,) for v in pool for x in us if letter(r, v[-3:] + (x,)) == ch]
    return sorted(pool)


def edges(r, w):
    row = {}
    for i, m in enumerate(w):
        for s in range(r):
            row[i, s] = {(j, (s + m) % r) for j in range(i, len(w))}
    return row


def graph_check(r, w):
    g = edges(r, w)
    n = len(w)
    ck(len(g) == r * n)
    ck(sum(map(len, g.values())) == r * n * (n + 1) // 2)
    for (a, t) in g:
        reached = {(a, t)}
        stack = list(reached)
        while stack:
            v = stack.pop()
            new = g[v] - reached
            reached.update(new)
            stack.extend(new)
        ck(reached == {(j, x) for j in range(a, n) for x in range(r)})
    # SCC unions are all candidates for hereditary sets. Check saturation separately.
    good = []
    for bits in itertools.product((0, 1), repeat=n):
        h = {v for v in g if bits[v[0]]}
        if all((g[v] <= h) == (v in h) for v in g):
            good.append(bits)
    ck(len(good) == n + 1)
    ck(all(tuple(sorted(x)) == x for x in good))
    left = {v: {u for u in nbr if u[0] < n - 1} for v, nbr in g.items() if v[0] < n - 1}
    ck(left == edges(r, w[:-1]))


def path_dp(r, w):
    # Unwrap each level cycle at its distinguished zero. Only the last level accepts a return.
    n = len(w)
    st = [[[0] * r for _ in range(r)] for _ in w]
    st[0][0][0] = 1
    for i, m in enumerate(w):
        for step in range(0 if i == 0 else 1, r):
            p = step * m % r
            nxt = (p + m) % r
            v = st[i][p]
            extended = v[-1:] + v[:-1]
            for j in range(i, n):
                if nxt == 0 and j != n - 1:
                    continue
                st[j][nxt] = [x + y for x, y in zip(st[j][nxt], extended)]
    return tuple(st[-1][0])


def formula(r, w):
    m, b, n = w
    direct = [0] * r
    triple = [0] * r
    for x in range(r):
        z = (-m * (x + 1) * pow(n, -1, r)) % r
        direct[(x + 1 + z) % r] += 1
        for t in range(r):
            u = (-m * (x + 1) * pow(b, -1, r)) % r
            v = (-n * t * pow(b, -1, r) - 1) % r
            if u + v >= r:
                triple[(x + t + (u + v) % r + 2) % r] += 1
    return tuple(x + y for x, y in zip(direct, triple))


def shift(w, col):
    r = 5
    old = [0] * r
    out = []
    for i, m in enumerate(w):
        part = col[i * r:(i + 1) * r]
        out.extend(part[(j + m) % r] - old[(j + m) % r] for j in range(r))
        old = [u + v for u, v in zip(old, part)]
    return out


def signature(w):
    # Basis B**j e_(b,0), 0<=j<5. Each diagonal is a permutation; solve by blocks.
    r = 5
    s = len(w)
    cols = []
    nextcols = []
    for b in range(s):
        v = [0] * (r * s)
        v[b * r] = 1
        for _ in range(r):
            cols.append(v)
            v = shift(w, v)
        nextcols.append(v)
    result = []
    for b, v in enumerate(nextcols):
        for i in range(b, s):
            h = i * r
            loc = [c[h:h + r].index(1) for c in cols[h:h + r]]
            xs = [v[h + j] for j in loc]
            result.extend(xs)
            for j, x in enumerate(xs):
                if x:
                    for a in range(h + r, r * s):
                        v[a] -= x * cols[h + j][a]
    return tuple(result)


EXPECTED = {
    2: (2, 3, "low"),
    3: (11, 15, "low"),
    4: (56, 18, "0 1 2 3"),
    5: (245, 21, "00 01 02 03 10 20 30"),
    6: (1011, 23, "000 001 002 003 010 020 030 100 101"),
    7: (4081, 25, "0000 0001 0002 0003 0010 0020 0030 0100 0101 1000 1010"),
}


def census():
    for s, (ngrp, npair, labels) in EXPECTED.items():
        groups = defaultdict(list)
        for v in itertools.product(units(5), repeat=s - 1):
            w = (1,) + v
            groups[signature(w)].append(w)
        pairs = sum(len(g) * (len(g) - 1) // 2 for g in groups.values())
        ck((len(groups), pairs) == (ngrp, npair))
        non = [g for g in groups.values() if len(g) > 1]
        ck(all(all(a != b for a, b in zip(w, w[1:])) for g in non for w in g))
        if labels == "low":
            ck(4 * sum(map(len, non)) == (12 if s == 2 else 24))
            continue
        byword = Counter()
        for g in non:
            keys = {word(5, w) for w in g}
            ck(len(keys) == 1)
            byword[keys.pop()] += 4 * len(g)
        ck(set(byword) == set(labels.split()))
        ck(all(v == (24 if set(k) == {"0"} else 8) for k, v in byword.items()))


def core():
    ck(units(5) == (1, 2, 3, 4) and units(8) == (1, 3, 5, 7))
    ck(normal(5, (4, 2, 3, 4)) == (1, 3, 2, 1))
    ck(normal(5, (2, 1, 3, 2)) == (1, 3, 4, 1))
    ck([letter(5, t) for t in [(1, 4, 3, 2), (4, 2, 3, 4), (1, 3, 4, 1), (1, 4, 2, 1)]] == list("0123"))
    ck(all(language(w) for w in ("", "000", "01", "1010", "001000100", "0200", "0030")))
    ck(not any(language(w) for w in ("11", "101", "0101", "10010", "202", "32")))
    for r, p, q in ((5, "1231432", "1321423"), (8, "1371573", "1731537")):
        a, b = tuple(map(int, p)), tuple(map(int, q))
        ck(alternatives(r, "1010") == [a, b])
        ck(alternatives(r, "101") == [a[:-1], b[:-1]])
        ck(len(alternatives(r, "0000")) * len(units(r)) == 24)
        ck(word(r, a) == "1010" and word(r, b[:-1]) == "101")
        ck(normal(r, a[:-1]) != normal(r, b[:-1]))
        graph_check(r, a)
        graph_check(r, b)
    ck(sum(path_dp(5, (1, 2, 3, 4))) == 45)
    ck(sum(path_dp(5, (1, 2, 4, 3))) == 40)
    x, y = (1, 2, 8), (1, 2, 11)
    hx = (7, 9, 8) * 5
    hy = (9, 7, 7, 7, 10, 10, 5, 8, 8, 8, 11, 6, 6, 9, 9)
    for w, h in ((x, hx), (y, hy)):
        ck(all(t in units(15) for t in w) and len(set(w)) == 3)
        ck(tuple(math.gcd(a - b, 15) for a, b in zip(w, w[1:])) == (1, 3))
        ck(path_dp(15, w) == formula(15, w) == h)
        ck(sum(h) == 120)
    ck(hx[0] != hy[0])
    ck(signature((1, 2, 3, 1)) == signature((1, 3, 2, 1)))
    ck(signature((1, 2, 3)) != signature((1, 2, 1)))
    ck(signature((1, 2, 3))[:10] == (1, 0, 0, 0, 0, -1, -1, -1, -1, -1))
    ck(signature((1, 2, 3))[10:15] == (-1,) * 5)
    ck(signature((1, 3, 4, 1, 2, 3)) != signature((1, 4, 3, 1, 2, 4)))


# Each replacement is applied to one executable source line above, never to test expectations.
MUT = [
    ("math.gcd(x, r) == 1", "math.gcd(x, r) != 1"),
    ("c = pow(w[0], -1, r)", "c = w[0] % r"),
    ("c * x % r", "(c * x + 1) % r"),
    ("len({a, b, c, d}) == 4", "len({a, b, c, d}) == 3"),
    ("if a != d:", "if a == d:"),
    ("pair = {b, c}", "pair = {a, c}"),
    ("pair == {3, 4}", "pair == {2, 4}"),
    ("pair == {2, 4}", "pair == {2, 3}"),
    ("0*(10(00)*)*0*", "0*(10(00)*)0*"),
    ("0*20*|0*30*", "0*20*|0*31*"),
    ("len(w) - 3", "len(w) - 4"),
    ("v[-3:] + (x,)", "v[:3] + (x,)"),
    ("(s + m) % r", "(s + m + 1) % r"),
    ("range(i, len(w))", "range(0, len(w))"),
    ("st[0][0][0] = 1", "st[0][0][1] = 1"),
    ("p = step * m % r", "p = step % r"),
    ("nxt = (p + m) % r", "nxt = (p + 1) % r"),
    ("v[-1:] + v[:-1]", "v[1:] + v[:1]"),
    ("j != n - 1", "j == n - 1"),
    ("direct[(x + 1 + z) % r]", "direct[(x + z) % r]"),
    ("-n * t * pow(b, -1, r) - 1", "-n * t * pow(b, -1, r)"),
    ("if u + v >= r:", "if u + v > r:"),
    ("(u + v) % r + 2", "(u + v) % r + 1"),
    ("- old[(j + m) % r]", "+ old[(j + m) % r]"),
    ("old = [u + v", "old = [u - v"),
    ("v[a] -= x * cols", "v[a] += x * cols"),
]


def mutate():
    head, tail = Path(__file__).read_text(encoding="ascii").split("# Each replacement", 1)
    flags = [sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize]
    cmd = [sys.executable]
    if flags[0]:
        cmd.append("-B")
    if flags[1]:
        cmd.append("-S")
    cmd.extend(["-O"] * flags[2])
    passed = 0
    with tempfile.TemporaryDirectory() as td:
        p = Path(td).joinpath("variant.py")
        for a, b in MUT:
            ck(head.count(a) == 1)
            p.write_bytes((head.replace(a, b) + "# Each replacement" + tail).encode("ascii"))
            args = cmd + [str(p), "--child"] + list(map(str, map(int, flags)))
            proc = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            if (proc.returncode, proc.stdout, proc.stderr) != (91, b"", b""):
                raise RuntimeError(("mutation not cleanly killed", a, proc.returncode, proc.stderr))
            passed += 1
    print("Physical one-line mathematical mutants killed: %d/%d" % (passed, len(MUT)))


if __name__ == "__main__":
    if sys.argv[1:2] == ["--child"]:
        actual = [int(sys.flags.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize]
        if list(map(int, sys.argv[2:])) != actual:
            raise SystemExit(88)
        core()
    elif sys.argv[1:] == ["--mutate"]:
        core()
        mutate()
    elif not sys.argv[1:]:
        core()
        census()
        print("Literal 7.4 and same-modulus 7.5: 1010 accepted / forced non-scalar prefix 101 rejected.")
        print("7.2: r=15 d=5 (VI) holds; (V) fails, multiplicities 7 vs 9. 7.6 not tested.")
        print("Pinned B shortcut census, d=3,5,7,9,11,13: normalized pair counts 3,15,18,21,23,25.")
    else:
        raise SystemExit(2)
