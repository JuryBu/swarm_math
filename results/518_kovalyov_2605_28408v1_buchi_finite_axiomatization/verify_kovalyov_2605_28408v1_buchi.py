"""Finite checks accompanying the bounded-run and finite-cascade arguments."""
import itertools as it
import math
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failed(Exception):
    pass


def ck(ok, label):
    if not ok:
        raise Failed(label)


def digs(x, k, n):
    return [(x // k**j) % k for j in range(n)]  # m01


def value(w, k):
    return sum(a * k**j for j, a in enumerate(w))  # m02


def changes(w):
    return sum(a != b for a, b in zip(w, w[1:]))  # m03


def calc(x, y, k, n, sub):
    out = []
    carry = 0
    for a, b in zip(digs(x, k, n), digs(y, k, n)):
        z = a - b - carry if sub else a + b + carry  # m04
        out.append(z % k)  # m05
        carry = int(z < 0) if sub else z // k  # m06
    return out, carry


def divpass(w, k, m):
    rem = 0
    out = []
    for a in reversed(w):  # m07
        t = k * rem + a  # m08
        out.append(t // m)  # m09
        rem = t % m  # m10
    return list(reversed(out)), rem


def arith():
    checks = 0
    for k in range(2, 8):
        for x in range(22):
            for y in range(17):
                n = 8
                dx, dy = digs(x, k, n), digs(y, k, n)
                ck(value(dx, k) == x, "digit inverse")
                for sub in (False, True):
                    w, carry = calc(x, y, k, n, sub)
                    target = x - y if sub else x + y
                    ck(value(w, k) + (-1 if sub else 1) * carry * k**n == target, "carry")
                    ck(changes(w) <= 2 * (changes(dx) + changes(dy)) + 1, "run bound")
                    checks += 1
        for n in range(1, 17):
            a = k**(2 * n) - 1  # m11
            q, r = divpass(digs(a, k, 2 * n), k, k + 1)
            ck(r == 0 and q == [k - 1, 0] * n, "alternating missing witness")
            ck(changes(q) == 2 * n - 1, "unbounded changes")
            ck(value(q, k) * (k + 1) == a, "unique quotient")
        for m in range(2, 14):
            for x in range(72):
                z, r = divpass(digs(x, k, 9), k, m)
                ck((value(z, k), r) == divmod(x, m), "long division")
    return checks


def letter(st, a, b):
    flag = a ^ b  # m12
    if st[0] != -1 and st[0] != flag:
        return None
    return flag, a  # m13


def bimachine(w):
    states = [(-1, -1)] + list(it.product(range(2), repeat=2))
    acc = {(-1, -1), (0, 0), (1, 1)}
    left = [{(-1, -1)}]
    for a in w:
        left.append({p for q in left[-1] for b in (0, 1) for p in [letter(q, a, b)] if p is not None})
    right = [set() for _ in range(len(w) + 1)]
    right[-1] = acc  # m14
    for i in range(len(w) - 1, -1, -1):
        right[i] = {q for q in states if any(letter(q, w[i], b) in right[i + 1] for b in (0, 1))}
    res = []
    for i, a in enumerate(w):
        cand = [b for b in (0, 1) if any(letter(q, a, b) in right[i + 1] for q in left[i])]  # m15
        ck(len(cand) == 1, "unique digit with suffix lookahead")
        res.append(cand[0])
    return res


def unary(k, p):
    r = 1
    while pow(k, r, p) != 1:
        r += 1
    block = [1] + [0] * (r - 1)  # m16
    for n in range(3 * p + 1):
        ck(value(block * n, k) % p == n % p, "cyclic quotient")


def cmp(g, h):
    return tuple(h[i] for i in g)  # m17


def inv(g):
    return tuple(g.index(i) for i in range(len(g)))  # m18


def even(g):
    return sum(x > y for i, x in enumerate(g) for y in g[i + 1:]) % 2 == 0  # m19


def table(gs, word):
    e = tuple(range(len(gs[0])))
    masks = dict.fromkeys(gs, 0)
    xi = dict.fromkeys(gs, 0)
    masks[e] = 1  # m20
    q = e
    for j, h in enumerate(word):
        xi[h] |= 1 << j  # m21
        q = cmp(q, h)
        masks[q] |= 1 << (j + 1)  # m22
    rhs = dict.fromkeys(gs, 0)
    rhs[e] = 1
    for h in set(word):
        for g in gs:
            rhs[cmp(g, h)] |= (masks[g] & xi[h]) << 1  # m23
    ck(rhs == masks, "fixed-point run equation")
    ck(bool(masks[e] & (1 << len(word))) == (q == e), "last state")
    ck(sum(bin(m).count("1") for m in masks.values())
       == len(word) + 1, "partition")
    return q


def group():
    gs = [a for a in it.permutations(range(5)) if even(a)]
    ck(len(gs) == 60, "group order")
    e = tuple(range(5))
    unseen = set(gs)
    sizes = []
    while unseen:
        g = min(unseen)
        cl = {cmp(cmp(inv(h), g), h) for h in gs}  # m24
        ck(cl <= unseen and g in cl, "conjugacy class")
        unseen -= cl
        sizes.append(len(cl))
    ck(sorted(sizes) == [1, 12, 12, 15, 20], "class equation")
    nonid = [12, 12, 15, 20]
    for l in range(1, 4):
        ck(all(60 % (1 + sum(s)) for s in it.combinations(nonid, l)), "normal subgroup order")
    a, b = (1, 2, 0, 3, 4), (1, 2, 3, 4, 0)
    ck(cmp(a, b) != cmp(b, a), "noncommutative")
    ck(cmp(a, b) == tuple(b[a[i]] for i in range(5)), "ordered product")
    for n in range(5):
        for w in it.product((a, b, inv(a)), repeat=n):
            g = table(gs, w)
            ck(table(gs, w + (inv(g),)) == e, "distinguishing suffix")


def affine():
    checks = 0
    for m in range(2, 12):
        maps = [(a, b) for a in range(m) for b in range(m)]
        for a, b in maps:
            f = [(a * x + b) % m for x in range(m)]  # m25
            if any(f[f[x]] != f[x] for x in range(m)):
                continue
            d = math.gcd(a, m)
            domain = set(f)
            ck(domain == {(b + d * i) % m for i in range(m // d)}, "idempotent coset")
            for c, h in maps:
                image = {(c * x + h) % m for x in domain}  # m26
                if image == domain:
                    ck(math.gcd(c, len(domain)) == 1, "unit slope on local group")
                    checks += 1
    ck(checks == 1003, "local group coverage")
    return checks


def run():
    na = arith()
    for n in range(8):
        for w in it.product((0, 1), repeat=n):
            oracle = [a ^ w[-1] for a in w]
            ck(bimachine(w) == oracle, "nonsequential graph")
    for p in (3, 5, 7, 11, 13):
        for k in range(2, 8):
            if k % p:
                unary(k, p)
    group()
    nf = affine()
    print("PASS pairs=%d lookahead_words=255 affine_bijections=%d A5_classes=1,12,12,15,20" % (na, nf))


# Index selects a physical marked source line, not a mock parameter.
EDITS = [
    ("% k", "% (k + 1)"), ("a * k**j", "a * (k + 1)**j"),
    ("a != b", "a == b"), ("a - b - carry", "a - b + carry"),
    ("z % k", "z % (k + 1)"), ("int(z < 0)", "int(z <= 0)"),
    ("reversed(w)", "w"), ("k * rem + a", "rem + k * a"),
    ("t // m", "t % m"), ("t % m", "t // m"),
    (" - 1", " + 1"), ("a ^ b", "a & b"),
    ("flag, a", "flag, b"), ("= acc", "= {(0, 0)}"),
    ("right[i + 1]", "right[-1]"), ("[1]", "[0]"),
    ("h[i] for i in g", "g[i] for i in h"),
    ("g.index(i)", "g[i]"), ("% 2 == 0", "% 2 != 0"),
    ("= 1", "= 0"), ("1 << j", "1 << (j + 1)"),
    ("(j + 1)", "j"), ("& xi[h]", "| xi[h]"),
    ("cmp(inv(h), g)", "cmp(h, g)"), ("a * x + b", "a * x"),
    ("c * x + h", "h"),
]


def relmul(left, right, q):
    out = []
    for row in left:
        z = 0
        for i in range(q):
            if row & (1 << i):
                z |= right[i]
        out.append(z)
    return tuple(out)


def structure():
    q = 3
    eye = (1, 2, 4)
    total = 0
    for relation in it.product(range(1 << q), repeat=q):
        seen = {}
        cur = eye
        while cur not in seen:
            seen[cur] = len(seen)
            cur = relmul(cur, relation, q)
        period = len(seen) - seen[cur]
        ck(math.factorial(q) % period == 0, "all binary-relation periods")
        total += 1
    w = []
    state = (0, 0)
    for n in range(9):
        w.append(state)
        lo, hi = state
        state = (1 - lo, hi ^ lo)
    ck(w[:4] == w[4:8] and len(set(w[:4])) == 4 and w[8] == w[0], "two parity cascade")
    # Wreath product C2^X by the full two-point transformation monoid.
    pairs = list(it.product((0, 1), repeat=2))
    wr = list(it.product(pairs, pairs))

    def mul(a, b):
        f, t = a
        h, u = b
        return tuple(f[x] ^ h[t[x]] for x in range(2)), tuple(u[t[x]] for x in range(2))

    ck(all(mul(mul(a, b), c) == mul(a, mul(b, c)) for a in wr for b in wr for c in wr), "wreath law")
    locals_seen = 0
    for e in wr:
        if mul(e, e) != e:
            continue
        local = {mul(mul(e, a), e) for a in wr}
        units = {a for a in local if any(mul(a, b) == e == mul(b, a) for b in local)}
        ker = [a for a in units if a[1] == e[1]]
        ix = [i for i in range(2) if e[1][i] == i]
        ck(len({tuple(f[i] for i in ix) for f, _ in ker}) == len(ker), "local kernel injects")
        locals_seen += 1
    ck(locals_seen > 1, "nonglobal idempotent tested")
    print("PASS binary_relations=%d wreath_states=%d idempotents=%d" % (total, len(wr), locals_seen))


def mutants():
    source = Path(__file__).read_bytes().decode("ascii").splitlines(True)
    with tempfile.TemporaryDirectory() as d:
        path = Path(d).joinpath("variant.py")
        for j, (old, new) in enumerate(EDITS, 1):
            tag = "# m%02d" % j
            ids = [i for i, v in enumerate(source) if v.rstrip().endswith(tag)]
            ck(len(ids) == 1 and source[ids[0]].count(old) == 1, "mutation location " + tag)
            copy = source[:]
            copy[ids[0]] = copy[ids[0]].replace(old, new)
            path.write_bytes("".join(copy).encode("ascii"))
            for flags in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + flags + [str(path)]
                r = subprocess.run(cmd, capture_output=True, timeout=180)
                ck(r.returncode == 1 and r.stdout.startswith(b"REJECT ") and not r.stderr, "survival " + tag)
    print("PASS physical_mutants=%d modes=2" % len(EDITS))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutants"]:
            mutants()
        elif sys.argv[1:] == ["--structure"]:
            structure()
        elif not sys.argv[1:]:
            run()
        else:
            raise Failed("unknown invocation")
    except Failed as err:
        print("REJECT " + str(err))
        sys.exit(1)
