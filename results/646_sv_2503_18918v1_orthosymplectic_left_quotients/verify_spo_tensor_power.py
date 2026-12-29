"""Exact super-PBW left-quotient checks. Run without arguments, or with --mutate."""
import itertools
import math
import subprocess
import sys
import tempfile
from collections import Counter
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(test, label):
    if not test:
        raise ValueError(label)


def clean(row):
    return {k: v for k, v in row.items() if v}


def add(row, other, scalar):
    for k, v in other.items():
        row[k] = row.get(k, 0) + scalar * v


def beta(a, b):
    if a == b == 0:
        return 1
    if a % 2 == 1 and b == a + 1:
        return 1
    if b % 2 == 1 and a == b + 1:
        return -1
    return 0


def inv(a, b):
    return beta(b, a)


class PBW:
    def __init__(self, m, n, shifted):
        self.m, self.n, self.s = m, n, shifted
        self.r = 2 * m + 1
        self.v = n * self.r
        self.cent = {}
        for i in range(n):
            for j in range(i + int(shifted), n):
                self.cent[i, j] = self.v + len(self.cent)
        self.size = self.v + len(self.cent)

    def odd(self, a):
        return a < self.v and ((a % self.r == 0) != self.s)

    def br(self, a, b):
        if max(a, b) >= self.v:
            return {}
        i, u = divmod(a, self.r)
        j, w = divmod(b, self.r)
        factor = 2 * beta(u, w)
        if not factor or (self.s and i == j):
            return {}
        sign = -1 if self.s and i > j else 1
        return {(self.cent[min(i, j), max(i, j)],): sign * factor}

    @lru_cache(None)
    def nf(self, word):
        for k, (a, b) in enumerate(zip(word, word[1:])):
            repeat = a == b and self.odd(a)
            if a < b or (a == b and not repeat):
                continue
            pre, post = word[:k], word[k + 2:]
            out = {}
            if not repeat:
                phase = -1 if self.odd(a) and self.odd(b) else 1
                add(out, self.nf(pre + (b, a) + post), phase)
            for middle, c in self.br(a, b).items():
                add(out, self.nf(pre + middle + post), c // 2 if repeat else c)
            return clean(out)
        return {word: 1}

    @lru_cache(None)
    def basis(self, degree, start=0):
        if degree == 0:
            return ((),)
        out = []
        for a in range(start, self.size):
            left = degree - (1 if a < self.v else 2)
            if left >= 0:
                for tail in self.basis(left, a + int(self.odd(a))):
                    out.append((a,) + tail)
        return tuple(out)

    def relations(self):
        for i in range(self.n):
            for j in range(i + int(not self.s), self.n):
                rel = {}
                for a in range(self.r):
                    for b in range(self.r):
                        c = inv(a, b)
                        if c:
                            v = self.r
                            add(rel, self.nf((i * v + a, j * v + b)), c)
                            add(rel, self.nf((j * v + a, i * v + b)), c if self.s else -c)
                yield clean(rel)

    def weight(self, word):
        w = [0] * self.m
        par = 0
        for a in word:
            par ^= int(self.odd(a))
            if a < self.v:
                k = a % self.r
                if k:
                    w[(k - 1) // 2] += 1 if k % 2 else -1
        return tuple(w), par

    def expand_left(self, pre, rel):
        row = {}
        for word, c in rel.items():
            add(row, self.nf(pre + word), c)
        return clean(row)

    def quotient(self, d):
        mon = self.basis(d)
        hist = Counter(self.weight(w) for w in mon)
        piv = {}
        for rel in self.relations() if d >= 2 else ():
            for pre in self.basis(d - 2):
                row = self.expand_left(pre, rel)
                while row:
                    k = min(row)
                    if k not in piv:
                        piv[k] = row
                        hist[self.weight(k)] -= 1
                        break
                    a, b = piv[k][k], row[k]
                    row = {x: a * y for x, y in row.items()}
                    add(row, piv[k], -b)
                    row = clean(row)
                    g = math.gcd(*row.values()) if row else 1
                    if g > 1:
                        row = {x: y // g for x, y in row.items()}
        return +hist

    def verify_lie(self):
        for a, b in itertools.product(range(self.size), repeat=2):
            phase = -1 if self.odd(a) and self.odd(b) else 1
            row = dict(self.nf((a, b)))
            add(row, self.nf((b, a)), -phase)
            check(clean(row) == self.br(a, b), "enveloping")
            for (z,) in self.br(a, b):
                check(z >= self.v and not self.odd(z), "central, hence Jacobi")
        if self.v >= 2 * self.r:
            check(bool(self.br(0, self.r)), "nonzero h bracket")
        if self.r >= 3:
            off = self.r if self.s and self.n > 1 else 0
            expect = {} if self.s and not off else {(self.cent[0, int(bool(off))],): 2}
            check(self.br(1, off + 2) == expect, "oriented basic bracket")


def exterior(m, n, s):
    zero = (0,) * m
    dist = Counter({(0, zero, 0): 1})
    for unused in range(n):
        for k in range(2 * m + 1):
            old = list(dist.items())
            for (d, w, p), c in old:
                W = list(w)
                if k:
                    W[(k - 1) // 2] += 1 if k % 2 else -1
                dist[d + 1, tuple(W), p ^ int((k == 0) != s)] += c
    return dist


def symmetric(m, n, limit):
    zero = (0,) * m
    rows = [Counter({(zero, 0): 1})] + [Counter() for d in range(limit)]
    for unused in range(n):
        for k in range(2 * m + 1):
            for d in range(1, limit + 1):
                for (w, p), c in rows[d - 1].items():
                    W = list(w)
                    if k:
                        W[(k - 1) // 2] += 1 if k % 2 else -1
                    rows[d][tuple(W), p ^ int(k == 0)] += c
    return rows


def singular(m):
    r = 2 * m + 1
    lam2 = -2 * m - 1
    for u in range(r):
        row = Counter()
        for a, b in itertools.product(range(r), repeat=2):
            c = inv(a, b)
            sign = -1 if a and u else 1
            row[u] -= 2 * c * beta(a, b)
            row[a] += (2 + lam2) * c * sign * beta(u, b)
            row[b] += (2 + lam2) * c * beta(u, a)
        check(not clean(row), "degree minus one annihilator")


def suite():
    side = PBW(0, 2, True)
    q = list(side.relations())[0]
    left = side.expand_left((1,), q)
    check(left == {(0, 0, 1): 2, (0, 2): -8}, "side of cyclic relation")
    for m in range(5):
        singular(m)
    for m, n, limit in [(0, 3, 5), (1, 1, 5), (1, 2, 7), (1, 3, 4), (2, 1, 7), (2, 2, 3)]:
        lit, sh = PBW(m, n, False), PBW(m, n, True)
        lit.verify_lie()
        sh.verify_lie()
        D = (2 * m + 1) * n
        dist = exterior(m, n, True)
        sym = symmetric(m, n, limit)
        ldims, sdims, irreps = [], [], []
        for d in range(limit + 1):
            raw = lit.quotient(d)
            got = sh.quotient(d)
            check(raw == sym[d], "literal full torus weight and parity")
            L, S = sum(raw.values()), sum(got.values())
            ldims.append(L)
            sdims.append(S)
            want = Counter({(w, p): c for (e, w, p), c in dist.items() if e == d})
            check(got == want, "repaired weight and parity")
            check(S == math.comb(D, d), "Hilbert coefficient")
            check(L == math.comb(D + d - 1, d), "literal polynomial character dimension")
            if d == 2:
                check(L == math.comb(D + 1, 2), "literal all columns degree two")
            if m == 1:
                counts = Counter()
                for (w, p), c in got.items():
                    counts[w[0]] += c
                mult = [counts[j] - counts[j + 1] for j in range(d + 1)]
                check(min(mult) >= 0, "rank one Weyl multiplicity")
                check(sum((2 * j + 1) * a for j, a in enumerate(mult)) == S, "Weyl sum")
                while mult and not mult[-1]:
                    mult.pop()
                irreps.append(".".join(map(str, mult)) if mult else "-")
        print("m=%d n=%d literal=%s shifted=%s" % (m, n, ldims, sdims))
        if m == 1:
            print("osp(1|2) highest weights ascending; multiplicities:", ";".join(irreps))
        lit.nf.cache_clear()
        lit.basis.cache_clear()


def mutations():
    changes = [
        ("factor = 2 * beta(u, w)", "factor = 4 * beta(u, w)"),
        ("return beta(b, a)", "return beta(a, b)"),
        ("self.r = 2 * m + 1", "self.r = 2 * m + 3"),
        ("n * self.r", "n + self.r"),
        ("phase = -1 if self.odd(a) and self.odd(b) else 1", "phase = 1"),
        ("lam2 = -2 * m - 1", "lam2 = -2 * m + 1"),
        ("row[u] -= 2 * c", "row[u] += 2 * c"),
        ("p ^ int((k == 0) != s)", "p ^ int((k == 0) == s)"),
        ("hist[self.weight(k)] -= 1", "hist[self.weight(k)] += 1"),
        ("c if self.s else -c", "-c if self.s else c"),
        ("self.nf(pre + word)", "self.nf(word + pre)"),
    ]
    src = Path(__file__).read_text(encoding="ascii")
    head, tail = src.split("\ndef mutations():", 1)
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory).joinpath("changed.py")
        for i, (a, b) in enumerate(changes):
            check(a in head, "missing mutant")
            mut = head.replace(a, b, 1) + "\ndef mutations():" + tail
            check(sum(x != y for x, y in zip(src.splitlines(), mut.splitlines())) == 1, "physical line")
            path.write_bytes(mut.encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            cp = subprocess.run([sys.executable] + flags + [str(path)], capture_output=True)
            check(cp.returncode != 0, "survivor %d" % i)
    print("physical source mutants killed: %d/%d" % (len(changes), len(changes)))


if __name__ == "__main__":
    if sys.argv[1:] == ["--mutate"]:
        mutations()
    elif not sys.argv[1:]:
        suite()
    else:
        raise ValueError("unknown option")
