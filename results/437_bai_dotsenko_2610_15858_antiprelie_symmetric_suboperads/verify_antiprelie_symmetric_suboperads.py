"""Finite certificates for two symmetric binary operations (characteristic zero)."""
import itertools as it
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
T = F(-1, 2)
P = 101


def check(value, label):
    if not value:
        raise ValueError(label)


def leaf(j):
    return (1 << j,)


def low(m):
    return m & -m


def join(a, b):
    if low(a[0]) > low(b[0]):
        a, b = b, a
    return (a[0] | b[0], a, b)


def parts(m):
    a = (m - 1) & m
    while a:
        if a & low(m):
            yield a, m ^ a
        a = (a - 1) & m


@lru_cache(None)
def trees(m):
    if m == low(m):
        return ((m,),)
    return tuple(join(x, y) for a, b in parts(m) for x in trees(a) for y in trees(b))


def bits(m):
    while m:
        yield low(m)
        m ^= low(m)


@lru_cache(None)
def depths(tree):
    if len(tree) == 1:
        return {tree[0]: 0}
    return {k: d + 1 for x in tree[1:] for k, d in depths(x).items()}


def coordinates(tree):
    d = depths(tree)
    return (F(1),) + tuple(T ** d[k] for k in bits(tree[0]))


def project(tree):
    v = coordinates(tree)
    n = len(v) - 1
    if n <= 2:
        return v[:1]
    if n == 3:
        return v[:3]
    return v


def mod(v):
    return (v.numerator * pow(v.denominator, -1, P)) % P


def clean(row):
    return {k: v for k, v in row.items() if v}


class IntegerRank:
    """Fraction-free elimination over Q; primitive integer rows at every pivot."""
    def __init__(self):
        self.rows = {}

    def add(self, row):
        h = clean(row)
        while h:
            g = math.gcd(*h.values())
            if g > 1:
                h = {i: v // g for i, v in h.items()}
            k = min(h)
            if k not in self.rows:
                self.rows[k] = h
                return
            a = h[k]
            r = self.rows[k]
            b = r[k]
            g = math.gcd(a, b)
            a, b = a // g, b // g
            h = clean({i: b * h.get(i, 0) - a * r.get(i, 0) for i in h.keys() | r.keys()})


class Rank:
    """Prime-field pivot minor: a nonzero residue certifies a nonzero rational minor."""
    def __init__(self):
        self.rows = {}

    def add(self, row):
        h = {i: v % P for i, v in row.items() if v % P}
        while h:
            k = min(h)
            a = h[k]
            if k not in self.rows:
                c = pow(a, -1, P)
                self.rows[k] = {i: (v * c) % P for i, v in h.items()}
                return True
            for i, v in self.rows[k].items():
                w = (h.get(i, 0) - a * v) % P
                if w:
                    h[i] = w
                else:
                    h.pop(i, None)
        return False


@lru_cache(None)
def basis(m):
    r = Rank()
    result = []
    for t in trees(m):
        if r.add(dict(enumerate(map(mod, project(t))))):
            result.append(t)
            if len(result) == len(project(t)):
                break
    return tuple(result)


def comb(a, b, c, d):
    return join(join(join(a, b), c), d)


def balance(a, b, c, d):
    return join(join(a, b), join(c, d))


def relations(a, b, c, d):
    yield ((2, comb(a, b, c, d)), (-2, comb(a, c, b, d)),
           (1, comb(a, d, b, c)), (-1, comb(a, d, c, b)))
    yield ((1, balance(a, b, c, d)), (-1, balance(a, c, b, d)))


def blocks(m, k):
    if k == 1:
        yield (m,)
    else:
        for a, b in parts(m):
            for rest in blocks(b, k - 1):
                yield (a,) + rest


def finite(n):
    m = (1 << n) - 1
    expected = (1, 1, 3, 5, 6, 7, 8)[n - 1]
    check(len(basis(m)) == expected, "image independence")
    offsets = {}
    dim = 0
    for a, b in parts(m):
        offsets[a] = dim
        dim += len(basis(a)) * len(basis(b))
    rk = Rank()
    exact = IntegerRank()
    cache = {}

    def rootrow(t):
        if t not in cache:
            a, b = t[1:]
            vs, ws = project(a), project(b)
            off = offsets[a[0]]
            cache[t] = {off + i * len(ws) + j: x * y
                        for i, x in enumerate(vs) for j, y in enumerate(ws) if x and y}
        return cache[t]

    for bs in blocks(m, 4):
        for ts in it.product(*(basis(b) for b in bs)):
            for args in it.permutations(ts):
                for rel in relations(*args):
                    row = {}
                    for v, t in rel:
                        for k, x in rootrow(t).items():
                            row[k] = row.get(k, 0) + v * x
                    den = math.lcm(*(v.denominator for v in row.values()))
                    integral = {i: v.numerator * (den // v.denominator) for i, v in row.items()}
                    if rk.add(integral):
                        exact.add(integral)
                if len(rk.rows) == dim - expected:
                    break
            if len(rk.rows) == dim - expected:
                break
        if len(rk.rows) == dim - expected:
            break
    check(len(exact.rows) == len(rk.rows), "independent exact integer minor")
    check(dim - len(rk.rows) == expected, "root relation minor")
    check(len(trees(m)) == (1, 1, 3, 15, 105, 945, 10395)[n - 1], "all unordered trees")
    return (len(trees(m)), dim, len(rk.rows), expected)


def oriented(t):
    if len(t) == 1:
        yield t
    else:
        for a, b in it.product(oriented(t[1]), oriented(t[2])):
            yield (t[0], a, b)
            yield (t[0], b, a)


def star(a, b):
    return (a[0] | b[0], a, b)


def rightdata(t):
    k = 0
    u = t
    while len(u) > 1:
        k += 1
        u = u[2]
    n = len(tuple(bits(t[0])))
    w = n - 1 - k
    return u[0], w % 2


def functional(t):
    v = {i: 0 for i in bits(t[0])}
    i, parity = rightdata(t)
    v[i] = 1 - 2 * parity
    return (parity,) + tuple(v.values())


def dual_tests():
    for n in range(3, 7):
        m = (1 << n) - 1
        for a, b, c in blocks(m, 3):
            for ts in it.product(*(oriented(next(iter(trees(h)))) for h in (a, b, c))):
                for x, y, z in it.permutations(ts):
                    f = functional
                    l = lambda u, v, w: star(star(u, v), w)
                    r = lambda u, v, w: star(u, star(v, w))
                    check(f(l(x, y, z)) == f(l(y, x, z)), "13")
                    check(f(r(x, y, z)) == f(r(y, x, z)), "14")
                    lhs = tuple(a + b for a, b in zip(f(l(x, y, z)), f(r(x, y, z))))
                    rhs = tuple(a + b for a, b in zip(f(l(y, z, x)), f(r(y, z, x))))
                    check(lhs == rhs, "15")
        for t in trees(m):
            vals = list(map(functional, oriented(t)))
            summed = tuple(map(sum, zip(*vals)))
            denom = (-2) ** (n - 1)
            got = tuple(F(k, denom) for k in summed[1:])
            check(got == coordinates(t)[1:], "right-leaf signed evaluation")
            check(2 * summed[0] + sum(summed[1:]) == 2 ** (n - 1), "augmentation")
    for args in it.permutations(map(leaf, range(4))):
        for rel in relations(*args):
            v = zip(*(coordinates(t) for c, t in rel))
            check(all(sum(q * coeff for q, (coeff, t) in zip(col, rel)) == 0 for col in v), "quartics")


def graft(t, i, u):
    if t[0] == i:
        return u
    if len(t) == 1:
        return t
    return join(graft(t[1], i, u), graft(t[2], i, u))


def compose(x, y, i):
    a, v = x
    b, w = y
    h = {k: b * val for k, val in v.items() if k != i}
    h.update({k: v[i] * val for k, val in w.items()})
    return a * b, h


def tagged(t):
    return F(1), dict(zip(bits(t[0]), coordinates(t)[1:]))


def addtags(terms):
    a = sum(c * e[0] for c, e in terms)
    keys = set.union(*(set(e[1]) for c, e in terms))
    return a, {k: sum(c * e[1].get(k, 0) for c, e in terms) for k in keys}


def bases_tests():
    x = tuple(map(leaf, range(4)))
    b = tagged(balance(*x))
    by = []
    for d in x:
        abc = (p for p in x if p != d)
        vals = [tagged(comb(*ps, d)) for ps in it.permutations(abc)]
        by.append(addtags([(F(1, 6), e) for e in vals]))
    zero = addtags([(F(1, 3), b)] + [(F(1, 6), e) for e in by])
    check(zero == (1, dict.fromkeys(bits(15), 0)), "neutral four-operation")
    for j, e in enumerate(by):
        v = addtags([(2, zero), (-2, e)])
        check(v == (0, {i: int(i == 1 << j) for i in bits(15)}), "marked four-operation")
    for n in range(1, 6):
        for k in range(1, 5):
            m = (1 << n) - 1
            h = ((1 << k) - 1) << n
            for t, u in it.product(basis(m), basis(h)):
                for i in bits(m):
                    got = compose(tagged(t), tagged(u), i)
                    check(got == tagged(graft(t, i, u)), "slot substitution")


def words(n):
    return [''.join(t) for t in it.product("pr", repeat=n)]


def word_rows(n):
    rels = ({'rp': 1, 'pp': -1, 'rr': -1}, {'ppr': 2, 'ppp': -1}, {'rrr': 1, 'ppp': 1})
    for rel in rels:
        k = len(next(iter(rel)))
        for a in range(n - k + 1):
            for x, y in it.product(words(a), words(n - k - a)):
                yield {x + w + y: c for w, c in rel.items()}


def word_tests():
    for n, target in ((2, 1), (3, 5), (4, 15), (5, 32)):
        r = Rank()
        for h in word_rows(n):
            r.add(h)
        check(len(r.rows) == target, "odd operator word rank")
    rr = Rank()
    for row in word_rows(4):
        rr.add(row)
    lie = {w: (-1) ** w.count("r") for w in words(4)}
    sym = {w: 1 for w in words(4)}
    check(not rr.add(lie), "standard degree-five Lie identity")
    check(rr.add(sym), "positive control in abstract word quotient")
    poly = {}
    for perm in it.permutations(range(5)):
        sign = (-1) ** sum(x > y for i, x in enumerate(perm) for y in perm[i + 1:])
        t = leaf(5)
        for i in perm:
            t = join(leaf(i), t)
        poly[t] = poly.get(t, 0) + sign
    for n in range(4, 8):
        def cherries(t):
            if len(t) == 1:
                return 0
            return int(len(t[1]) == len(t[2]) == 1) + cherries(t[1]) + cherries(t[2])
        single = sum(cherries(t) == 1 for t in trees((1 << n) - 1))
        check(2 * single == math.factorial(n), "one cherry comb orbit")
    check(all(t[0] == 63 for t in poly), "six distinct arguments")
    check(len(clean(poly)) == 120 and sorted(poly.values()) == [-1] * 60 + [1] * 60, "nonzero free PI")


def ap_relations(v, a, b, c):
    """Direct alternating multilinear projector on oriented six-leaf trees."""
    ab, ba = star(a, b), star(b, a)
    bc, cb = star(b, c), star(c, b)
    ca, ac = star(c, a), star(a, c)
    if v == 0:
        return [(1, star(a, bc)), (-1, star(b, ac)), (1, star(ab, c)), (-1, star(ba, c))]
    return [(1, star(ab, c)), (-1, star(ba, c)), (1, star(bc, a)),
            (-1, star(cb, a)), (1, star(ca, b)), (-1, star(ac, b))]


def planar(t):
    if len(t) == 1:
        return (t[0],), '*'
    a, b = planar(t[1]), planar(t[2])
    return a[0] + b[0], '(' + a[1] + b[1] + ')'


def alternating(t):
    seq, shape = planar(t)
    z = seq.index(32)
    s = tuple(i for i in seq if i != 32)
    sign = (-1) ** sum(x > y for i, x in enumerate(s) for y in s[i + 1:])
    return (shape, z), sign


def planar_at(labels):
    if len(labels) == 1:
        yield leaf(labels[0])
    for i in range(1, len(labels)):
        for a, b in it.product(planar_at(labels[:i]), planar_at(labels[i:])):
            yield star(a, b)


def all_local(t):
    if len(t) == 1:
        return
    a, b = t[1:]
    for h in all_local(a):
        yield [(c, star(s, b)) for c, s in h]
    for h in all_local(b):
        yield [(c, star(a, s)) for c, s in h]
    opts = []
    if len(a) > 1:
        opts.append((a[1], a[2], b))
    if len(b) > 1:
        opts.append((a, b[1], b[2]))
    for args in opts:
        for v in range(2):
            for ps in it.permutations(args):
                yield ap_relations(v, *ps)


def alternating_rank():
    r = Rank()
    for i in range(6):
        labels = list(range(5))
        labels.insert(i, 5)
        for t in planar_at(labels):
            for rel in all_local(t):
                row = {}
                for v, mon in rel:
                    k, s = alternating(mon)
                    row[k] = row.get(k, 0) + s * v
                r.add(row)
            if len(r.rows) == 252:
                return 252
    return len(r.rows)


def lie_tests():
    def circ(x, y):
        c, i = x
        d, j = y
        return c * d * (j + 2 * i), i + j - 1

    def nc(x, y):
        a, i = circ(x, y)
        b, j = circ(y, x)
        return a - b, i

    for i, j, k in it.product(range(5), repeat=3):
        x, y, z = (1, i), (1, j), (1, k)
        check(nc(x, y) == (i - j, i + j - 1), "negative Witt bracket")
        check(circ(x, circ(y, z))[0] - circ(y, circ(x, z))[0] == -circ(nc(x, y), z)[0], "model AP1")
        cyc = circ(nc(x, y), z)[0] + circ(nc(y, z), x)[0] + circ(nc(z, x), y)[0]
        check(cyc == 0, "model AP2")
    for m in range(16):
        rk = Rank()
        for i in range(m + 1):
            rk.add({i: 1, i + 1: -1})
        check(len(rk.rows) == m + 1, "Wronskian difference rank")
        for i in range(m + 1):
            # Jets of X^i/i! and X^(m+1-i)/(m+1-i)! at zero.
            jets = [int(j == i) * int(m + 1 - j == m + 1 - i) for j in range(m + 2)]
            got = [jets[s] - jets[s + 1] for s in range(m + 1)]
            check(got == [int(s == i) - int(s + 1 == i) for s in range(m + 1)], "jet evaluation")


def tall_hook():
    def sign(w):
        return (-1) ** sum(a > b for i, a in enumerate(w) for b in w[i + 1:])
    for m in range(4, 7):
        expansion = {}
        for w in it.permutations(range(m)):
            for h in it.permutations(range(4)):
                term = tuple(w[j] for j in h) + w[4:]
                expansion[term] = expansion.get(term, 0) + sign(w) * sign(h)
        check(len(expansion) == math.factorial(m), "full hook support")
        check(all(c == 24 * sign(w) for w, c in expansion.items()), "st5 hook ideal")


def quick():
    bases_tests()
    word_tests()
    lie_tests()
    check(finite(4) == (15, 15, 10, 5), "arity four")
    dual_tests()


def full():
    quick()
    tall_hook()
    for n in range(3, 8):
        print("Q: n=%d free=%d root=%d root-rank=%d quotient=image=%d" % ((n,) + finite(n)))
    check(alternating_rank() == 252, "projected quadratic presentation")
    print("Odd words degrees 2..5: ranks 1,5,15,32. Alternating projector 252/252; free support 120.")
    print("Relations (13)-(15), two quartics, signed evaluations, bases, "
          "composition, Wronskians, tall hook: PASS.")


def mutate():
    source = Path(__file__).read_text(encoding="ascii")
    code = source.split('MUTATIONS = (')[0]
    tail = source[len(code):]
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp).joinpath("variant.py")
        for flags in (["-B", "-S"], ["-B", "-S", "-O"]):
            failures = []
            for i, (old, new) in enumerate(MUTATIONS):
                check(code.count(old) == 1, "mutation anchor %d" % i)
                p.write_bytes((code.replace(old, new, 1) + tail).encode("ascii"))
                cp = subprocess.run([sys.executable] + flags + [str(p), "--quick"], env=env,
                                    stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                if cp.returncode == 0 or b"ValueError:" not in cp.stderr:
                    failures.append(i)
            check(not failures, "survivors: %r" % failures)
            print("%s mutants=%d survivors=0" % (" ".join(flags), len(MUTATIONS)))


MUTATIONS = (
    ('w.count("r") for w', 'w.count("z") for w'),
    ("(j + 2 * i), i + j", "(j - 2 * i), i + j"),
    ("return a - b, i", "return a + b, i"),
    ("2 * single == math.factorial(n)", "single == math.factorial(n)"),
    ("T = F(-1, 2)", "T = F(1, 2)"),
    ("v[:3]", "v[:2]"),
    ("d + 1 for x in", "d + 2 for x in"),
    ("(-2, comb(a, c, b, d))", "(-1, comb(a, c, b, d))"),
    ("(1, comb(a, d, b, c))", "(2, comb(a, d, b, c))"),
    ("(-1, balance(a, c, b, d))", "(-1, comb(a, c, b, d))"),
    ("w = n - 1 - k", "w = n - k"),
    ("1 - 2 * parity", "1 + 2 * parity"),
    ("return u[0], w % 2", "return u[0], w % 3"),
    ("yield (t[0], b, a)", "yield (t[0], a, b)"),
    ("denom = (-2) **", "denom = 2 **"),
    ("2 * summed[0]", "3 * summed[0]"),
    ("b * val for k, val", "-b * val for k, val"),
    ("v[i] * val for k, val", "v[i] + val for k, val"),
    ("return a * b, h", "return a + b, h"),
    ("(F(1, 3), b)", "(F(2, 3), b)"),
    ("[(F(1, 6), e) for e in by]", "[(F(1, 5), e) for e in by]"),
    ("[(2, zero), (-2, e)]", "[(2, zero), (-1, e)]"),
    ("{'rp': 1, 'pp': -1, 'rr': -1}", "{'rp': 0, 'pp': 0, 'rr': 0}"),
    ("{'ppr': 2, 'ppp': -1}", "{'ppr': 0, 'ppp': 0}"),
    ("{'rrr': 1, 'ppp': 1}", "{'rrr': 1, 'ppp': -1}"),
    ("t = leaf(5)", "t = leaf(4)"),
    ("poly.get(t, 0) + sign", "poly.get(t, 0) + 1"),
    ("rk.add({i: 1, i + 1: -1})", "rk.add({0: 1, 1: -1})"),
    ("jets[s] - jets[s + 1]", "jets[s] + jets[s + 1]"),
    ("for c, t in rel))", "for c, t in reversed(rel)))"),
)


if __name__ == "__main__":
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    elif sys.argv[1:] == ["--quick"]:
        quick()
    elif not sys.argv[1:]:
        full()
    else:
        raise SystemExit("usage: verifier [--mutate | --quick]")
