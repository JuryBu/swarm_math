"""A tensor-square obstruction and independent PBW checks in characteristic two."""

import ast
import itertools
import pathlib
import sys
import tempfile
from functools import lru_cache


def ck(value, message):
    if not value:
        raise ValueError("FAIL: " + message)


def bits(n):
    while n:
        low = n & -n
        yield low.bit_length() - 1
        n ^= low


def total(seq):
    out = 0
    for val in seq:
        out ^= val
    return out


class Span:
    def __init__(self):
        self.rows = {}

    def reduce(self, v, tag=0):
        while v:
            pivot = v.bit_length() - 1
            if pivot not in self.rows:
                break
            row, saved = self.rows[pivot]
            v ^= row
            tag ^= saved
        return v, tag

    def insert(self, v, tag=0):
        w, z = self.reduce(v, tag)
        if w:
            self.rows[w.bit_length() - 1] = (w, z)
        return w, z

    def coords(self, v):
        r, z = self.reduce(v)
        ck(r == 0, "outside linear span")
        return z


def rank(seq):
    s = Span()
    for v in seq:
        s.insert(v)
    return len(s.rows)


class Mat:
    def __init__(self, size):
        self.n = size
        self.mask = (1 << size) - 1

    def one(self, r, c):
        return 1 << (r * self.n + c)

    def act(self, a, v):
        return total(1 << r for r in range(self.n) if parity(((a >> (r * self.n)) & self.mask) & v))

    def mul(self, a, b):
        out = 0
        for i in bits(a):
            row, col = divmod(i, self.n)
            out ^= ((b >> (col * self.n)) & self.mask) << (row * self.n)
        return out


def parity(n):
    out = 0
    for _ in bits(n):
        out ^= 1
    return out


def adapted(raw, deriv):
    # Tag image elimination by actual preimages, not coordinate vectors.
    image = Span()
    boundaries, preimages, kernel = [], [], []
    for v in raw:
        w, z = image.insert(deriv(v), v)
        if w:
            boundaries.append(w)
            preimages.append(z)
        else:
            kernel.append(z)
    closed = Span()
    for w in boundaries:
        closed.insert(w)
    complement = [v for v in kernel if closed.insert(v)[0]]
    basis = boundaries + complement + preimages
    ck(len(basis) == len(raw) == rank(basis), "adapted basis dimension")
    ck(all(deriv(v) == 0 for v in boundaries + complement), "closed basis")
    ck([deriv(v) for v in preimages] == boundaries, "adapted pairs")
    return basis, len(boundaries)


def sc(terms):
    answer = set()
    for term in terms:
        answer.symmetric_difference_update([term])
    return frozenset(answer)


def xorpol(seq):
    out = set()
    for pol in seq:
        out.symmetric_difference_update(pol)
    return frozenset(out)


class PBW:
    def __init__(self, raw, mul, deriv):
        self.mul0, self.d0 = mul, deriv
        self.base, self.nb = adapted(raw, deriv)
        self.n = len(self.base)
        self.coord = Span()
        for i, v in enumerate(self.base):
            self.coord.insert(v, 1 << i)
        self.d = [self.coord.coords(deriv(v)) for v in self.base]
        self.reduce = lru_cache(maxsize=None)(self.normal)
        self.rule = lru_cache(maxsize=None)(self.rules)

    def bracket(self, a, b):
        m, d = self.mul0, self.d0
        return m(a, b) ^ m(b, a) ^ m(d(b), d(a))

    def rules(self, i, j):
        a, b = self.base[i], self.base[j]
        if i == j and i < self.nb:
            return self.embed(self.mul0(a, a))
        if i > j:
            twist = ((p, q) for p in bits(self.d[j]) for q in bits(self.d[i]))
            return sc([(j, i)] + list(twist)) ^ self.embed(self.bracket(a, b))
        return None

    def normal(self, word):
        for at in range(len(word) - 1):
            rule = self.rule(word[at], word[at + 1])
            if rule is not None:
                return xorpol(self.reduce(word[:at] + r + word[at + 2:]) for r in rule)
        return frozenset([word])

    def embed(self, a):
        return frozenset((i,) for i in bits(self.coord.coords(a)))

    def prod(self, a, b):
        return xorpol(self.reduce(v + w) for v in a for w in b)

    def diff(self, a):
        return xorpol(self.reduce(w[:p] + (j,) + w[p + 1:]) for w in a
                      for p, i in enumerate(w) for j in bits(self.d[i]))

    def word(self, factors):
        out = frozenset([()])
        for f in factors:
            out = self.prod(out, f)
        return out


def small(m, n):
    size = m + 2 * n
    g = Mat(size)
    h = total(g.one(m + 2 * i + 1, m + 2 * i) for i in range(n))
    d = lambda a: g.mul(h, a) ^ g.mul(a, h)
    raw = [1 << i for i in range(size * size)]
    u = PBW(raw, g.mul, d)
    ck(u.nb == 2 * n * (m + n), "End differential rank")
    ck(g.mul(h, h) == 0 and rank(d(a) for a in raw) == u.nb, "square-zero Jordan operator")
    vals = [u.embed(a) for a in raw]
    twist = False
    tests = 0
    for ai, a in enumerate(raw):
        for bi, b in enumerate(raw):
            A, B = vals[ai], vals[bi]
            ab = u.prod(A, B)
            comm = ab ^ u.prod(B, A) ^ u.prod(u.embed(d(b)), u.embed(d(a)))
            ck(comm == u.embed(u.bracket(a, b)), "PBW exchange")
            ck(u.diff(ab) == u.prod(u.diff(A), B) ^ u.prod(A, u.diff(B)), "PBW Leibniz")
            twist |= g.mul(d(b), d(a)) != 0
            tests += 1
    ck(twist, "nontrivial braiding")
    # Check ambiguity resolution independently by reducing the last applicable adjacent rule.
    for i, j, k in itertools.product(range(u.n), repeat=3):
        a, b = u.rule(i, j), u.rule(j, k)
        if a is not None and b is not None:
            right = xorpol(u.reduce((i,) + term) for term in b)
            ck(u.reduce((i, j, k)) == right, "cubic diamond")
    units = [g.one(m, m), g.one(m, m + 1)]
    if size > 2:
        q = 0 if m else 2
        units.extend([g.one(q, m + 1), g.one(m, q)])
    # The square and fourth power in U are not matrix powers.
    xx = []
    for a in units:
        A, P, B = (u.embed(v) for v in (a, g.mul(a, a), d(a)))
        a2 = u.prod(A, A)
        a4 = u.prod(a2, a2)
        ck(len(max(a4, key=len)) == 4, "quartic PBW symbol")
        ck(u.diff(P) == u.prod(A, B) ^ u.prod(B, A), "d restricted square")
        z = a4 ^ (a2 if a in units[:2] else frozenset())
        ck(not u.diff(z), "selected basis quartic is closed")
        ck(all(u.prod(z, e) == u.prod(e, z) for e in vals), "selected basis quartic is central")
        if a == units[0]:
            ck(u.diff(a4) == B and u.prod(a4, B) ^ u.prod(B, a4) == B, "bare diagonal quartic")
        xx.append(len(z))
    # An invariant idempotent requires the linear term in its quadratic central lift.
    if m:
        J = u.embed(g.one(0, 0))
        j2 = u.prod(J, J)
        ck(any(u.prod(j2, f) != u.prod(f, j2) for f in vals), "bare idempotent square is not central")
        ck(all(u.prod(j2 ^ J, f) == u.prod(f, j2 ^ J) for f in vals), "closed restricted square defect")
    return (u.n, u.nb, tests, tuple(xx))

def tensor(a, b, size):
    t = Mat(size * size)
    out = 0
    for i, j in itertools.product(bits(a), bits(b)):
        ir, ic = divmod(i, size)
        jr, jc = divmod(j, size)
        out ^= t.one(ir * size + jr, ic * size + jc)
    return out


def diagonal(a, h, size):
    mat = Mat(size)
    identity = total(mat.one(i, i) for i in range(size))
    b = mat.mul(h, a) ^ mat.mul(a, h)
    return tensor(a, identity, size) ^ tensor(identity, a, size) ^ tensor(h, b, size)


def cube_cols(g, a, size):
    return [tuple(bits(g.act(a, 1 << i))) for i in range(size)]


def cube_act(ca, cda, ch, size, v):
    out = 0
    for idx in bits(v):
        q, i2 = divmod(idx, size)
        i0, i1 = divmod(q, size)
        for r0 in ca[i0]:
            out ^= 1 << ((r0 * size + i1) * size + i2)
        for r1 in ca[i1]:
            out ^= 1 << ((i0 * size + r1) * size + i2)
        for r2 in ca[i2]:
            out ^= 1 << ((i0 * size + i1) * size + r2)
        for r0 in ch[i0]:
            for r1 in cda[i1]:
                out ^= 1 << ((r0 * size + r1) * size + i2)
            for r2 in cda[i2]:
                out ^= 1 << ((r0 * size + i1) * size + r2)
        for r1 in ch[i1]:
            for r2 in cda[i2]:
                out ^= 1 << ((i0 * size + r1) * size + r2)
    return out


def check_braiding():
    g = Mat(2)
    h = g.one(1, 0)
    t = Mat(4)
    ck(g.one(1, 0) == 4 and g.act(h, 1) == 2, "matrix unit orientation")
    ck(t.act(diagonal(g.one(0, 1), h, 2), 2) == 9, "primitive crosses first input")
    braid = 0
    flip = 0
    for i, j in itertools.product(range(2), repeat=2):
        flip ^= t.one(j * 2 + i, i * 2 + j)
        for p, q in itertools.product(bits(g.act(h, 1 << j)), bits(g.act(h, 1 << i))):
            braid ^= t.one(2 * p + q, 2 * i + j)
    braid ^= flip
    unit = total(t.one(i, i) for i in range(4))
    ck(t.mul(braid, braid) == unit and braid != flip, "twisted involution")
    ck(t.act(braid, 1) == 9, "twist on two heads")
    raw = [1 << i for i in range(4)]
    dt = diagonal(h, h, 2)
    for a, b in itertools.product(raw, repeat=2):
        da = g.mul(h, a) ^ g.mul(a, h)
        db = g.mul(h, b) ^ g.mul(b, h)
        bra = g.mul(a, b) ^ g.mul(b, a) ^ g.mul(db, da)
        A, B = diagonal(a, h, 2), diagonal(b, h, 2)
        dA, dB = t.mul(A, dt) ^ t.mul(dt, A), t.mul(B, dt) ^ t.mul(dt, B)
        ck(dA == diagonal(da, h, 2), "tensor derivation")
        ck(t.mul(A, B) ^ t.mul(B, A) ^ t.mul(dB, dA) == diagonal(bra, h, 2), "tensor Lie relation")


def certificate():
    N = 5
    size = 2 * N
    g, t = Mat(size), Mat(size * size)
    # u^0,...,u^4,tu^0,...,tu^4 (column matrices act on the left).
    h = total(g.one(i + 1, N + i) for i in range(N - 1))
    x = total(g.one(N + i, i) for i in range(N))
    b = total(g.one(i + 1, i) ^ g.one(N + i + 1, N + i) for i in range(N - 1))
    y = g.one(0, 0)
    d = lambda a: g.mul(h, a) ^ g.mul(a, h)
    ck(g.mul(h, h) == 0 and rank(g.act(h, 1 << i) for i in range(size)) == 4, "type (2,4)")
    ck(d(x) == b != 0 and d(b) == 0 and d(y) == 0, "witness differential")
    ck(g.mul(x, x) == 0 and g.mul(x, b) == g.mul(b, x), "witness products")
    A, B, Y = (diagonal(a, h, size) for a in (x, b, y))
    ck(t.mul(A, A) == tensor(b, b, size), "mixed square")
    ck(t.mul(A, B) == t.mul(B, A), "two commuting tensor operators")
    w = 1 << 1
    ck(t.act(Y, w) == w, "test eigenvector")
    labels, columns = [], []
    for degree in range(1, 5):
        for i in range(degree + 1):
            j = degree - i
            v = w
            for _ in range(j):
                v = t.act(B, v)
            for _ in range(i):
                v = t.act(A, v)
            z = v ^ t.act(Y, v)
            labels.append((i, j))
            columns.append(z)
    ck(rank(columns) == 14, "all nonconstant columns independent")
    quartic = columns[-5:][::-1]
    ck(rank(quartic) == 5 and rank(quartic[1:]) == 4, "quartic inconsistent affine system")
    pairs = [(2, 3), (N + 2, 2), (3, 2), (N + 3, 1), (4, 1)]
    rows = [total(((v >> (i * size + j)) & 1) << k for k, v in enumerate(quartic)) for i, j in pairs]
    ck(rows == [1, 10, 4, 8, 16], "five-row minor")
    ck(all((v >> 23) & 1 == 0 for v in columns[:-1]), "single separating coefficient")
    c2 = g.mul(b, b)
    c4 = g.mul(c2, c2)
    ck(c2 != 0 and c4 != 0 and d(c2) == 0 and g.mul(c4, c4) == 0, "witness boundary powers")
    ch = cube_cols(g, h, size)
    cz = [() for _ in range(size)]
    cx, cb, cc3, cy = (cube_cols(g, m0, size) for m0 in (x, b, c2, y))
    w3 = 1 << (size + 1)
    ck(cube_act(cy, cz, ch, size, w3) == w3, "cube test eigenvector")
    ck(cube_act(cy, cz, ch, size, 1 << (size * size + size)) == (1 << (size * size + size)), "cube third-factor")
    triples3, pairs3 = [], {}
    for i in range(5):
        for j in range(5 - i):
            for k in range(5 - i - j):
                if i + j + k == 0:
                    continue
                v3, vc = w3, w3
                for _ in range(k):
                    v3 = cube_act(cc3, cz, ch, size, v3)
                for _ in range(j):
                    v3 = cube_act(cb, cz, ch, size, v3)
                for _ in range(i):
                    v3 = cube_act(cx, cb, ch, size, v3)
                for _ in range(j + 2 * k):
                    vc = cube_act(cb, cz, ch, size, vc)
                for _ in range(i):
                    vc = cube_act(cx, cb, ch, size, vc)
                ck(v3 == vc, "cube C specialization")
                z3 = v3 ^ cube_act(cy, cz, ch, size, v3)
                ck((z3 == 0) == ((i, j, k) == (0, 0, 4)), "cube nilpotent C^4")
                ck(((z3 >> (23 * size + 1)) & 1) == ((i, j, k) == (4, 0, 0)), "cube isolated X^4")
                triples3.append(z3)
                pairs3[i, j + 2 * k] = z3
    ck(pairs3[2, 4] == 1 << ((4 * size + 2) * size + 2), "cube missing square pivot")
    ck(len(triples3) == 34 and len(pairs3) == 24 and rank(triples3) == 23, "tensor cube full rank")
    # Different proof engine: faithful PBW reduction in the actual 100-generator enveloping algebra.
    span = Span()
    raw = [v for v in [x, y] + [1 << k for k in range(size * size)] if span.insert(v)[0]]
    u = PBW(raw, g.mul, d)
    X, C, E = (u.embed(a) for a in (x, b, y))
    C2, C4 = u.embed(c2), u.embed(c4)
    ck(u.prod(X, C) == u.prod(C, X), "witness enveloping commutation")
    ck(u.diff(X) == C and not u.diff(C), "witness PBW derivative")
    ck(u.prod(C, C) == C2 and u.prod(C2, C2) == C4 and not u.prod(C4, C4), "PBW boundary squares")
    cc = []
    for i, j in labels:
        p = u.word([X] * i + [C] * j)
        cc.append(u.prod(p, E) ^ u.prod(E, p))
    words = {w: k for k, w in enumerate(sorted(set().union(*cc)))}
    ck(rank(total(1 << words[w] for w in col) for col in cc) == 14, "PBW obstruction independent")
    return (u.n, u.nb, tuple(rows), len(words), rank(triples3))


class Words:
    """Nonunital part of the tensor algebra on x,b,y,c, truncated above weight four."""
    def __init__(self):
        self.words = [w for k in range(1, 5) for w in itertools.product(range(4), repeat=k)]
        self.pos = {w: 1 << i for i, w in enumerate(self.words)}

    def product(self, a, b):
        return total(self.pos.get(self.words[i] + self.words[j], 0) for i in bits(a) for j in bits(b))

    def deriv(self, a):
        return total(self.pos[w[:p] + (j + 1,) + w[p + 1:]] for i in bits(a)
                     for w in [self.words[i]] for p, j in enumerate(w) if j in (0, 2))


def free_piece():
    f = Words()
    m, d = f.product, f.deriv
    ck(m(1, 2) == f.pos[(0, 1)] and d(2) == 0, "free concatenation order")
    degree = [[1, 2, 4, 8]]
    for k in (2, 3, 4):
        s = Span()
        for a in range(1, k):
            for x, y in itertools.product(degree[a - 1], degree[k - a - 1]):
                # Matrix-square polarization and the difference from the twisted bracket.
                for z in [m(x, y) ^ m(y, x), m(d(y), d(x))] + ([m(x, x)] if x == y else []):
                    s.insert(z)
                    s.insert(d(z))
        degree.append([row for row, _ in s.rows.values()])
    raw = sum(degree, [])
    u = PBW(raw, m, d)
    a, b, y = 1, 2, 4
    A, B, Y = (u.embed(v) for v in (a, b, y))
    c = m(a, a)
    C = u.embed(c)
    q = u.prod(A, A) ^ C
    ck(u.diff(C) == u.prod(A, B) ^ u.prod(B, A) and not u.diff(q), "free closed defect")
    ck(u.prod(B, B) == u.embed(m(b, b)), "free boundary square")
    t = m(b, y) ^ m(y, b)
    # The following nested commutator identity proves membership of t*b.
    br = u.bracket
    left = br(a, br(a, y))
    right = br(c, y) ^ m(t, b)
    ck(left == right, "twisted double adjoint")
    # Compare the U identity without assuming closure of arbitrary matrix products:
    # t*b = [a,[a,y]] + [c,y] is in the special Lie subalgebra.
    ck(u.prod(q, Y) ^ u.prod(Y, q) == u.embed(m(t, b)) ^ u.prod(u.embed(t), B), "quadratic defect")
    # Check every defining relation that fits in weight four on a homogeneous adapted basis.
    def wt(v):
        return len(f.words[next(bits(v))])
    tests = 0
    for i, x in enumerate(u.base):
        for j, y0 in enumerate(u.base):
            if wt(x) + wt(y0) > 4:
                continue
            X, Y0 = u.embed(x), u.embed(y0)
            lhs = u.prod(X, Y0) ^ u.prod(Y0, X) ^ u.prod(u.embed(d(y0)), u.embed(d(x)))
            ck(lhs == u.embed(br(x, y0)), "free exchange")
            tests += 1
    return tuple(map(len, degree)), tests

def verify():
    check_braiding()
    cx = certificate()
    expected = [
        ((0, 1), (4, 2, 16, (2, 2))),
        ((1, 1), (9, 4, 81, (2, 2, 1, 1))),
        ((0, 2), (16, 8, 256, (2, 2, 1, 1))),
        ((2, 1), (16, 6, 256, (2, 2, 1, 1))),
    ]
    for case, answer in expected:
        ck(small(*case) == answer, "small PBW outputs")
    ck(cx == (100, 48, (1, 10, 4, 8, 16), 42, 23), "independent full witness")
    ck(free_piece() == ((4, 11, 30, 116), 465), "free restricted pieces")
    print("small End dimensions/ranks: 4/2, 9/4, 16/8, 16/6; pair relations: 609")
    print("free special Lie weights 1-4: 4, 11, 30, 116; PBW relations: 465")
    print("witness End dimension/rank: 100/48; tensor columns and PBW columns: rank 14/14")
    print("quartic minor row masks: 1, 10, 4, 8, 16; quartic-free rank 4, augmented rank 5")
    print("enlarged 4-letter tensor cube: 34 triples, 1 zero word (C^4=0), rank 23/23 on 1 x u x u")
    print("PBW commutator support: 42; only scalar central values through word degree four")


# BEGIN MUTATION LIST
MUTATIONS = (
    ("row, col = divmod(i, self.n)",
     "col, row = divmod(i, self.n)"),
    ("return 1 << (r * self.n + c)",
     "return 1 << (c * self.n + r)"),
    ("self.mask = (1 << size) - 1",
     "self.mask = (1 << size) - 2"),
    ("out ^= ((b >> (col * self.n)) & self.mask) << (row * self.n)",
     "out |= ((b >> (col * self.n)) & self.mask) << (row * self.n)"),
    ("tag ^= saved",
     "tag |= saved"),
    ("boundaries + complement + preimages",
     "preimages + complement + boundaries"),
    ("m(d(b), d(a))",
     "m(d(a), d(b))"),
    ("if i == j and i < self.nb:",
     "if i == j and i + 1 < self.nb:"),
    ("self.embed(self.mul0(a, a))",
     "frozenset()"),
    ("if i > j:",
     "if i > j + 1:"),
    ("for p in bits(self.d[j]) for q in bits(self.d[i])",
     "for p in bits(self.d[i]) for q in bits(self.d[j])"),
    ("return sc([(j, i)] + list(twist))",
     "return sc([(j, i)])"),
    ("for p, i in enumerate(w) for j in bits(self.d[i]))",
     "for p, i in enumerate(w) for j in bits(self.d[i]) if p == 0)"),
    ("ir * size + jr, ic * size + jc",
     "jr * size + ir, ic * size + jc"),
    ("^ tensor(h, b, size)",
     "^ tensor(b, h, size)"),
    ("braid ^= flip",
     "braid = flip"),
    ("N = 5",
     "N = 4"),
    ("g.one(i + 1, N + i)",
     "g.one(i, N + i)"),
    ("g.one(N + i, i)",
     "g.one(i, N + i)"),
    ("g.one(N + i + 1, N + i)",
     "g.one(N + i, N + i + 1)"),
    ("y = g.one(0, 0)",
     "y = g.one(1, 1)"),
    ("w = 1 << 1",
     "w = 1 << 0"),
    ("v = t.act(B, v)",
     "v = t.act(A, v)"),
    ("z = v ^ t.act(Y, v)",
     "z = t.act(Y, v)"),
    ("quartic = columns[-5:][::-1]",
     "quartic = columns[-5:]"),
    ("(N + 2, 2), (3, 2)",
     "(N + 1, 2), (3, 2)"),
    ("cc.append(u.prod(p, E) ^ u.prod(E, p))",
     "cc.append(u.prod(p, E) ^ u.prod(p, E))"),
    ("w3 = 1 << (size + 1)",
     "w3 = 1 << 1"),
    ("for r2 in ca[i2]:",
     "for r2 in ():"),
    ("out ^= 1 << ((i0 * size + r1) * size + r2)",
     "out ^= 0"),
    ("if j in (0, 2)",
     "if j in (0, 1)"),
    ("self.words[i] + self.words[j]",
     "self.words[j] + self.words[i]"),
    ("m(d(y), d(x))] +",
     "0] +"),
    ("([m(x, x)] if x == y else [])",
     "([] if x == y else [])"),
    ("br(a, br(a, y))",
     "br(a, br(y, a))"),
    ("right = br(c, y) ^ m(t, b)",
     "right = br(c, y) ^ m(b, t)"),
)


def mutate(source):
    import subprocess
    ck(source.isascii() and "\r" not in source, "source encoding")
    ck(max(len(line) for line in source.splitlines()) <= 115, "line width")
    nodes = list(ast.walk(ast.parse(source)))
    ck(not any(isinstance(n, (ast.Div, ast.Assert)) for n in nodes), "forbidden syntax")
    ck(not any(isinstance(n, ast.Constant) and type(n.value).__name__ == "float" for n in nodes), "float literal")
    core = source.split("# BEGIN MUTATION LIST\n", 1)[0]
    args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(tmp, "mutant.py")
        for number, (old, new) in enumerate(MUTATIONS, 1):
            ck(old != new and core.count(old) == 1, "mutation target %d" % number)
            changed = core.replace(old, new)
            ck(sum(a != b for a, b in zip(core.splitlines(), changed.splitlines())) == 1, "not a one-line edit")
            path.write_bytes((changed + "\nverify()\n").encode("ascii"))
            proc = subprocess.run(args + [str(path)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=30)
            ok = proc.returncode != 0 and b"ValueError: FAIL:" in proc.stderr and b"SyntaxError" not in proc.stderr
            ck(ok, "surviving or malformed mutant %d: %s" % (number, old))
    print("physical single-line source mutations rejected: %d/%d" % (len(MUTATIONS), len(MUTATIONS)))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    ck(sys.argv[1:] in ([], ["--mutate"]), "usage: [--mutate]")
    verify()
    if sys.argv[1:]:
        with open(__file__, "r", encoding="ascii", newline="") as stream:
            source = stream.read()
        mutate(source)


if __name__ == "__main__":
    main()
