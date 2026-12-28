"""Exact small Lie-ring subgroup/normal-quotient deck audit; no GAP tables."""
import sys
from functools import lru_cache
from collections import Counter, defaultdict
from itertools import product
from math import gcd
import subprocess
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
cache = lru_cache(None)


class Bad(Exception):
    pass


def check(ok, why):
    if not ok:
        raise Bad(why)


def unit(n, j):
    return tuple(int(i == j) for i in range(n))


def packed(p, v):
    s = 0
    for a in reversed(tuple(v)):
        s = s * p + a
    return s


@cache
def digits(p, n, a):
    v = []
    for _ in range(n):
        a, t = divmod(a, p)
        v.append(t)
    return tuple(v)


@cache
def vectors(p, n):
    return tuple(product(range(p), repeat=n))


def linear(p, rows, n):
    # Reverse pivots: free-coordinate kernel basis has leading ones in increasing positions.
    rows = [list(r) for r in rows if any(r)]
    piv = []
    k = 0
    for j in reversed(range(n)):
        t = next((i for i in range(k, len(rows)) if rows[i][j] % p), None)
        if t is None:
            continue
        rows[k], rows[t] = rows[t], rows[k]
        h = [x * pow(rows[k][j] % p, -1, p) % p for x in rows[k]]
        for i, r in enumerate(rows):
            if i != k and r[j]:
                rows[i] = [(a - r[j] * b) % p for a, b in zip(r, h)]
        rows[k] = h
        piv.append(j)
        k += 1
    free = [i for i in range(n) if i not in piv]
    out = []
    for i in free:
        z = list(unit(n, i))
        for j, r in zip(piv, rows):
            z[j] = -r[i] % p
        out.append(tuple(z))
    return tuple(out)


def span_mod(p, basis, n):
    if not basis:
        yield (0,) * n
        return
    for c in vectors(p, len(basis)):
        yield tuple(sum(x * y for x, y in zip(c, col)) % p for col in zip(*basis))


class Ring:
    def __init__(self, p, pw, br):
        self.p, self.pw, self.br = p, pw, br
        self.n = n = len(pw)
        self.U = tuple(p ** i for i in range(n))
        self.zero = (0,) * n
        self.edges = [(j, i, b) for (j, i), b in zip(pairs(n), br) if b]
        self.P = [(i, self.vec(a)) for i, a in enumerate(pw) if a]
        self.e = tuple(self.vec(i) for i in self.U)

    def vec(self, a):
        return digits(self.p, self.n, a)

    def norm(self, v):
        a = list(v)
        p = self.p
        for i, tail in self.P:
            c, a[i] = divmod(a[i], p)
            if c:
                for k in range(i+1, self.n):
                    a[k] += c * tail[k]
        return packed(p, [x % p for x in a])

    def comb(self, a, rows):
        if not rows:
            return 0
        return self.norm(sum(x*y for x, y in zip(a, col)) for col in zip(*rows))

    def bracket(self, a, b):
        if not self.edges:
            return 0
        v = [0] * self.n
        for j, i, out in self.edges:
            c = a[j]*b[i] - a[i]*b[j]
            if c:
                for k, z in enumerate(self.vec(out)):
                    v[k] += c*z
        return self.norm(v)

    def power(self, a):
        if not self.P:
            return 0
        v = [0] * self.n
        for i, tail in self.P:
            if a[i]:
                for k, z in enumerate(tail):
                    v[k] += a[i]*z
        return self.norm(v)

    def trunc(self):
        m = self.U[-1]
        short = self.br[:len(self.br)-self.n+1]
        return ring(self.p, tuple(a % m for a in self.pw[:-1]), tuple(a % m for a in short))


@cache
def pairs(n):
    return tuple((j, i) for j in range(n) for i in range(j))


@cache
def ring(p, pw, br):
    return Ring(p, pw, br)


class Layer:
    def __init__(self, R, H):
        self.R, self.H = R, H
        self.v = tuple(R.vec(a) for a in H)
        self.piv = tuple(next(i for i, x in enumerate(v) if x) for v in self.v)
        self.non = tuple(i for i in range(R.n) if i not in self.piv)
        self.memo = {0: (0, 0)}

    def split(self, val):
        got = self.memo.get(val)
        if got is not None:
            return got
        R = self.R
        a = list(R.vec(val))
        co = []
        for j, h in zip(self.piv, self.v):
            s = a[j] % R.p
            co.append(s)
            if s:
                for i in range(j, R.n):
                    a[i] -= s*h[i]
            # Normalize at each elimination: PC carries affect later digits.
            if s or a[j]:
                a = list(R.vec(R.norm(a)))
        got = (packed(R.p, co), packed(R.p, (a[i] for i in self.non)))
        self.memo[val] = got
        return got

    def inside(self):
        R = self.R
        def coord(a):
            h, r = self.split(a)
            check(not r, 'subring closure')
            return h
        return ring(R.p, tuple(coord(R.power(a)) for a in self.v),
                    tuple(coord(R.bracket(self.v[j], self.v[i])) for j, i in pairs(len(self.H))))

    def quotient(self):
        R, non = self.R, self.non
        return ring(R.p, tuple(self.split(R.pw[i])[1] for i in non),
                    tuple(self.split(R.br[non[j]*(non[j]-1)//2+non[i]])[1] for j, i in pairs(len(non))))


def addspan(R, elements):
    # Triangular additive echelon basis. On insertion, append p times the new pivot.
    rows = {}
    stack = list(elements)
    while stack:
        z = stack.pop()
        if not z:
            continue
        v = list(R.vec(z))
        for i in range(R.n):
            c = v[i]
            if not c:
                continue
            if i in rows:
                v = list(R.vec(R.norm(a-c*b for a, b in zip(v, rows[i]))))
            else:
                w = R.vec(R.norm(a*pow(c, -1, R.p) for a in v))
                rows[i] = w
                stack.append(R.power(w))
                break
    return tuple(packed(R.p, rows[i]) for i in sorted(rows))


@cache
def partition(R):
    a = R.U
    dims = [R.n]
    while a:
        a = addspan(R, (R.power(R.vec(i)) for i in a))
        dims.append(len(a))
    return tuple(x-y for x, y in zip(dims, dims[1:]))


@cache
def typeid(R):
    p, n = R.p, R.n
    if not any(R.br):
        return 'A' + ''.join(map(str, partition(R)))
    if n == 3:
        return 'H' if not any(R.pw) else 'M'
    check(n == 4, 'unexpected nonabelian small order')
    der = addspan(R, R.br)
    if len(der) == 1:
        part = partition(R)
        if len(part) == 3:
            return 'N6'
        d = 4 - len(addspan(R, R.br + R.pw))
        if d == 2:
            return 'N4' if part[1] == 2 else 'N3'
        if not any(R.pw):
            return 'N12'
        # Commutators are in a common order-p line. Radical is the kernel of the form.
        b = R.vec(der[0])
        k = next(i for i in range(n) if b[i])
        mat = [tuple(R.vec(R.bracket(a, x))[k] for a in R.e) for x in R.e]
        cen = linear(p, mat, n)
        return 'N14' if any(R.power(v) for v in cen) else 'N13'
    check(len(der) == 2, 'wrong derived group')
    if not any(R.pw):
        return 'N7'
    for j, i in pairs(n):
        x, y = R.e[i], R.e[j]
        z = R.vec(R.bracket(y, x))
        u, v = R.vec(R.bracket(z, x)), R.vec(R.bracket(z, y))
        if not any(u):
            if not any(v):
                continue
            x, y = y, x
            z = R.vec(R.bracket(y, x))
            u, v = R.vec(R.bracket(z, x)), R.vec(R.bracket(z, y))
        k = next(k for k in range(n) if u[k])
        h = v[k]*pow(u[k], -1, p) % p
        yy = R.vec(R.norm(a-h*b for a, b in zip(y, x)))
        w = R.vec(R.power(yy))[k]
        if not w:
            return 'N8'
        return 'N9' if pow(w*pow(u[k], -1, p) % p, (p-1)//2, p) == 1 else 'N10'
    raise Bad('missing adapted basis')


def flat(C):
    return tuple(sorted(C.items()))


def normcols(R, H, N, A):
    # Coordinates of brackets of lifts of the smaller normalizer with H generators.
    return tuple(tuple(A.split(R.bracket(h, R.vec(x)))[0] for x in N) for h in A.v[:-1])


def children(R, H, N):
    # H,N are bases of a subring and its normalizer modulo the last central Cp.
    w, p = R.U[-1], R.p
    A = Layer(R, H+(w,))
    S = A.inside()
    yield A.H, N+(w,), S
    m = len(H)
    # A graph is ker(lambda) in the preimage, lambda(w)=1, annihilating bracket and powers.
    cons = tuple(S.vec(x) for x in set(S.br + S.pw) if x)
    if any(not any(x[:-1]) and x[-1] for x in cons):
        return
    bs = linear(p, cons, m+1)
    v = next((b for b in bs if b[-1]), None)
    if v is None:
        return
    scale = pow(v[-1], -1, p)
    origin = [c*scale % p for c in v]
    base = tuple(tuple((a - b[-1]*c) % p for a, c in zip(b, origin)) for b in bs if b != v)
    C = normcols(R, H, N, A)
    const = not any(z % (p**m) for row in C for z in row)
    cached = None
    for f in span_mod(p, base, m+1):
        lam = tuple((a+b) % p for a, b in zip(f, origin))
        if cached is None or not const:
            mat = [tuple(sum(a*b for a, b in zip(S.vec(z), lam)) % p for z in row) for row in C]
            if not any(any(r) for r in mat):
                cached = N + (w,)
            else:
                ker = linear(p, mat, len(N))
                nv = [R.vec(x) for x in N]
                cached = tuple(R.comb(b, nv) for b in ker)+(w,)
        yield tuple(a + (-b % p)*w for a, b in zip(H, lam)), cached, S.trunc()


@cache
def subs(R):
    if not R.n:
        return (((), (), R),)
    return tuple(z for h, n, s in subs(R.trunc()) for z in children(R, h, n))


def elementary_deck(R):
    p, n = R.p, R.n
    c, q = Counter(), Counter()
    z = 1
    for i in range(1, n):
        z = z*(p**(n-i+1)-1)//(p**i-1)
        c['A'+str(i), 1] = z
        q['A'+str(n-i)] = z
    return flat(c), flat(q), ('A', (), ())


def mark(R, stock):
    p, n = R.p, R.n
    # Identify the actual characteristic subrings via inclusion using orbit-independent
    # membership of their defining elements, not merely a sorted bag of subgroup IDs.
    fr = R.br + R.pw
    F = addspan(R, fr)
    low = []
    D = R.U
    while D:
        D = addspan(R, [R.bracket(R.vec(a), x) for a in D for x in R.e])
        if D:
            low.append(typeid(Layer(R, D).inside()))
    up = []
    A = Layer(R, ())
    while True:
        # For these rings all elements can be checked; work instead from the list of ideals.
        best = ()
        for H, S in stock:
            if len(H) <= len(best):
                continue
            if all(not A.split(R.bracket(R.vec(h), x))[1] for h in H for x in R.e):
                best = H
        if not best or len(best) == n:
            break
        up.append(typeid(Layer(R, best).inside()))
        A = Layer(R, best)
    return typeid(Layer(R, F).inside()), tuple(low), tuple(up)


def deck(R):
    n, p = R.n, R.p
    if not any(R.br+R.pw):
        return elementary_deck(R)
    c, q = Counter(), Counter()
    stock = [(R.U, R)]
    for h, N, s in subs(R.trunc()):
        for H, M, S in children(R, h, N):
            if not H or len(H) == n:
                continue
            size = p**(n-len(M))
            c[typeid(S), size] += 1
            if size == 1:
                stock.append((H, S))
                q[typeid(Layer(R, H).quotient())] += 1
    for k in c:
        check(c[k] % k[1] == 0, 'fractional orbit')
        c[k] //= k[1]
    return flat(c), flat(q), mark(R, stock)


FOUR = """12 23 34;13 24;213 14;214 13 24;13 34;13 34 214;213 314;213 314 14;
213 314 24;213 314 24*;14;214;214 14;214 34;"""
FIVE = """12 23 34 45;213 14 25;213 314 325;213 314 325 25;213 314 325 24;213 314 325 24*;
213 314 325 14 25;213 314 315 325 14 25;213 314 315* 325 14 25;213 315* 324 14 25;
213 314 325k 14 25;213 314 315k 324j 325 14 25;13 24 35;13 24 35 215;213 14 45;
213 14 315;213 14 315 25;213 14 315* 25;213 14 315 45;213 14 315 325;213 14 315 325 25;
213 14 315 325 45;213 14 315* 325* 45;213 23 14 315 425- 35;213 23 14 45;13 34 45;
13 34 45 215;213 314 415;213 314 415 25k;213 314 415 15;213 314 415 325;213 314 415 325 25k;
213 314 415 325 15k;214 315;214 35;214 325 35;324 35;314 325 35;214 325 34;325 24 35;
314 325 24 35;214 325 24 35;24 35;214 315 24 35;215 24 35;214 215 315 24 35;315 24 35;
214 315k 24 35;215* 314 24 35;214 215k 314j 315 24 35;14 45;14 45 325;14 45 315;214 425;
214 425 35;214 425 25;214 425 15;214 425* 15;214 425 315;214 425 315 35;214 425 315 25;
214 425 315 15;214 425* 315* 15;215;215 435;15;215 15;215 35;215 435 45;"""


def make(p, n, r, k=0):
    words = (FOUR if n == 4 else FIVE).split(';')[r-1].split()
    w = next(g for g in range(2, p) if len({pow(g, i, p) for i in range(p-1)}) == p-1)
    coeff = {'*': w, 'k': pow(w, k, p), 'j': pow(w, k-1, p), '-': p-1}
    P, B = [0]*n, [0]*len(pairs(n))
    for t in words:
        c = 1
        if not t[-1].isdigit():
            c, t = coeff[t[-1]], t[:-1]
        xs = [int(s)-1 for s in t]
        if len(xs) == 2:
            i, a = xs
            P[i] += c*p**a
        else:
            j, i, a = xs
            B[j*(j-1)//2+i] += c*p**a
    return ring(p, tuple(P), tuple(B))


def catalog(p, n):
    for r in range(1, 16 if n == 4 else 71):
        ks = (0,)
        if n == 5 and r in (11, 12, 48, 50):
            ks = range(1, (p+1)//2)
        if n == 5 and r in (29, 32, 33):
            ks = range(gcd(p-1, 4 if r == 33 else 3))
        for k in ks:
            yield (r, k), make(p, n, r, k)


def det(m, p):
    a, b, c, d = m
    return (a*d-b*c) % p


def matmul(x, y, p):
    a, b, c, d = x
    e, f, g, h = y
    return ((a*e+b*g) % p, (a*f+b*h) % p, (c*e+d*g) % p, (c*f+d*h) % p)


def adj(x, p):
    a, b, c, d = x
    return (d, -b % p, -c % p, a)


def smul(t, x, p):
    return tuple(t*a % p for a in x)


def orbit(x, p, twisted):
    u = next(a for a in range(2, p) if len({pow(a, k, p) for k in range(p-1)}) == p-1)
    gen = ((1, 1, 0, 1), (0, 1, 1, 0), (u, 0, 0, 1))
    ox, todo = {x}, [x]
    while todo:
        v = todo.pop()
        nxt = []
        for t in gen:
            w = matmul(matmul(t, v, p), adj(t, p), p)
            nxt.append(w if twisted else smul(pow(det(t, p), -1, p), w, p))
        if not twisted:
            nxt.append(smul(u, v, p))
        for w in nxt:
            if w not in ox:
                ox.add(w)
                todo.append(w)
    return ox


def pencil(R, three):
    inds = (0, 1) if three else (1, 2)
    u = R.e[2] if three else R.e[0]
    vv = [R.vec(R.bracket(u, R.e[i]) if three else R.bracket(R.e[i], u)) for i in inds]
    m = (vv[0][3], vv[1][3], vv[0][4], vv[1][4])
    pp = [R.vec(R.pw[i]) for i in inds]
    power = (pp[0][3], pp[1][3], pp[0][4], pp[1][4])
    return smul(pow(det(m, R.p), -1, R.p), matmul(adj(m, R.p), power, R.p), R.p)


def matrixcheck(p, items):
    for three, rows in ((True, range(3, 13)), (False, (44, 46, 48, 49, 50))):
        seen = set()
        for (r, k), R in items:
            if r not in rows:
                continue
            x = pencil(R, three)
            check(x not in seen, 'duplicate matrix orbit')
            seen.update(orbit(x, p, three))
        size = p**4 if three else (p*p-1)*(p*p-p)
        check(len(seen) == size, 'matrix orbit coverage')


def noniso(p, n, items):
    if n == 4:
        exp = 'A1111 A22 N3 N4 A211 N6 N7 N8 N9 N10 A31 N12 N13 N14 A4'.split()
        check([typeid(R) for key, R in items] == exp, 'small type labels')
        return
    matrixcheck(p, items)
    for r, degree in ((29, 3), (32, 3), (33, 4), (22, 2)):
        vs = set()
        for (i, k), R in items:
            if i != r and not (r == 22 and i == 23):
                continue
            if r == 22:
                u = R.vec(R.bracket(R.vec(R.bracket(R.e[1], R.e[0])), R.e[1]))[-1]
            else:
                t = R.vec(R.bracket(R.e[2], R.e[0]))
                top = R.vec(R.bracket(t, R.e[0]))[-1]
                u = R.vec(R.pw[0 if r == 33 else 1])[-1]*pow(top, -1, p) % p
            check(u and u not in vs, 'duplicate power character')
            vs.update(u*pow(a, degree, p) % p for a in range(1, p))
        check(len(vs) == p-1, 'incomplete power cosets')


def algebra(R):
    for i, x in enumerate(R.e):
        for j, y in enumerate(R.e):
            z = R.vec(R.bracket(x, y))
            check(R.power(z) == R.bracket(R.vec(R.pw[i]), y), 'p-bracket compatibility')
            for w in R.e[:j]:
                a = R.vec(R.bracket(z, w))
                b = R.vec(R.bracket(R.vec(R.bracket(y, w)), x))
                c = R.vec(R.bracket(R.vec(R.bracket(w, x)), y))
                check(not R.norm(i+j+k for i, j, k in zip(a, b, c)), 'Jacobi')


def deckchecks(R, D):
    p, n = R.p, R.n
    sg, qu = dict(D[0]), dict(D[1])
    d = n - len(addspan(R, R.br + R.pw))
    check(qu['A1'] == (p**d-1)//(p-1), 'maximal quotient count')
    part = partition(R)
    for j in range(1, n):
        atmost = sum(part[:j])
        prev = sum(part[:j-1])
        name = 'A'+'1'*j
        total = sum(multiplicity*size for (t, size), multiplicity in sg.items() if t == name)
        check(total*p**(j-1)*(p-1) == p**atmost-p**prev, 'cyclic element mass')
    check(sum(m for (t, size), m in sg.items() if size == 1) == sum(qu.values()), 'normal kernel mass')


def expected(p, n):
    if n == 4:
        return {((9, 0), (10, 0))}
    sets = []
    ks = range(1, (p+1)//2)
    for r, single, ns in ((11, 10, 12), (48, 49, 50)):
        sets.append(tuple((r, k) for k in ks))
        sets.append(tuple(sorted([(single, 0)] + [(ns, k) for k in ks])))
    sets.append(((22, 0), (23, 0)))
    for r, a in ((29, 3), (32, 3), (33, 4)):
        h = gcd(a, p-1)
        if h > 1:
            sets.append(tuple((r, k) for k in range(h)))
    return set(sets)


def classic(p):
    R = make(p, 4, 9)
    sub = {('A1', 1): 1, ('A1', p): 1, ('A1', p*p): 1, ('A11', p): p,
           ('A2', 1): 1, ('A2', p): 1, ('A21', 1): 1, ('H', 1): 1, ('M', 1): p-1}
    quo = {'A1': p+1, 'A2': 1, 'H': 1}
    D = (flat(sub), flat(quo), ('A2', ('A2', 'A1'), ('A1', 'A2')))
    check(deck(R) == D, 'published table one')
    check(typeid(R) == 'N9' and typeid(make(p, 4, 10)) == 'N10', 'square label')
    for r, split in ((10, 0), (11, 2), (48, 2), (49, 0)):
        R = make(p, 5, r, 1)
        S, Q, char = deck(R)
        s, q = dict(S), dict(Q)
        if r < 12:
            check(q.get('N8', 0) == split, 'eigen quotient')
            check(q.get('N9', -1) == q.get('N10', -1) == (p+1-split)//2, 'opposite quotient characters')
        else:
            check(q.get('N13', 0) == split and q.get('N14', -1) == p+1-split, 'central kernel quotient')
            check(q.get('M', 0) == p*split, 'noncentral normal kernel lifts')
            check(s.get(('N4', 1), -1) == p*p-1, 'rank two power planes')
    sub22 = dict(deck(make(p, 5, 22))[0])
    check([sub22.get(('A1', i)) for i in (1, p, p*p)] == [1, 1, 1], 'Heisenberg orbits')


# Coarse audit is against the table, independent of equality grouping of the real decks.
BUCKET = [
    ('3 1 3 22', (2,)), ('3 3 2 2', tuple(range(3, 13))), ('21 1 21 22', (14,)),
    ('21 1 21 211', (15, 25)), ('3 2 2 21', (16, 17, 18, 20, 21)), ('21 2 11 21', (19, 22, 23)),
    ('21 11 1 21', (24,)), ('111 1 111 211', (27,)), ('3 3 1 2', tuple(range(28, 34))),
    ('2 2 2 3', (34, 36, 38, 39, 41, 42, 44, 46, 48, 49, 50, 54, 56, 57, 58)),
    ('2 1 21 31', (35, 45, 47)), ('2 1 3 31', (37, 40)), ('11 1 111 31', (52,)),
    ('11 1 21 31', (53,)), ('2 2 11 3', (55,)), ('2 2 1 3', (59, 60, 61, 62, 63)),
    ('1 1 3 4', (64, 67)), ('1 1 1 4', (65, 69)), ('1 1 21 4', (68,))]
ISOFAM = [(1, 13, 26, 43, 51, 66, 70), (2, 14, 15, 25, 27, 35, 37, 40, 45, 47, 52, 53, 64, 67, 68),
          tuple(range(16, 24))+tuple(range(54, 59)), (34, 36, 38, 39, 41, 42, 44, 46, 48, 49, 50),
          (65, 69), tuple(range(3, 13)), tuple(range(59, 64)), (24,), (28, 29, 30), (31, 32, 33)]


def coarse(R, key, D):
    p, r = R.p, key[0]
    if not any(R.br):
        a = '11111 221 2111 32 311 41 5'.split()[ISOFAM[0].index(r)]
        check(typeid(R) == 'A'+a, 'abelian table row')
        return
    f, low, up = D[2]
    q = [s for s, k in D[1] if s.startswith('A')]
    h = max(q, key=lambda s: sum(map(int, s[1:])))
    got = ' '.join(t[1:] for t in (f, low[0], up[0], h))
    check(got == next(a for a, rows in BUCKET if r in rows), 'coarse bucket')
    if got == '2 2 2 3':
        check(len(low) == (2 if r >= 54 else 1), 'class-two versus class-three bucket')


def tally(p, groups):
    counts = [sum(r in fam for (r, k), R in groups) for fam in ISOFAM]
    g, h = gcd(3, p-1), gcd(4, p-1)
    check(counts == [7, 15, 13, p+8, 2, p+7, 5, 1, 2+g, 1+g+h], 'ten isoclinism family sizes')
    check(sorted(x for fam in ISOFAM for x in fam) == list(range(1, 71)), '70 row indices')


def census():
    for p in (5, 7):
        classic(p)
        for n in (4, 5):
            groups = list(catalog(p, n))
            target = 15 if n == 4 else 61 + 2*p + 2*gcd(3, p-1) + gcd(4, p-1)
            check(len(groups) == target, 'catalog count')
            noniso(p, n, groups)
            if n == 5:
                tally(p, groups)
            families = defaultdict(list)
            counts = [0, 0]
            for key, R in groups:
                algebra(R)
                D = deck(R)
                deckchecks(R, D)
                if n == 5:
                    coarse(R, key, D)
                if sys.argv[1:] == ['--dump']:
                    print(p, n, key, D)
                families[D].append(key)
                counts[0] += sum(a for k, a in D[0])
                counts[1] += sum(a for k, a in D[1])
            cl = {tuple(v) for v in families.values() if len(v) > 1}
            check(cl == expected(p, n), 'complete sibling equivalence relation')
            check(len(families) == (14 if n == 4 else 67), 'fingerprint class count')
            print('p=%d n=%d groups=%d fingerprints=%d suborbits=%d quotients=%d' %
                  (p, n, len(groups), len(families), counts[0], counts[1]))
            print('tuples:', sorted(cl))


# Each pair is a one-row corruption (usually one bracket or one power relation).
# The witness compares real section decks, not source hashes or discriminator labels.
PAIRS = [(4, 3), (5, 3), (6, 5), (7, 4), (8, 7), (9, 8), (14, 13), (16, 15), (17, 16),
         (18, 17), (19, 16), (20, 16), (21, 20), (22, 19), (25, 15), (27, 26), (30, 28),
         (31, 28), (35, 34), (39, 36), (40, 37), (41, 38), (42, 36), (45, 44), (47, 45),
         (55, 54), (56, 54), (57, 56), (58, 57), (59, 54), (60, 59), (61, 59), (62, 61),
         (63, 62), (65, 64), (67, 64), (68, 67), (69, 65)]
# Distinct changes to actual computation, separate from the presentation corruptions.
ALTS = [('c[k] //= k[1]', 'c[k] //= 1'),
        ('c[typeid(S), size] += 1', 'c[typeid(S), size] += size'),
        ('q[typeid(Layer(R, H).quotient())] += 1', 'q[typeid(Layer(R, H).quotient())] += 2'),
        ("return 'N14' if", "return 'N13' if"),
        ("return 'N4' if", "return 'N3' if"),
        ("return 'N8'", "return 'N7'"),
        ("return 'N9' if", "return 'N10' if"),
        ("else 'N10'", "else 'N9'"),
        ("return 'H' if not any(R.pw) else 'M'", "return 'M' if not any(R.pw) else 'H'"),
        ('tuple(low), tuple(up)', 'tuple(up), tuple(low)'),
        ('return typeid(Layer(R, F).inside()),', "return 'A',"),
        ('z*(p**(n-i+1)-1)', 'z*(p**(n-i+1)+1)'),
        ('if not twisted:', 'if False:'),
        ('nxt.append(w if twisted else', 'nxt.append(w if False else'),
        ('(p+1)//2)', '(p-1)//2)'),
        ("'j': pow(w, k-1, p)", "'j': pow(w, 0, p)")]


def elementary_test():
    R = make(5, 4, 15)
    c = dict(deck(R)[0])
    check(c[('A1', 1)] == 156 and c[('A2', 1)] == 806, 'Gaussian binomial')


def witness(i):
    if i < len(PAIRS):
        a, b = PAIRS[i]
        check(deck(make(5, 5, a)) != deck(make(5, 5, b)), 'distinct reference PC rows')
    else:
        classic(5)
        elementary_test()
        noniso(5, 4, list(catalog(5, 4)))
        noniso(5, 5, list(catalog(5, 5)))


def edit(original, i):
    head, suite = original.split('# Each pair is a one-row corruption', 1)
    if i < len(PAIRS):
        a, b = PAIRS[i]
        before, rest = head.split('FIVE = """')
        raw, after = rest.split('"""', 1)
        rows = raw.split(';')
        z = rows[a-1]
        rows[a-1] = z[:len(z)-len(z.lstrip())] + rows[b-1].strip()
        head = before + 'FIVE = """' + ';'.join(rows) + '"""' + after
    else:
        old, new = ALTS[i-len(PAIRS)]
        # The truncated k-range occurs later also in the independent formula: mutate catalog only.
        head = head.replace(old, new, 1)
    data = head+'# Each pair is a one-row corruption'+suite
    aa, bb = original.splitlines(), data.splitlines()
    if len(aa) != len(bb) or sum(a != b for a, b in zip(aa, bb)) != 1:
        raise RuntimeError('not exactly one changed physical line')
    return data


def flags():
    return (int(sys.flags.dont_write_bytecode), int(sys.flags.no_site), sys.flags.optimize)


def mutate():
    original = Path(__file__).read_bytes().decode('ascii')
    mode = flags()
    switches = (['-B'] if mode[0] else []) + (['-S'] if mode[1] else []) + ['-O']*mode[2]
    count = len(PAIRS) + len(ALTS)
    # Every targeted input must pass its unmutated witness before a negative test counts.
    for i in range(len(PAIRS)):
        witness(i)
    witness(len(PAIRS))
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp).joinpath('mutant.py')
        for i in range(count):
            path.write_bytes(edit(original, i).encode('ascii'))
            args = [sys.executable] + switches + [str(path), '--witness', str(i)] + list(map(str, mode))
            cp = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=15)
            if cp.returncode != 23 or cp.stderr or not cp.stdout.startswith(b'MATH_FAIL:'):
                raise RuntimeError('survival or non-math failure: %d %d %r %r' %
                                   (i, cp.returncode, cp.stdout[:120], cp.stderr[:320]))
    print('physical mutants killed %d/%d; child flags verified' % (count, count))


if __name__ == '__main__':
    try:
        if sys.argv[1:2] == ['--witness']:
            if tuple(map(int, sys.argv[3:])) != flags():
                sys.exit(81)
            witness(int(sys.argv[2]))
        else:
            census()
            if sys.argv[1:] == ['--residues']:
                for prime in (11, 13):
                    noniso(prime, 5, list(catalog(prime, 5)))
                    print('matrix and power orbit coverage p=%d (not a full deck census)' % prime)
            if sys.argv[1:] == ['--mutate']:
                mutate()
    except Bad as e:
        print('MATH_FAIL:', str(e))
        sys.exit(23)
