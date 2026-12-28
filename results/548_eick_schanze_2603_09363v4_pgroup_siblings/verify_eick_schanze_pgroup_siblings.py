import itertools
import math
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Bad(Exception):
    pass


def check(ok):
    if not ok:
        raise Bad()


def primitive(p):
    return next(a for a in range(2, p) if len({pow(a, i, p) for i in range(p - 1)}) == p - 1)


class Pc:
    def __init__(self, p, n, powers, comm):
        self.p = p
        self.n = n
        self.b = [p ** i for i in range(n)]
        self.size = p ** n
        self.ds = [tuple(x // b % p for b in self.b) for x in range(self.size)]
        self.words = [tuple((i, k) for i, k in enumerate(ds) if k) for ds in self.ds]
        self.piv = [min((i for i, k in w), default=n) for w in self.words]
        self.cap = [None] * n
        self.invtab = {0: 0}
        self.pptab = {0: 0}
        self.rpts = {}
        self.whole = tuple(self.b)
        for i in reversed(range(n)):
            b = self.b[i]
            big = b * p
            conjugates = {}
            for j in range(i + 1, n):
                gen = self.prod(self.b[j], comm.get((j, i), 0))
                conjugates[j] = self.reps(gen)
            step = [0] * self.size
            for t in range(0, self.size, big):
                z = 0
                for j, e in self.words[t]:
                    z = self.prod(z, conjugates[j][e])
                wrap = self.prod(powers.get(i, 0), z)
                for k in range(p):
                    u = t + k * b
                    v = wrap if k == p - 1 else z + (k + 1) * b
                    step[u:u + b] = range(v, v + b)
            rows = [None, step]
            for e in range(2, p):
                rows.append([step[x] for x in rows[-1]])
            self.cap[i] = rows

    def prod(self, a, b):
        for i, k in self.words[b]:
            a = self.cap[i][k][a]
        return a

    def reps(self, a):
        vals = [0]
        for k in range(1, self.p):
            vals.append(self.prod(vals[-1], a))
        return vals

    def times(self, a, k):
        v = 0
        while k:
            if k % 2:
                v = self.prod(v, a)
            a = self.prod(a, a)
            k //= 2
        return v

    def inv(self, a):
        if a not in self.invtab:
            self.invtab[a] = self.times(a, self.size - 1)
        return self.invtab[a]

    def pp(self, a):
        if a not in self.pptab:
            self.pptab[a] = self.times(a, self.p)
        return self.pptab[a]

    def conj(self, a, b):
        return self.prod(self.inv(b), self.prod(a, b))

    def comm(self, a, b):
        return self.prod(self.inv(a), self.conj(a, b))

    def red(self, a, H):
        for h in H:
            d = self.ds[a][self.piv[h]]
            if d:
                if h not in self.rpts:
                    self.rpts[h] = self.reps(self.inv(h))
                a = self.prod(a, self.rpts[h][d])
        return a

    def canon(self, rows):
        H = ()
        for a in reversed(rows):
            H = (self.red(a, H),) + H
        return H

    def close(self, gens):
        H = ()
        stack = list(gens)
        while stack:
            v = self.red(stack.pop(), H)
            if not v:
                continue
            i = self.piv[v]
            v = self.times(v, pow(self.ds[v][i], -1, self.p))
            stack.extend(self.comm(v, h) for h in H)
            stack.append(self.pp(v))
            H = self.canon(sorted(H + (v,), key=self.piv.__getitem__))
        return H

    def elts(self, H):
        vs = [0]
        for h in H:
            vs = [self.prod(x, y) for x in vs for y in self.reps(h)]
        return vs

    def orbit(self, H):
        seen = {H}
        stack = [H]
        while stack:
            K = stack.pop()
            for g in self.b:
                L = self.canon([self.conj(h, g) for h in K])
                if L not in seen:
                    seen.add(L)
                    stack.append(L)
        return seen

    def subs(self):
        # Each new subgroup intersects the previous tail in one old subgroup.
        # Only one conjugacy representative of that intersection is needed.
        reps = [((), 1)]
        for i in reversed(range(self.n)):
            seen = set()
            new = []
            for H, _ in reps:
                js = {self.piv[h] for h in H}
                free = [b for j, b in enumerate(self.b) if j > i and j not in js]
                for ds in itertools.product(range(self.p), repeat=len(free)):
                    g = self.b[i] + sum(x * y for x, y in zip(ds, free))
                    K = (g,) + H
                    if K in seen or self.red(self.pp(g), H):
                        continue
                    if any(self.red(self.comm(h, g), H) for h in H):
                        continue
                    O = self.orbit(K)
                    seen.update(O)
                    new.append((K, len(O)))
            reps.extend(new)
        return reps

    def abtype(self, H, N):
        vals = []
        A = H
        while len(A) > len(N):
            B = self.close(list(N) + [self.pp(h) for h in A])
            vals.append(len(A) - len(B))
            A = B
        return 'A' + ''.join(map(str, vals))

    def kind(self, H, N=()):
        dim = len(H) - len(N)
        bs = [h for h in H if self.red(h, N)]
        cs = [self.comm(a, b) for a, b in itertools.combinations(bs, 2)]
        if not any(self.red(c, N) for c in cs):
            return self.abtype(H, N)
        ps = [self.pp(a) for a in bs]
        exp_p = not any(self.red(g, N) for g in ps)
        if dim == 3:
            return 'H' if exp_p else 'M'
        check(dim == 4)
        D = self.close(list(N) + cs + [self.comm(c, a) for c in cs for a in bs])
        if all(not self.red(self.comm(c, a), N) for c in cs for a in bs):
            if any(self.red(self.pp(u), N) for u in ps):
                return 'G6'
            rank = len(self.close(list(N) + ps)) - len(N)
            if rank == 2:
                return 'G4'
            if not rank:
                return 'G12'
            if any(self.red(u, D) for u in ps):
                return 'G3'
            # All remaining cases have derived=power of order p, class two.
            # For rank-one powers, the radical is killed or not by p.
            for g in self.elts(H):
                if self.red(self.pp(g), N) and all(not self.red(self.comm(g, a), N) for a in bs):
                    return 'G14'
            return 'G13'
        if exp_p:
            return 'G7'
        # Find x outside centralizer of D, and y in that centralizer with nonzero p power.
        x = next(a for a in bs if any(self.red(self.comm(c, a), N) for c in cs))
        for y in self.elts(H):
            z = self.red(self.pp(y), N)
            if z and all(not self.red(self.comm(c, y), N) for c in cs):
                w = self.comm(self.comm(y, x), x)
                for k in range(1, self.p):
                    if self.red(self.times(w, k), N) == z:
                        return 'G9' if pow(k, (self.p - 1) // 2, self.p) == 1 else 'G10'
                raise Bad()
        return 'G8'

    def fingerprint(self):
        H = self.whole
        # Exact Gaussian counts for the fully elementary abelian group.
        if all(not self.pp(h) for h in H) and all(not self.comm(h, k) for h in H for k in H):
            S, Q = [], []
            z = 1
            for j in range(1, self.n):
                z = z * (self.p ** (self.n - j + 1) - 1) // (self.p ** j - 1)
                S.extend([('A' + str(j), 1)] * z)
                Q.extend(['A' + str(self.n - j)] * z)
            return tuple(sorted(S)), tuple(sorted(Q)), ('A',)
        classes = self.subs()
        S, Q = [], []
        for K, length in classes:
            if K and K != H:
                S.append((self.kind(K), length))
                if length == 1:
                    Q.append(self.kind(H, K))
        L = [H]
        while L[-1]:
            L.append(self.close(self.comm(a, b) for a in L[-1] for b in H))
        U = [()]
        while U[-1] != H:
            C = [g for g in range(self.size) if all(not self.red(self.comm(g, a), U[-1]) for a in H)]
            U.append(self.close(C))
        phi = self.close([self.pp(a) for a in H] + list(L[1]))
        names = [self.kind(K) for K in [phi] + L[1:-1] + U[1:-1]]
        return tuple(sorted(S)), tuple(sorted(Q)), tuple(names)


def make4(p, index):
    a, b, c, d = (p ** j for j in range(4))
    w = primitive(p)
    P = {1: {0: b, 1: c, 2: d}, 2: {0: c, 1: d}, 3: {0: d}, 4: {0: c, 1: d},
         5: {0: c, 2: d}, 6: {0: c, 2: d}, 8: {0: d}, 9: {1: d}, 10: {1: w * d},
         11: {0: d}, 13: {0: d}, 14: {2: d}}
    C = {}
    if index in (3, 7, 8, 9, 10):
        C[1, 0] = c
    if index in (4, 6, 12, 13, 14):
        C[1, 0] = d
    if index in (7, 8, 9, 10):
        C[2, 0] = d
    return Pc(p, 4, P.get(index, {}), C)


def mk5(p, f, A):
    a, b, c, d, e = (p ** j for j in range(5))
    h, j, k, m = A
    if f == 6:
        C = {(1, 0): c, (2, 0): d, (2, 1): e}
        P = {0: h * d + k * e, 1: j * d + m * e}
    elif f == 4:
        C = {(1, 0): d, (2, 0): e}
        P = {1: h * d + k * e, 2: j * d + m * e}
    else:
        beta, py, px, _ = A
        C = {(1, 0): c, (2, 0): d, (3, 0): e, (2, 1): beta * e}
        P = {0: px * e, 1: py * e}
    return Pc(p, 5, P, C)


def matrices(p):
    # Projective similarity representatives; nonsplit companion sampled by invariant trace^2/det.
    out = {s: [] for s in ('split', 'field')}
    seen = set()
    for r in range(2, p):
        if r not in seen:
            out['split'].append((1, 0, 0, r))
            seen.update([r, pow(r, -1, p)])
    seen = set()
    for t in range(p):
        for d in range(1, p):
            if pow((t * t - 4 * d) % p, (p - 1) // 2, p) != p - 1:
                continue
            key = t * t * pow(d, -1, p) % p
            if key not in seen:
                seen.add(key)
                out['field'].append((0, (-d) % p, 1, t))
    return out



def all5(p, only=None):
    # Girnat Theorem 6.5. Tokens ijk specify [g_i,g_j]=g_k, ik gives g_i^p=g_k.
    # Suffix ~ means primitive-root coefficient, - means minus one.
    spec = {
        1: '12 23 34 45', 2: '213 14 25',
        3: '213 314 325', 4: '213 314 325 25', 5: '213 314 325 24',
        6: '213 314 325 24~', 7: '213 314 325 14 25',
        8: '213 314 315 325 14 25', 9: '213 314 315~ 325 14 25',
        13: '13 24 35', 14: '13 24 35 215', 15: '213 14 45',
        16: '213 14 315', 17: '213 14 315 25', 18: '213 14 315~ 25',
        19: '213 14 315 45', 20: '213 14 315 325', 21: '213 14 315 325 25',
        22: '213 14 315 325 45', 23: '213 14 315~ 325~ 45',
        24: '213 23 14 315 425- 35', 25: '213 23 14 45',
        26: '13 34 45', 27: '13 34 45 215', 28: '213 314 415',
        30: '213 314 415 15', 31: '213 314 415 325',
        34: '214 315', 35: '214 35', 36: '214 325 35', 37: '324 35',
        38: '314 325 35', 39: '214 325 34', 40: '325 24 35', 41: '314 325 24 35',
        42: '214 325 24 35', 43: '24 35', 44: '214 315 24 35',
        45: '215 24 35', 46: '214 215 315 24 35', 47: '315 24 35',
        51: '14 45', 52: '14 45 325', 53: '14 45 315',
        54: '214 425', 55: '214 425 35', 56: '214 425 25', 57: '214 425 15',
        58: '214 425~ 15', 59: '214 425 315', 60: '214 425 315 35',
        61: '214 425 315 25', 62: '214 425 315 15', 63: '214 425~ 315~ 15',
        64: '215', 65: '215 435', 66: '15', 67: '215 15', 68: '215 35',
        69: '215 435 45', 70: ''}
    for idx, s in spec.items():
        if only is not None and str(idx) != only:
            continue
        P, C = {}, {}
        for token in s.split():
            coef = primitive(p) if token.endswith('~') else p - 1 if token.endswith('-') else 1
            ds = tuple(int(x) - 1 for x in token.rstrip('-~'))
            k = ds[:-1] if len(ds) == 3 else ds[0]
            tab = C if len(ds) == 3 else P
            tab[k] = tab.get(k, 0) + coef * p ** ds[-1]
        yield str(idx), Pc(p, 5, P, C)
    if only is not None:
        return
    for f in (4, 6):
        for key, As in matrices(p).items():
            for j, A in enumerate(As):
                yield '%d%s%d' % (f, key, j), mk5(p, f, A)
    for idx, beta, y, n in [(29, 0, 1, 3), (32, 1, 1, 3), (33, 1, 0, 4)]:
        for i in range(math.gcd(n, p - 1)):
            t = pow(primitive(p), i, p)
            yield '%d.%d' % (idx, i), mk5(p, 9, (beta, t if y else 0, 0 if y else t, 0))


def smallcert(G):
    S, Q, marks = G.fingerprint()
    return len(S), sum(k for name, k in S), len(Q), marks


# Independent regression receipts of proper classes, subgroup counts, quotients and characteristic terms.
# The general proof does not use these fixed-prime receipts.
RECEIPTS = {
    2: (159, 399, 99, ('A3', 'A1', 'A3')),
    4: (61, 549, 14, ('A3', 'A3', 'A2', 'A2', 'A3')),
    5: (52, 524, 14, ('A3', 'A3', 'A2', 'A2', 'A3')),
    7: (87, 399, 14, ('A3', 'A3', 'A2', 'A2', 'A3')),
    13: (74, 74, 74, ('A21',)),
    14: (54, 74, 49, ('A21', 'A1', 'A21')),
    15: (53, 149, 29, ('A21', 'A1', 'A21')),
    16: (254, 1274, 24, ('A3', 'A2', 'A1', 'A2', 'A3')),
    17: (54, 274, 24, ('A3', 'A2', 'A1', 'A2', 'A3')),
    19: (45, 149, 19, ('A21', 'A2', 'A1', 'A11', 'A21')),
    20: (73, 549, 24, ('A3', 'A2', 'A1', 'A2', 'A3')),
    21: (63, 299, 24, ('A3', 'A2', 'A1', 'A2', 'A3')),
    26: (24, 24, 24, ('A111',)),
    27: (20, 24, 19, ('A111', 'A1', 'A111')),
    28: (247, 1899, 9, ('A3', 'A3', 'A2', 'A1', 'A1', 'A2', 'A3')),
    30: (242, 1274, 9, ('A3', 'A3', 'A2', 'A1', 'A1', 'A2', 'A3')),
    31: (49, 1149, 9, ('A3', 'A3', 'A2', 'A1', 'A1', 'A2', 'A3')),
    34: (639, 3299, 99, ('A2', 'A2', 'A2')),
    35: (243, 699, 129, ('A2', 'A1', 'A21')),
    36: (183, 699, 79, ('A2', 'A2', 'A2')),
    37: (424, 1424, 174, ('A2', 'A1', 'A3')),
    38: (364, 1424, 99, ('A2', 'A2', 'A2')),
    39: (174, 674, 74, ('A2', 'A2', 'A2')),
    40: (224, 424, 174, ('A2', 'A1', 'A3')),
    41: (119, 299, 74, ('A2', 'A2', 'A2')),
    42: (128, 324, 79, ('A2', 'A2', 'A2')),
    43: (424, 424, 424, ('A2',)),
    44: (160, 424, 99, ('A2', 'A2', 'A2')),
    45: (159, 299, 124, ('A2', 'A1', 'A21')),
    46: (115, 299, 74, ('A2', 'A2', 'A2')),
    47: (168, 324, 129, ('A2', 'A1', 'A21')),
    51: (174, 174, 174, ('A11',)),
    52: (125, 149, 119, ('A11', 'A1', 'A111')),
    53: (134, 174, 124, ('A11', 'A1', 'A21')),
    54: (394, 2674, 74, ('A2', 'A2', 'A1', 'A2', 'A3')),
    55: (145, 549, 69, ('A2', 'A2', 'A1', 'A11', 'A21')),
    56: (344, 1424, 74, ('A2', 'A2', 'A1', 'A2', 'A3')),
    57: (154, 674, 74, ('A2', 'A2', 'A1', 'A2', 'A3')),
    59: (196, 1924, 69, ('A2', 'A2', 'A1', 'A1', 'A3')),
    60: (137, 549, 69, ('A2', 'A2', 'A1', 'A1', 'A21')),
    61: (146, 674, 69, ('A2', 'A2', 'A1', 'A1', 'A3')),
    62: (146, 674, 69, ('A2', 'A2', 'A1', 'A1', 'A3')),
    64: (2374, 7174, 1174, ('A1', 'A1', 'A3')),
    65: (1431, 5799, 1119, ('A1', 'A1', 'A1')),
    66: (2174, 2174, 2174, ('A1',)),
    67: (1374, 2174, 1174, ('A1', 'A1', 'A3')),
    68: (1184, 1424, 1124, ('A1', 'A1', 'A21')),
    69: (1156, 1424, 1119, ('A1', 'A1', 'A1')),
}


def isotag(G, name):
    p = G.p
    x, y, z, t, w = G.b
    if 'split' in name or 'field' in name:
        if name.startswith('6'):
            z0 = G.comm(y, x)
            u, v = G.comm(z0, x), G.comm(z0, y)
            P, Q = G.pp(x), G.pp(y)
        else:
            u, v = G.comm(y, x), G.comm(z, x)
            P, Q = G.pp(y), G.pp(z)
        coords = {G.prod(a, b): (i, j) for i, a in enumerate(G.reps(u)) for j, b in enumerate(G.reps(v))}
        check(len(coords) == p * p and P in coords and Q in coords)
        a, c = coords[P]
        b, d = coords[Q]
        tr, det = a + d, (a * d - b * c) % p
        check(det != 0)
        disc = pow((tr * tr - 4 * det) % p, (p - 1) // 2, p)
        check(disc == (1 if 'split' in name else p - 1))
        return (name[0], disc, tr * tr * pow(det, -1, p) % p)
    if name in ('22', '23'):
        v = G.pp(G.pp(x))
        u = G.comm(G.comm(y, x), y)
        k = G.reps(v).index(u)
        return ('pair', pow(k, (p - 1) // 2, p))
    if '.' in name:
        fam = name.split('.')[0]
        n = 4 if fam == '33' else 3
        u = G.comm(G.comm(G.comm(y, x), x), x)
        k = G.reps(u).index(G.pp(x if n == 4 else y))
        return (fam, pow(k, (p - 1) // math.gcd(n, p - 1), p))
    return (name,)


def run(p):
    blocks = {}
    for j in range(1, 16):
        G = make4(p, j)
        K = G.fingerprint()
        if j in (7, 8, 9, 10):
            check(G.kind(G.whole) == 'G' + str(j))
        blocks.setdefault(K, []).append(j)
    check([v for v in blocks.values() if len(v) > 1] == [[9, 10]])
    print('p4', p, len(blocks), 'collision 9 10')
    blocks = {}
    cnt = 0
    tags = {}
    for name, G in all5(p):
        key = G.fingerprint()
        tags[name] = isotag(G, name)
        blocks.setdefault(key, []).append(name)
        cnt += 1
        if p == 5 and name.isdecimal() and int(name) in RECEIPTS:
            S, Q, marks = key
            check((len(S), sum(k for _, k in S), len(Q), marks) == RECEIPTS[int(name)])
    want = [['22', '23']]
    for f in (4, 6):
        for k, size in [('split', (p - 1) // 2), ('field', (p + 1) // 2)]:
            want.append(['%d%s%d' % (f, k, i) for i in range(size)])
    for n, d in [(29, 3), (32, 3), (33, 4)]:
        g = math.gcd(p - 1, d)
        if g > 1:
            want.append(['%d.%d' % (n, j) for j in range(g)])
    check(cnt == 2 * p + 2 * math.gcd(p - 1, 3) + math.gcd(p - 1, 4) + 61)
    check(sorted(sorted(v) for v in blocks.values() if len(v) > 1) == sorted(sorted(v) for v in want))
    print('p5', p, 'groups', cnt, 'fingerprints', len(blocks), 'all collisions')
    for row in want:
        check(len({tags[k] for k in row}) == len(row))
        print(' '.join(row), 'distinct tags', len(row))


def tagcase(j):
    G = next(all5(5, str(j)))[1]
    if smallcert(G) != RECEIPTS[j]:
        print('SIGNATURE_MISMATCH', j)
        sys.exit(3)


def mutations():
    import re
    source = Path(__file__).read_text('ascii')
    flags = []
    if sys.dont_write_bytecode:
        flags.append('-B')
    if sys.flags.no_site:
        flags.append('-S')
    if sys.flags.optimize:
        flags.append('-' + 'O' * sys.flags.optimize)
    with tempfile.TemporaryDirectory() as root:
        for j in sorted(RECEIPTS):
            tagcase(j)
            pat = r"(?<![0-9])%d: '([^']+)'" % j
            matches = list(re.finditer(pat, source))
            check(len(matches) == 1)
            match = matches[0]
            tokens = match.group(1).split()
            changed = source[:match.start(1)] + ' '.join(tokens[:-1]) + source[match.end(1):]
            check(sum(a != b for a, b in zip(source.splitlines(), changed.splitlines())) == 1)
            child = Path(root, 'variant_%d.py' % j)
            child.write_bytes(changed.encode('ascii'))
            proc = subprocess.run([sys.executable] + flags + [str(child), 'one', str(j)],
                                  capture_output=True, timeout=120)
            check(proc.returncode == 3 and not proc.stderr)
            check(proc.stdout == ('SIGNATURE_MISMATCH %d\n' % j).encode('ascii'))
            print('killed', j, tokens[-1])


if __name__ == '__main__':
    try:
        if sys.argv[1:2] == ['one']:
            tagcase(int(sys.argv[2]))
        elif sys.argv[1:] == ['mutate']:
            mutations()
        else:
            for prime in (5, 7):
                run(prime)
    except Bad:
        print('MATH_FAIL')
        sys.exit(4)
