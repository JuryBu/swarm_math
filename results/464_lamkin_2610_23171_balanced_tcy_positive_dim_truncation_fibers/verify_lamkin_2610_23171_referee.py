"""Exact blind checks for a graded path algebra over Q; no author code."""
import ast
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile
from functools import lru_cache


class Fault(Exception):
    pass


def ck(ok, name):
    if not ok:
        raise Fault(name)


def add(v, key, x):
    v[key] = v.get(key, 0) + x
    if not v[key]:
        del v[key]


def rank(columns):
    """Fraction-free sparse echelon over Q, with content removal."""
    piv = {}
    for col in columns:
        v = dict(col)
        while v:
            j = min(v)
            if j not in piv:
                piv[j] = v
                break
            w = piv[j]
            x, y = v[j], w[j]
            g = math.gcd(x, y)
            x, y = x // g, y // g
            v = {i: a * y for i, a in v.items()}
            for i, a in w.items():
                add(v, i, -x * a)
            g = 0
            for a in v.values():
                g = math.gcd(g, a)
            if g > 1:
                v = {i: a // g for i, a in v.items()}
    return len(piv)


class Case:
    def __init__(self, n, m, d):
        self.n, self.m, self.d = n, m, d
        source, target, eps, star = {}, {}, {}, {}
        old = []
        for i, h in itertools.product(range(n), range(m)):
            j = (i + 1) % n
            x, y = ('x', i, h), ('y', j, h)
            source[x], target[x] = i, j
            source[y], target[y] = j, i
            eps[x], eps[y] = 1, -1
            star[x], star[y] = y, x
            old.extend((x, y))
        arrows = sorted(old)
        if d == 3:
            for i in range(n):
                u = ('t', i, 0)
                source[u], target[u] = i, i
                arrows.append(u)
        self.s, self.t, self.ar, self.old = source, target, arrows, old
        self.e, self.star = eps, star
        self.v = [('v', i, 0) for i in range(n)]
        self.r = [('r', i, 0) for i in range(n)]
        self.w = [('w', i, 0) for i in range(n)] if d == 3 else []
        self.c = {a: ('c' + a[0], a[1], a[2]) for a in old} if d == 3 else {}
        self.gens = [self.v, arrows, self.r + list(self.c.values()), self.w]
        for i in range(n):
            for b in (self.v[i], self.r[i], ('w', i, 0)):
                source[b], target[b] = i, i
        for a, b in self.c.items():
            source[b], target[b] = source[a], target[a]
        self.rel = {}
        for i, r in enumerate(self.r):
            self.rel[r] = {(a, star[a]): eps[a] for a in old if target[a] == i}
        for a, b in self.c.items():
            self.rel[b] = {(('t', target[a], 0), a): 1, (a, ('t', source[a], 0)): -1}
        self.rules = {}
        for b, rel in self.rel.items():
            if b[0] == 'r':
                head = next(w for w in rel if w[0][0] == 'x' and w[0][2] == 0)
            else:
                head = next(w for w in rel if w[0][0] == 't')
            self.rules[head] = {w: -z for w, z in rel.items() if w != head}
        self.inspect_arrows()
        self.sym = self.make_d()
        self.dual()

    def inspect_arrows(self):
        n, m = self.n, self.m
        for a in self.old:
            b = self.star[a]
            ck(self.star[b] == a and b != a and self.e[b] == -self.e[a], 'star and orientation')
            ck((self.s[b], self.t[b]) == (self.t[a], self.s[a]), 'opposite incidence')
            delta = 1 if a[0] == 'x' else -1
            ck(self.t[a] == (self.s[a] + delta) % n, 'cyclic endpoints')
        for i in range(n):
            k = 2 * m + self.d - 2
            ck(sum(self.s[a] == i for a in self.ar) == k, 'out-degree')
            ck(sum(self.t[a] == i for a in self.ar) == k, 'in-degree')
            r = self.rel[self.r[i]]
            ck(len(r) == 2 * m, 'mesh arity')
            for (a, b), z in r.items():
                ck(self.t[a] == i == self.s[b] and self.s[a] == self.t[b], 'quadratic loop')
                ck(z == (1 if a[0] == 'x' else -1) and self.star[a] == b, 'mesh signs')

    @lru_cache(None)
    def raw(self, i, k):
        if not k:
            return ((),)
        return tuple(w + (a,) for a in self.ar if self.s[a] == i for w in self.raw(self.t[a], k - 1))

    @lru_cache(None)
    def paths(self, i, k):
        return tuple(w for w in self.raw(i, k) if all(w[j:j+2] not in self.rules for j in range(k - 1)))

    @lru_cache(None)
    def norm(self, w):
        for j in range(len(w) - 1):
            repl = self.rules.get(w[j:j+2])
            if repl is not None:
                ans = {}
                for v, z in repl.items():
                    for u, b in self.norm(w[:j] + v + w[j+2:]).items():
                        add(ans, u, z * b)
                return ans
        return {w: 1}

    def hilbert(self, lim):
        n, m, d = self.n, self.m, self.d
        h = [[int(i == j) for j in range(n)] for i in range(n)]
        prev = [[0] * n for _ in range(n)]
        accum = [[0] * n for _ in range(n)]
        for k in range(lim + 1):
            new = [[0] * n for _ in range(n)]
            expected = [[0] * n for _ in range(n)]
            for i, j in itertools.product(range(n), repeat=2):
                accum[i][j] += h[i][j]
                expected[i][j] = h[i][j] if d == 2 else accum[i][j]
                new[i][j] = m * (h[(i-1) % n][j] + h[(i+1) % n][j]) - prev[i][j]
            for j in range(n):
                raw = self.raw(j, k)
                normal = self.paths(j, k)
                cnt = [sum((self.t[w[0]] if w else j) == i for w in normal) for i in range(n)]
                ck(cnt == [v[j] for v in expected], 'matrix Hilbert')
                # Rank of all context multiples of defining relations in FREE path space.
                cs = []
                for pos in range(k - 1):
                    for v in self.raw(j, pos):
                        vtop = self.t[v[0]] if v else j
                        for b, rr in self.rel.items():
                            if self.s[b] != vtop:
                                continue
                            for u in self.raw(self.t[b], k - 2 - pos):
                                col = {u + w + v: z for w, z in rr.items()}
                                cm = {}
                                for w, z in col.items():
                                    for x, y in self.norm(w).items():
                                        add(cm, x, z * y)
                                ck(not cm, 'ideal kills normal form')
                                cs.append(col)
                ck(len(raw) - rank(cs) == len(normal), 'free relation rank')
            prev, h = h, new

    def make_d(self):
        s, t, V = self.s, self.t, self.v
        D = {}
        for a in self.ar:
            D[a] = {((a,), V[s[a]], ()): 1, ((), V[t[a]], (a,)): -1}
        for b, rr in self.rel.items():
            out = {}
            for (a, c), z in rr.items():
                add(out, ((a,), c, ()), z)
                add(out, ((), a, (c,)), z)
            D[b] = out
        for i, w in enumerate(self.w):
            r, u = self.r[i], ('t', i, 0)
            out = {((u,), r, ()): 1, ((), r, (u,)): -1}
            for a in self.old:
                if t[a] == i:
                    b, z = self.star[a], self.e[a]
                    add(out, ((a,), self.c[b], ()), -z)
                    add(out, ((), self.c[a], (b,)), -z)
            D[w] = out
        return D

    def dual(self):
        # Signed bijections K_j^* -> K_{d-j}; transpose interchanges left/right words.
        F = {}
        for i, v in enumerate(self.v):
            r = self.r[i]
            if self.d == 2:
                F[v], F[r] = (1, r), (-1, v)
            else:
                w, t = self.w[i], ('t', i, 0)
                F[v], F[t], F[r], F[w] = (1, w), (-1, r), (-1, t), (1, v)
        for a in self.old:
            e, b = self.e[a], self.star[a]
            if self.d == 2:
                F[a] = (-e, b)
            else:
                F[a], F[self.c[a]] = (e, self.c[b]), (-e, b)
        for j in range(self.d + 1):
            ck({F[g][1] for g in self.gens[j]} == set(self.gens[self.d-j]), 'duality bijections')
        for j in range(self.d):
            for b in self.gens[j]:
                z, x = F[b]
                left = {k: z * v for k, v in self.sym[x].items()}
                right = {}
                for a in self.gens[j+1]:
                    g, y = F[a]
                    for (p, t, q), v in self.sym[a].items():
                        if t == b:
                            add(right, (q, y, p), g * v)
                ck(left == right, 'bimodule duality signs and placements')

    def homogeneous(self, N):
        last = None
        ranks, sizes = [], []
        target_dim = sum(len(self.paths(i, N)) for i in range(self.n))
        for j in range(self.d + 1):
            matrix = {}
            for b in self.gens[j]:
                for k in range(N - j + 1):
                    for i in range(self.n):
                        for v in self.paths(i, k):
                            if (self.t[v[0]] if v else i) != self.s[b]:
                                continue
                            for u in self.paths(self.t[b], N - j - k):
                                col = {}
                                if not j:
                                    for w, h in self.norm(u + v).items():
                                        col[(i, w)] = h
                                else:
                                    for (l, x, r), z in self.sym[b].items():
                                        for ul, h in self.norm(u + l).items():
                                            for rv, g in self.norm(r + v).items():
                                                add(col, (ul, x, rv), z * h * g)
                                if last is not None:
                                    comp = {}
                                    for a, val in col.items():
                                        for key, h in last[a].items():
                                            add(comp, key, val * h)
                                    ck(not comp, 'd squared')
                                matrix[(u, b, v)] = col
            ranks.append(rank(matrix.values()))
            sizes.append(len(matrix))
            last = matrix
        ck(ranks[0] == target_dim, 'multiplication onto')
        for j in range(self.d + 1):
            following = ranks[j+1] if j < self.d else 0
            ck(ranks[j] + following == sizes[j], 'exact homogeneous bimodule complex')

    def lin(self, p, left):
        rows = []
        for rr in self.rel.values():
            row = {}
            for (a, b), z in rr.items():
                if left:
                    add(row, b, z * p[a])
                else:
                    add(row, a, z * p[b])
            rows.append(row)
        return rows

    def geom(self):
        ar, n, m = self.ar, self.n, self.m
        p = {a: int(a[0] == 'x' and a[2] == 0) for a in ar}
        K = [a for a in ar if a[0] == 'y' and a[2] == 0 or a[0] == 't']
        for left in (False, True):
            rows = self.lin(p, left)
            ck(rank(rows) == len(K), 'special fiber rank')
            ck(all(a in K for row in rows for a in row), 'special coordinate kernel')
            gauge = [a for a in ar if p[a]]
            block = self.s if left else self.t
            ck({block[a] for a in gauge} == set(range(n)), 'one frame per block')
            free = [a for a in ar if a not in K and not p[a]]
            ck(len(free) == (2 * m - 2) * n, 'affine chart dimension')
            for j in range(len(free) + 1):
                q = dict(p)
                if j < len(free):
                    q[free[j]] = 1
                    ck(q != p and all(q[a] == p[a] == 1 for a in gauge), 'distinct after fixing frame')
                for r in self.rel.values():
                    f = sum(z * (p[a] * q[b] if left else q[a] * p[b]) for (a, b), z in r.items())
                    ck(f == 0, 'witness satisfies multilinear relations')
                for ends in (self.s, self.t):
                    ck(all(any(q[a] for a in ar if ends[a] == i) for i in range(n)), 'strong extension')
        if self.d == 2:
            # Check every 0/1 support in the small cases, without assuming a generic old point.
            for mask in range(1, 1 << len(ar)):
                p = {a: (mask >> j) & 1 for j, a in enumerate(ar)}
                if not all(any(p[a] for a in ar if f[a] == i) for f in (self.s, self.t) for i in range(n)):
                    continue
                for left in (False, True):
                    rows = self.lin(p, left)
                    ck(rank(rows) == n, 'all support ranks')
                    for i, row in enumerate(rows):
                        b = self.s if left else self.t
                        ck(row and all(b[a] == i for a in row), 'row block')
            # n<=2: every arrow from a given source has the same target.
            if n <= 2:
                ck(all(len({self.t[a] for a in ar if self.s[a] == i}) == 1 for i in range(n)),
                   'projective product entire')


def check():
    for n, d in itertools.product((1, 2, 3), (2, 3)):
        c = Case(n, 2, d)
        c.hilbert(4 if d == 2 else 3)
        for N in range(4):
            c.homogeneous(N)
        c.geom()
    print('6 cases; raw ideal ranks, matrix Hilbert, exact pieces N=0..3, dual chains and both fibers: PASS')


# End of mathematical kernel.
CHANGES = [
    ('orientation', 'eps[x], eps[y] = 1, -1', 'eps[x], eps[y] = -1, 1'),
    ('pairing involution', 'star[x], star[y] = y, x', 'star[x], star[y] = y, y'),
    ('cyclic step', 'j = (i + 1) % n', 'j = i'),
    ('missing pair', 'if target[a] == i}', 'if target[a] == i and a[2] != 1}'),
    ('odd inverse relation', 'eps[a] for a in old', '1 for a in old'),
    ('central commutator', "source[a], 0)): -1}", "source[a], 0)): 1}"),
    ('rewrite relation', '{w: -z for w, z in rel', '{w: z for w, z in rel'),
    ('quadratic Hilbert term', ' - prev[i][j]', ' + prev[i][j]'),
    ('double Hilbert adjacency', 'm * (h[(i-1)', '(m + 1) * (h[(i-1)'),
    ('polynomial convolution', 'else accum[i][j]', 'else h[i][j]'),
    ('boundary of arrow', 'V[t[a]], (a,)): -1', 'V[t[a]], (a,)): 1'),
    ('right quadratic split', 'add(out, ((), a, (c,)), z)', 'add(out, ((), a, (c,)), -z)'),
    ('left quadratic split', 'add(out, ((a,), c, ()), z)', 'add(out, ((a,), c, ()), 2 * z)'),
    ('cubic mesh suffix', '((), r, (u,)): -1', '((), r, (u,)): 1'),
    ('cubic central prefix', 'self.c[b], ()), -z)', 'self.c[b], ()), z)'),
    ('cubic central suffix', 'self.c[a], (b,)), -z)', 'self.c[a], (b,)), z)'),
    ('2CY last sign', '(1, r), (-1, v)', '(1, r), (1, v)'),
    ('2CY symplectic form', 'F[a] = (-e, b)', 'F[a] = (e, b)'),
    ('3CY twist of T', '(1, w), (-1, r)', '(1, w), (1, r)'),
    ('3CY mesh dual', '(-1, t), (1, v)', '(1, t), (1, v)'),
    ('3CY old arrow form', '(e, self.c[b]), (-e, b)', '(-e, self.c[b]), (-e, b)'),
    ('3CY central relation dual', '(e, self.c[b]), (-e, b)', '(e, self.c[b]), (e, b)'),
    ('transpose without flipping', 'add(right, (q, y, p), g * v)', 'add(right, (p, y, q), g * v)'),
    ('left bilinear row', 'add(row, b, z * p[a])', 'add(row, b, z * p[b])'),
    ('right bilinear row', 'add(row, a, z * p[b])', 'add(row, a, z * p[a])'),
    ('central loop not killed', "or a[0] == 't']", "or a[0] == 'u']"),
    ('wrong fixed transition', "int(a[0] == 'x' and a[2] == 0)", "int(a[0] == 'y' and a[2] == 0)"),
    ('unnormalized fiber dimension', '(2 * m - 2) * n', '(2 * m - 1) * n'),
    ('dual degree target', 'F[a] = (-e, b)', 'F[a] = (-e, a)'),
    ('cubic end sign', '(-1, t), (1, v)', '(-1, t), (-1, v)'),
]


def mutations(original):
    pre, post = original.split('# End of mathematical kernel.', 1)
    seen = set()
    with tempfile.TemporaryDirectory() as out:
        p = pathlib.Path(out).joinpath('case.py')
        for name, old, new in CHANGES:
            ck(pre.count(old) == 1 and old != new, 'mutation locating ' + name)
            bad = pre.replace(old, new) + '# End of mathematical kernel.' + post
            ck(bad not in seen, 'duplicate variant')
            seen.add(bad)
            ck(max(map(len, bad.splitlines())) <= 115, 'mutant formatting ' + name)
            p.write_bytes(bad.encode('ascii'))
            cmd = [sys.executable, '-B', '-S'] + (['-O'] if sys.flags.optimize else []) + [str(p)]
            cp = subprocess.run(cmd, capture_output=True)
            ck(cp.returncode == 3 and cp.stdout.startswith(b'REFUSED: ') and not cp.stderr,
               'surviving/crashed mutation ' + name + ' ' + str(cp.stdout[:100]) + ' ' + str(cp.stderr[:80]))
    print('physical mathematical mutations refused: %d/%d' % (len(seen), len(CHANGES)))


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    raw = pathlib.Path(__file__).read_bytes()
    ck(raw.isascii() and b'\r' not in raw and raw.endswith(b'\n') and not raw.startswith(b'#!'), 'encoding')
    ck(max(map(len, raw.splitlines())) <= 115, 'line limit')
    src = raw.decode('ascii')
    for node in ast.walk(ast.parse(src)):
        ck(not isinstance(node, (ast.Div, ast.Assert)), 'prohibited syntax')
        ck(not isinstance(node, ast.Constant) or not isinstance(node.value, float), 'floating literal')
    check()
    if sys.argv[1:] == ['--mutations']:
        mutations(src)
    else:
        ck(not sys.argv[1:], 'arguments')


if __name__ == '__main__':
    try:
        main()
    except Fault as exc:
        print('REFUSED: ' + str(exc))
        sys.exit(3)
