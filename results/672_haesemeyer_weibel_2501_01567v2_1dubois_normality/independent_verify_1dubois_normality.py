"""Independent exact presentations and branch tests. Use --mutate for physical one-line tests."""
import itertools
from pathlib import Path
from fractions import Fraction as Q
import subprocess
import sys
import tempfile


class Rejected(Exception):
    pass


def need(ok, label):
    if not ok:
        raise Rejected(label)


def add(v, i, a):
    v[i] = v.get(i, 0) + a
    if v[i] == 0:
        del v[i]


def rank(rows):
    basis = {}
    for row in rows:
        v = {i: Q(x) for i, x in row.items() if x}
        while v:
            p = min(v)
            z = v[p]
            if p not in basis:
                basis[p] = {i: Q(x, z) for i, x in v.items()}
                break
            for i, a in basis[p].items():
                add(v, i, -z * a)  # @elim
    return len(basis)


def project(v, cols):
    out = {}
    for i, a in v.items():
        for j, b in cols[i].items():
            add(out, j, a * b)
    return out


def pure_mons(d, colors):
    if d < 0:
        return []
    if d == 0:
        return [()]
    return [m for m in itertools.combinations_with_replacement(range(len(colors)), d)
            if len({colors[i] for i in m}) == 1]


def glued(dims):
    col = [b for b, n in enumerate(dims) for _ in range(n)]
    ids = range(len(col))
    pairs = [(i, j) for i in ids for j in ids if i < j and col[i] != col[j]]
    dims_seen = []
    for d in range(1, 6):
        mons = pure_mons(d - 1, col)
        basis = [(m, j) for m in mons for j in ids]
        images = {}
        det = {}
        rels = []
        for m, j in basis:
            visible = not m or col[m[0]] == col[j]  # @branch
            images[m, j] = {(m, j): 1} if visible else {}
            w = {}
            if len(m) == 1 and m[0] != j:
                i = m[0]
                sign = 1 if i < j else -1  # @wedge
                w[min(i, j), max(i, j)] = sign
            det[m, j] = w
        for t in pure_mons(d - 2, col):
            for i, j in pairs:
                v = {}
                if not t or col[t[0]] == col[i]:
                    add(v, (tuple(sorted(t + (i,))), j), 1)  # @leib1
                if not t or col[t[0]] == col[j]:
                    add(v, (tuple(sorted(t + (j,))), i), 1)  # @leib2
                rels.append(v)
        need(all(not project(r, images) for r in rels), 'branch factors')
        need(all(not project(r, det) for r in rels), 'd factors')
        r = rank(rels)
        z = len(basis) - r - rank(images.values())  # @null
        need(z == (len(pairs) if d == 2 else 0), 'glued kernel')
        if d == 2:
            cross = [{((i,), j): 1} for i, j in pairs]
            need(rank(rels + cross) == r + len(pairs), 'cross independent')
            need([project(w, det) for w in cross] == [{ij: 1} for ij in pairs], 'orientation')
        if d == 3:
            multiples = [{(tuple(sorted((h, i))), j): 1} for i, j in pairs for h in ids if col[h] == col[i]]
            need(rank(rels + multiples) == r, 'annihilator')
        dims_seen.append(z)
    return dims_seen


def sparse(u):
    return {i: a for i, a in enumerate(u) if a}


def semigroup(gens, lhs, rhs, upper, membership, expected, witness):
    # Use a fine multidegree in a monomial hypersurface, then map to logarithmic forms in the torus.
    relwt = tuple(sum(a * g[j] for a, g in zip(lhs, gens)) for j in range(len(upper)))
    need(relwt == tuple(sum(a * g[j] for a, g in zip(rhs, gens)) for j in range(len(upper))), 'relation degree')
    nz = []
    for w in itertools.product(*(range(x + 1) for x in upper)):
        diff = lambda a, b: tuple(x - y for x, y in zip(a, b))
        inds = [i for i, g in enumerate(gens) if membership(diff(w, g))]
        cols = {i: sparse(gens[i]) for i in inds}
        rels = []
        if membership(diff(w, relwt)):
            vec = sparse(tuple(a - b for a, b in zip(lhs, rhs)))  # @bin
            need(set(vec) <= set(inds) and not project(vec, cols), 'Jacobian factors')
            rels.append(vec)
        kdim = len(inds) - rank(rels) - rank(cols.values())
        need(kdim == expected(w), 'toric kernel')
        if kdim:
            nz.append(w)
        if w == witness[0]:
            v = sparse(witness[1])
            need(set(v) <= set(inds) and not project(v, cols) and rank(rels + [v]) > rank(rels), 'toric class')
    return nz


def toric():
    cusp = ((2,), (3,))  # @cusp
    c = semigroup(cusp, (3, 0), (0, 2), (15,), lambda w: w[0] == 0 or w[0] >= 2,
                  lambda w: int(w in [(5,), (7,)]), ((5,), (3, -2)))  # @cuspclass
    pinch = ((0, 1), (1, 1), (2, 0))  # @pinch
    def mem(w):
        a, b = w
        return a >= 0 and b >= 0 and (b > 0 or a % 2 == 0)  # @face
    def pred(w):
        a, b = w
        return int(b == 2 and a >= 3 and a % 2 == 1)  # @pinchker
    p = semigroup(pinch, (0, 2, 0), (2, 0, 1), (12, 8), mem, pred, ((3, 2), (2, -2, 1)))  # @pinchclass
    return len(c), len(p)


def unit(n, j):
    return tuple(int(i == j) for i in range(n))


def prod(a, b, rule):
    n = len(rule)
    z = [0] * (2 * n - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            z[i + j] += x * y  # @conv
    for p in range(len(z) - 1, n - 1, -1):
        for i, c in enumerate(rule):
            z[p - n + i] += c * z[p]  # @reduce
    return tuple(z[:n])


def split(rule, conjugates):
    n = len(rule)
    base = [unit(n, i) for i in range(n)]
    mul = lambda a, b: prod(a, b, rule)
    powers = []
    for root in conjugates:
        p = [base[0]]
        for _ in range(n):
            p.append(mul(p[-1], root))
        rhs = tuple(sum(rule[i] * p[i][j] for i in range(n)) for j in range(n))
        need(p[n] == rhs, 'conjugate polynomial')
        powers.append(p)
    # Matrix of the field-splitting evaluation; full Q-rank and multiplication of basis vectors.
    cols = {}
    for i, j in itertools.product(range(n), repeat=2):
        vals = [mul(base[i], p[j]) for p in powers]  # @eval
        cols[i, j] = sparse(sum(vals, ()))
    need(rank(cols.values()) == n * n, 'split isomorphism')
    for (i, j), (h, l) in itertools.product(cols, repeat=2):
        x = mul(base[i], base[h])
        y = mul(base[j], base[l])
        raw = {(v, w): u * z for v, u in enumerate(x) for w, z in enumerate(y)}
        target = {}
        for r in range(n):
            aa = tuple(cols[i, j].get(n * r + v, 0) for v in range(n))
            bb = tuple(cols[h, l].get(n * r + v, 0) for v in range(n))
            for v, z in enumerate(mul(aa, bb)):
                add(target, n * r + v, z)
        need(project(raw, cols) == target, 'evaluation multiplicativity')
    # In normalized coordinates, multiplication in localized product L(t)^n is componentwise.
    # An idempotent's derivative is forced to zero by the invertible diagonal map 2e-1.
    for i in range(n):
        e = base[i]
        scal = tuple(2 * x - 1 for x in e)  # @idemunit
        need(all(x * x == 1 for x in scal), 'idempotent unit')
        for j in range(n):
            h = base[j]
            both = tuple(x * y for x, y in zip(e, h))  # @orth
            need(both == (e if i == j else (0,) * n), 'orthogonal supports')
            if i != j:
                # f=e*t, g=h*t; column of f*dg in t dt is e*h.
                need(not any(both), 'generic annihilation')
    return base, mul


def field_curve(rule, conjugates):
    base, mul = split(rule, conjugates)
    n = len(rule)
    ker = []
    for d in range(1, 7):
        coeff = base if d >= 2 else base[:1]
        cols = {(i, j): sparse(mul(a, b)) for i, a in enumerate(coeff) for j, b in enumerate(base)}
        rels = []
        for u in ([] if d < 2 else base[:1] if d == 2 else base):
            for i in range(1, n):
                for j in range(i, n):
                    v = {}
                    def term(c, h, a):
                        for idx, x in enumerate(c):
                            add(v, (idx, h), a * x)
                    term(mul(u, base[i]), j, 1)  # @left1
                    term(mul(u, base[j]), i, 1)  # @left2
                    s = mul(base[i], base[j])
                    term(mul(u, s), 0, -1)  # @right1
                    for h, x in enumerate(s):
                        term(u, h, -x)  # @right2
                    need(not project(v, cols), 'curve relations')
                    rels.append(v)
        kdim = len(cols) - rank(cols.values()) - rank(rels)
        need(kdim == (n * (n - 1) // 2 if d == 2 else 0), 'field kernel')
        if d == 2:
            anti = [{(i, j): 1, (j, i): -1} for i in range(n) for j in range(i + 1, n)]
            need(all(not project(a, cols) for a in anti), 'curve generic kernel')
            need(rank(rels + anti) == rank(rels) + kdim, 'curve exact basis')
        ker.append(kdim)
    return ker


def dual_jet():
    # u is transcendental. At u=q evaluate dual jets (h(q), h'(q), v), with v in a 2-dim V.
    # The section-dependent projection kills the scalar derivative but retains the V directions.
    a, b = (2, 3, (5, 7)), (-1, 5, (11, -3))
    def pmul(x, y):
        r, rp, v = x
        s, sp, w = y
        return r * s, r * sp + s * rp, tuple(r * j + s * i for i, j in zip(v, w))  # @jet
    def delta(x):
        return x[2]  # @delta
    need(pmul(a, b) == (-2, 7, (17, -13)), 'jet product')
    need(delta((2, 3, (0, 0))) == (0, 0), 'scalar derivative projection')
    need(delta((0, 0, (0, 1))) == (0, 1), 'vertical unit')
    f, g = (0, 0, (1, 2)), (0, 0, (3, -1))
    wedge = lambda x, y: x[0] * y[1] - x[1] * y[0]  # @det
    need(wedge(delta(f), delta(g)) == -7 and f[0] == 0, 'fiber exterior')
    need(wedge(delta(pmul(a, f)), delta(g)) == -14, 'lifted coefficient')


def run():
    need(rank([{0: 2, 1: 3}, {0: 4, 1: 6}, {0: -1, 2: 5}]) == 2, 'rational rank')
    dual_jet()
    g = [(1, 1), (1, 3), (2, 2), (2, 3), (1, 2, 2), (1, 1, 1, 1)]
    glued_out = [glued(d)[1] for d in g]
    tor = toric()
    q = field_curve((2, 0), [(0, 1), (0, -1)])  # @quadratic
    c = field_curve((1, 2, -1), [(0, 1, 0), (-2, 0, 1), (1, -1, -1)])  # @cyclic
    print('glued degree-2 kernels:', *glued_out, '; all other tested degrees zero')
    print('cusp and pinch nonzero weights:', *tor)
    print('quadratic graded kernels:', *q, '; cyclic cubic:', *c)
    print('PASS: exact ranks, exterior detector, scalar lift, localization and splitting')


# Each tuple edits ONLY the named mathematical source line; a missing anchor is fatal.
MUT = [
    ('elim', '-z * a', '-z * a if i == p else z * a', 'rational rank'),
    ('branch', '== col[j]', '!= col[j]', 'branch factors'),
    ('wedge', 'else -1', 'else 1', 'd factors'),
    ('leib1', 'j), 1', 'j), -1', 'd factors'),
    ('leib2', 'i), 1', 'i), 0', 'd factors'),
    ('null', '- r -', '+ r -', 'glued kernel'),
    ('bin', 'a - b', 'a + b', 'Jacobian factors'),
    ('cusp', '(3,)', '(4,)', 'relation degree'),
    ('cuspclass', '(3, -2)', '(2, -3)', 'toric class'),
    ('pinch', '(2, 0)', '(3, 0)', 'relation degree'),
    ('face', 'b > 0', 'b > 1', 'Jacobian factors'),
    ('pinchker', 'a >= 3', 'a >= 5', 'toric kernel'),
    ('pinchclass', '(2, -2, 1)', '(2, -1, 1)', 'toric class'),
    ('conv', '+= x * y', '-= x * y', 'curve relations'),
    ('reduce', '+= c * z[p]', '-= c * z[p]', 'conjugate polynomial'),
    ('eval', 'p[j]', 'p[0]', 'split isomorphism'),
    ('idemunit', '2 * x - 1', '2 * x + 1', 'idempotent unit'),
    ('orth', 'x * y', 'x + y', 'orthogonal supports'),
    ('left1', 'j, 1', 'j, -1', 'curve relations'),
    ('left2', 'i, 1', 'i, 0', 'curve relations'),
    ('right1', '0, -1', '0, 1', 'curve relations'),
    ('right2', 'h, -x', 'h, x', 'curve relations'),
    ('jet', 'r * j + s * i', 'r * j - s * i', 'jet product'),
    ('delta', 'x[2]', '(x[1], x[2][1])', 'scalar derivative projection'),
    ('det', '- x[1]', '+ x[1]', 'fiber exterior'),
    ('quadratic', '(0, -1)', '(0, 1)', 'split isomorphism'),
    ('cyclic', '(1, -1, -1)', '(1, -1, 1)', 'conjugate polynomial'),
]


def mutate():
    raw = Path(__file__).read_bytes().decode('ascii')
    src = raw.splitlines(True)
    with tempfile.TemporaryDirectory(prefix='verify-physical-') as tmp:
        for tag, old, new, diagnostic in MUT:
            inds = [i for i, s in enumerate(src) if s.rstrip().endswith('# @' + tag)]
            need(len(inds) == 1, 'mutation anchor ' + tag)
            idx = inds[0]
            need(src[idx].count(old) == 1, 'mutation substitution ' + tag)
            lines = src.copy()
            lines[idx] = lines[idx].replace(old, new)
            need(sum(a != b for a, b in zip(lines, src)) == 1, 'one physical line')
            path = Path(tmp).joinpath(tag + '.py')
            path.write_bytes(''.join(lines).encode('ascii'))
            child = [sys.executable]
            if sys.dont_write_bytecode:
                child.append('-B')
            if sys.flags.no_site:
                child.append('-S')
            child.extend(['-O'] * sys.flags.optimize)
            flags = (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)
            mode = ''.join(map(str, flags))
            p = subprocess.run(child + [str(path), '--child', mode], capture_output=True, timeout=90)
            need(p.returncode == 23 and p.stdout == ('FAIL ' + diagnostic + '\n').encode() and p.stderr == b'',
                 'mutant ' + tag + ': ' + repr((p.returncode, p.stdout, p.stderr)))
            print('KILLED', tag, '23', diagnostic)
    print('PASS:', len(MUT), 'physical single-line mathematical mutants; 0 survivors; child stderr empty')


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    try:
        if sys.argv[1:] == ['--mutate']:
            mutate()
        elif len(sys.argv) == 3 and sys.argv[1] == '--child':
            flags = (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)
            need(sys.argv[2] == ''.join(map(str, flags)), 'child flags')
            run()
        else:
            need(len(sys.argv) == 1, 'arguments')
            run()
    except Rejected as e:
        print('FAIL', e)
        return 23
    return 0


if __name__ == '__main__':
    sys.exit(main())
