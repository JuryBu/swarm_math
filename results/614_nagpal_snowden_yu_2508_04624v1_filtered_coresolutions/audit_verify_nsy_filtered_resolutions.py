"""Independent finite controls; run with -B -S, optionally --mutate. No network or input files."""
import ast
import itertools as it
import math
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction
from pathlib import Path


class Refutation(Exception):
    pass


def demand(cond, label):
    if not cond:
        raise Refutation(label)


def red(x, p):
    return x % p if p else Fraction(x)


def rref(rows, p):
    basis = {}
    for row in rows:
        w = [red(x, p) for x in row]
        for i in sorted(basis):
            if w[i]:
                a = w[i]
                w = [red(y - a * z, p) for y, z in zip(w, basis[i])]
        i = next((i for i, y in enumerate(w) if y), None)
        if i is not None:
            inv = pow(w[i], -1, p) if p else Fraction(1, w[i])
            basis[i] = [red(y * inv, p) for y in w]
    return list(basis.values())


def vec(n, *pairs):
    v = [0] * n
    for i, x in pairs:
        v[i] += x
    return v


def mul(a, b):
    return tuple(a[j] for j in b)  # M01


def inv(a):
    return tuple(a.index(i) for i in range(len(a)))


def swaps(n):
    for j in range(n - 1):
        a = list(range(n))
        a[j:j + 2] = [j + 1, j]
        yield tuple(a)


def act(h, v):
    return tuple(v[h.index(i)] for i in range(len(h)))  # M02


def torsors(n, p):
    # Work on one free ordering torsor. A vector is a list of coefficients in E=k^n.
    # Invariance forces coefficient at h to be h(v); coinvariant coordinate is h^{-1}(v).
    H = list(it.permutations(range(n)))
    unit = H[0]
    basis = [tuple(vec(n, (i, 1))) for i in range(n)]
    aug = [tuple(vec(n, (j, 1), (0, -1))) for j in range(1, n)]
    lifts = []
    for v in basis + aug:
        tab = {h: act(h, v) for h in H}
        equal = all(tab[mul(g, h)] == act(g, tab[h]) for g in swaps(n) for h in H)
        demand(equal and tab[unit] == v, 'diagonal invariance and evaluation')
        for h in H:
            recovered = act(inv(h), tab[h])  # M03
            demand(recovered == v, 'coinvariant transport')
        norm_at_unit = tab[unit]  # M04
        demand(norm_at_unit == v, 'unaveraged norm is inverse on a free orbit')
        output = {red(sum(t), p) for t in tab.values()}  # M05
        expect = red(1 if v in basis else 0, p)
        demand(output == {expect}, 'augmentation commutes with norm')
        if v in aug:
            lifts.append(tab[unit])
    demand(len(rref(lifts, p)) == n - 1, 'kernel carried isomorphically')
    # Independent orbit traversal finds dimension of fixed and coinvariant permutation fibers.
    whole = set(it.product(H, range(n)))
    blocks = []
    while whole:
        seed = min(whole)
        orb = {(mul(g, seed[0]), g[seed[1]]) for g in H}  # M06
        demand(len(orb) == len(H) and orb <= whole, 'ordering orbit is free')
        demand(all(inv(h)[j] == inv(seed[0])[seed[1]] for h, j in orb), 'orbit transports same coefficient')
        blocks.append(orb)
        whole -= orb
    demand(len(blocks) == n, 'fixed / coinvariant dimension of regular tensor natural')
    projected = {red(sum(1 for h, j in b if h == unit), p) for b in blocks}  # M07
    demand(projected == {red(1, p)}, 'surjectivity on norm classes even if p divides n!')
    ordinary = red(sum(1 for _ in range(n)), p)  # M08
    demand((ordinary == 0) == bool(p and n % p == 0), 'untwisted invariants negative control')
    # Compare the wrong comparison inclusion invariants -> coinvariants to the right norm.
    image = red(len(H), p)  # M09
    raw = sum(1 for h, j in blocks[0] if inv(h)[j] == inv(unit)[0])
    demand(image == red(raw, p), 'naive comparison is multiplication by order')
    return len(H) * n


def shift(e, j, s):
    if e[j] == s:
        return None
    return tuple(x + (i == j) for i, x in enumerate(e))  # M10


def regular(N, n, s):
    # Basis (unordered marked set, internal monomial, label h, external monomial) -> P basis.
    H = list(it.permutations(range(n)))
    marks = list(it.combinations(range(N), n))
    def phi(B, a, h, b):
        f = tuple(B[i] for i in h)  # M11
        C = tuple(i for i in range(N) if i not in B)
        e = tuple(a[B.index(i)] if i in B else b[C.index(i)] for i in range(N))  # M12
        return f, e
    seen = set()
    for B, h, a, b in it.product(marks, H, it.product(range(s + 1), repeat=n),
                                 it.product(range(s + 1), repeat=N - n)):
        f, e = phi(B, a, h, b)
        demand(f == tuple(B[t] for t in h), 'identifies regular labels with ordering')
        demand(tuple(e[i] for i in B) == a, 'marked exponent positions')
        seen.add((f, e))
        C = tuple(i for i in range(N) if i not in B)
        for j in range(N):
            if j in B:
                a1 = shift(a, B.index(j), s)
                value = None if a1 is None else phi(B, a1, h, b)
            else:
                b1 = shift(b, C.index(j), s)
                value = None if b1 is None else phi(B, a, h, b1)
            e1 = shift(e, j, s)
            demand(value == (None if e1 is None else (f, e1)), 'regular A action')
            if e1 is not None:
                demand(e1[j] == e[j] + 1 and sum(e1) == sum(e) + 1, 'unit truncated shift')
        for g in swaps(N):
            B1 = tuple(sorted(g[i] for i in B))
            C1 = tuple(i for i in range(N) if i not in B1)
            rho = tuple(B1.index(g[i]) for i in B)
            sig = tuple(C1.index(g[i]) for i in C)
            h1 = mul(rho, h)  # M13
            pos = phi(B1, act(rho, a), h1, act(sig, b))
            unmarked = tuple(e[g.index(i)] for i in range(N))  # M14
            demand(pos == (tuple(g[i] for i in f), unmarked), 'G action across the transversal')
    target = set(it.product(it.permutations(range(N), n), it.product(range(s + 1), repeat=N)))
    demand(seen == target, 'regular induction gives every P coordinate exactly once')
    return len(seen)


def orbit(N, n, s):
    states = set()
    for B in it.combinations(range(N), n):
        C = tuple(i for i in range(N) if i not in B)
        for b in it.product(range(s + 1), repeat=len(C)):
            e = tuple(-1 if i in B else b[C.index(i)] for i in range(N))  # M15
            states.add(e)
    found = {}
    for e in sorted(states):
        key = tuple(e.count(j) for j in range(1, s + 1))  # M16
        demand(sum(key) == sum(i > 0 for i in e), 'positive exponent support count')
        if key in found:
            demand(e in found[key], 'one transitive orbit per multiplicity vector')
            continue
        reached = {tuple(e[i] for i in pi) for pi in it.permutations(range(N))}
        r = n + sum(key)  # M17
        stab = math.factorial(n) * math.prod(math.factorial(j) for j in key)  # M18
        oracle = math.comb(N, r) * math.factorial(r) // stab
        demand(len(reached) == oracle and reached <= states, 'Young subgroup fiber times supports')
        fixed = sum(tuple(e[i] for i in g) == e for g in it.permutations(range(N)))
        demand(fixed == stab * math.factorial(N - r), 'actual stabilizer count')
        if n:
            # Tensor the stabilizer fiber with its permutation module on the marked n points.
            marked = tuple(i for i, a in enumerate(e) if a < 0)
            decorated = set()
            for g in it.permutations(range(N)):
                gx = tuple(e[g.index(i)] for i in range(N))
                decorated.add((gx, g[marked[0]]))
            demand(len(decorated) == oracle * n, 'nontrivial induced coefficient fiber dimension')
            demand(all(gx[j] < 0 for gx, j in decorated), 'coefficient always transported to marked set')
        found[key] = reached
    demand(sum(map(len, found.values())) == len(states), 'exhaustive orbit partition')
    return len(states), len(found)


def layers(n, s, p):
    # L=ker(D#S_n -> k). Compute actual successive images of the variable operators.
    E = list(it.product(range(s + 1), repeat=n))
    H = list(it.permutations(range(n)))
    keys = list(it.product(E, H))
    idx = {a: i for i, a in enumerate(keys)}
    z = tuple(0 for _ in range(n))
    dim = len(keys)
    rows = []
    for i, (e, h) in enumerate(keys):
        if sum(e):
            rows.append(vec(dim, (i, 1)))
        elif h != H[0]:
            rows.append(vec(dim, (i, 1), (idx[z, H[0]], -1)))  # M19
    basis = rref(rows, p)
    current = dim - 1
    for t in range(n * s + 1):
        demand(len(basis) == current, 'm-adic dimension recurrence')
        for row in basis:
            for e in E:
                v = [row[idx[e, h]] for h in H]
                if sum(e) < t:
                    demand(not any(v), 'no term below layer')
                if sum(e) == t:
                    demand(not red(sum(v), p), 'degree-t augmentation kernel')
        images = []
        for j, w in it.product(range(n), basis):
            v = [0] * dim
            for i, c in enumerate(w):
                if c:
                    e, h = keys[i]
                    a = shift(e, j, s)
                    if a is not None:
                        v[idx[a, h]] += c  # M20
            images.append(v)
        nxt = rref(images, p)
        above = sum(sum(e) > t + 1 for e in E) * len(H)  # M21
        edge = sum(sum(e) == t + 1 for e in E) * (len(H) - 1)  # M22
        demand(len(nxt) == above + edge, 'independent Hilbert layer formula')
        current, basis = len(nxt), nxt
    demand(current == 0, 'nilpotence exhausts the free-cover kernel')
    return dim - 1


def pullback(p):
    # ... -> k -> E=k^3 -> F=k^3 -> k -> 0; middle map has rank 2, is not epic.
    # pi: U=k^4 -> F sends u to (u0+u3,u1+u3,u2). Use actual defining equation.
    def f(e):
        return (e[1], e[2], 0)  # M23
    def pi(u):
        return (u[0] + u[3], u[1] + u[3], u[2])  # M24
    def pb(a):
        e = a[:3]
        u = (-a[3] + e[1], e[2] - a[3], 0, a[3])  # M25
        return e, u
    es = [tuple(vec(4, (i, 1))) for i in range(4)]
    pairs = [pb(a) for a in es]
    demand(all(f(e) == pi(u) for e, u in pairs), 'pullback equation')
    demand(len(rref([e + u for e, u in pairs], p)) == 4, 'pullback basis independent')
    d1 = [u for e, u in pairs]
    d2 = [pi(u)[2] for u in es]  # M26
    demand(len(rref(d1, p)) == 3 and len(rref([d2], p)) == 1, 'spliced exact ranks')
    demand(all(sum(i * j for i, j in zip(u, d2)) == 0 for u in d1), 'following composition')
    demand(pairs[0] == ((1, 0, 0), (0, 0, 0, 0)), 'preceding arrow has zero lifted component')
    K = (-1, -1, 0, 1)  # M27
    demand(pairs[-1] == ((0, 0, 0), K) and pi(K) == (0, 0, 0), 'contractible identity on K')
    # Pushout original dual-numbers nonsplit 0->k->D->k->0 into k^2; lift along k->k+D.
    # Basis FY=(x0,x1,z0,z1,z2), eps*z0=x0, eps*z1=z2. Embed Y=(x0,z0).
    def eps(v):
        return (v[2], 0, 0, 0, v[3])  # M28
    def embed(y):
        return (y[0], 0, y[1], 0, 0)  # M29
    for y in [(1, 0), (0, 1)]:
        demand(eps(embed(y)) == embed((y[1], 0)), 'equivariance of monomorphism Y->FY')
    allv = [tuple(vec(5, (i, 1))) for i in range(5)]
    demand(all(not any(eps(eps(v))) for v in allv), 'lift defines D-module')
    demand(eps(allv[3]) == allv[4], 'regular summand in CZ')
    demand(len(rref([embed(y) for y in [(1, 0), (0, 1)]] + [allv[i] for i in (1, 3, 4)], p)) == 5,
           'cokernel with k submodule and regular quotient')
    return 2


def period(s, p):
    D = list(range(s + 1))
    maps = []
    for h in (1, s):
        cols = [vec(s + 1, (i + h, 1)) if i + h <= s else [0] * (s + 1) for i in D]  # M30
        maps.append(cols)
        demand(len(rref(cols, p)) == s + 1 - h, 'rank of truncated power map')
    terminal = maps[0]  # M33
    demand(len(rref(terminal, p)) == s and not any(v[0] for v in terminal), 'image equals augmentation ideal')
    if s > 1:
        demand(len(rref(maps[1], p)) != s, 'published rightmost x^s is not exact at augmentation')
    for i in range(1, 13):
        prev = maps[(i - 1) % 2]
        following = maps[i % 2]  # M31
        for v in prev:
            comp = [sum(a * col[j] for a, col in zip(v, following)) for j in D]
            demand(not any(comp), 'periodic maps compose to zero')
        demand(len(rref(prev, p)) + len(rref(following, p)) == len(D), 'exact at free terms')
        hom_diff = [v[0] for v in prev]  # M32
        demand(not any(hom_diff), 'Hom to residue field kills x and x^s')
    return 13


def run():
    totals = Counter()
    for p in (0, 2, 3, 5):
        for n in (2, 3, 5):
            totals['label_coefficients'] += torsors(n, p)
        for n, s in [(1, 3), (2, 1), (2, 2), (3, 1)]:
            totals['kernel_dimensions'] += layers(n, s, p)
        totals['diagram_examples'] += pullback(p)
        for s in range(1, 6):
            totals['periodic_degrees'] += period(s, p)
    for N, n, s in [(2, 0, 2), (3, 2, 2), (4, 3, 1)]:
        totals['regular_basis'] += regular(N, n, s)
    for N, n, s in [(4, 1, 2), (5, 2, 2), (6, 3, 1), (4, 0, 3)]:
        states, orbits = orbit(N, n, s)
        totals['decorations'] += states
        totals['orbits'] += orbits
    for key in sorted(totals):
        print(key, totals[key])
    print('PASS finite controls; the unbounded theorem is not machine-proved.')


# Each pair changes ONE expression in ONE executable line. Original syntax and constraints are checked first.
EDITS = [
    ('a[j] for j in b', 'b[j] for j in a'),
    ('v[h.index(i)]', 'v[h[i]]'),
    ('act(inv(h), tab[h])', 'tab[h]'),
    ('tab[unit]', 'tuple(len(H) * x for x in tab[unit])'),
    ('sum(t)', 't[0]'),
    ('g[seed[1]]', 'seed[1]'),
    ('if h == unit', 'if h != unit'),
    ('range(n)', 'range(n + 1)'),
    ('len(H)', '1'),
    ('(i == j)', '(i != j)'),
    ('B[i] for i in h', 'B[i] for i in reversed(h)'),
    ('a[B.index(i)]', 'a[0]'),
    ('mul(rho, h)', 'h'),
    ('e[g.index(i)]', 'e[i]'),
    ('-1 if i in B', '0 if i in B'),
    ('range(1, s + 1)', 'range(0, s)'),
    ('n + sum(key)', 'sum(key)'),
    ('math.factorial(n) *', '1 *'),
    ('(idx[z, H[0]], -1)', '(idx[z, H[0]], 1)'),
    ('+= c', '+= 0'),
    ('> t + 1', '> t'),
    ('(len(H) - 1)', 'len(H)'),
    ('e[1], e[2]', 'e[2], e[1]'),
    ('u[1] + u[3]', 'u[1]'),
    ('e[2] - a[3]', 'e[2] + a[3]'),
    ('pi(u)[2]', 'pi(u)[1]'),
    ('-1, -1, 0, 1', '-1, 1, 0, 1'),
    ('v[3])', 'v[4])'),
    ('y[1], 0, 0', '0, y[1], 0'),
    ('i + h <= s', 'i + h < s'),
    ('maps[i % 2]', 'maps[(i - 1) % 2]'),
    ('v[0]', 'v[-1]'),
    ('maps[0]', 'maps[1]'),
]


def source_guard(b):
    demand(b.isascii() and b.endswith(b'\n') and b'\r' not in b, 'source encoding')
    demand(not b.startswith(b'#!') and max(map(len, b.splitlines())) <= 115, 'source layout')
    for node in ast.walk(ast.parse(b)):
        demand(not isinstance(node, (ast.Div, ast.Assert)), 'prohibited syntax')
        demand(not isinstance(node, ast.Constant) or not isinstance(node.value, float), 'float literal')
        bad_attrs = ('bit_' + 'count', 'write_' + 'text')
        demand(not isinstance(node, ast.Attribute) or node.attr not in bad_attrs, 'attribute')


def mutation(b):
    src = b.decode('ascii').splitlines(keepends=True)
    for j, (old, new) in enumerate(EDITS, 1):
        tag = '# M%02d' % j
        lines = [i for i, line in enumerate(src) if line.rstrip().endswith(tag)]
        demand(len(lines) == 1, 'mutation tag')
        i = lines[0]
        demand(src[i].count(old) == 1, 'mutation old fragment')
        clone = src[:]
        clone[i] = src[i].replace(old, new, 1)
        altered = ''.join(clone).encode('ascii')
        ast.parse(altered)
        with tempfile.TemporaryDirectory() as tmp:
            filename = Path(tmp, 'trial.py')
            filename.write_bytes(altered)
            args = [sys.executable, '-B', '-S'] + (['-O'] if sys.flags.optimize else [])
            r = subprocess.run(args + [str(filename), '--trial'], capture_output=True, timeout=120)
        demand(r.returncode == 19 and r.stdout.startswith(b'MATH_CHECK_FAIL '), 'surviving mutant ' + tag)
        print('killed', tag[2:], r.stdout.decode('ascii').strip()[16:])
    print('KILLED %d/%d mathematical single-line mutants.' % (len(EDITS), len(EDITS)))


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    if sys.argv[1:] == ['--trial']:
        try:
            run()
        except Refutation as e:
            print('MATH_CHECK_FAIL', str(e))
            return 19
        return 0
    b = Path(__file__).read_bytes()
    source_guard(b)
    run()
    if sys.argv[1:] == ['--mutate']:
        mutation(b)
    elif sys.argv[1:]:
        raise SystemExit('use --mutate or no arguments')
    return 0


if __name__ == '__main__':
    sys.exit(main())
