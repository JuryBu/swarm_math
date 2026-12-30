"""Exact certificates for a tensor-thickened matrix valuation ideal. No third-party modules."""
import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile


class Wrong(Exception):
    pass


def ck(ok, label):
    if not ok:
        raise Wrong(label)


# A coefficient ring of Laurent monomials; finite lists embed in the infinite value group by zero extension.
def trim(w):
    w = list(w)
    while w and w[-1] == 0:
        w.pop()
    return tuple(w)


def padded(a, b):
    n = max(len(a), len(b))
    return a + (0,) * (n - len(a)), b + (0,) * (n - len(b))


def va(a, b):
    a, b = padded(a, b)
    return trim(tuple(x + y for x, y in zip(a, b)))  # m01


def vn(a):
    return trim(tuple(-x for x in a))  # m02


def pos(a):
    return next((v for v in a if v), 0) > 0  # m03


def prime(a, n):
    return pos(a[:n])  # m04


def t(n):
    return (0,) * (n - 1) + (1,)  # m05


# Finite Laurent-matrix sums in an actual subspace of M_2(D), also used for symbolic unit calculations.
def acc(out, key, c):
    v = out.get(key, 0) + c
    if v:
        out[key] = v
    else:
        out.pop(key, None)


def cp(a, c):
    return {k: c * v for k, v in a.items() if c * v}


def plus(*terms):
    out = {}
    for a in terms:
        for k, v in a.items():
            acc(out, k, v)
    return out


def unit(i, j, g, c=1):
    return {(i, j, g): c} if c else {}


def keyprod(a, b):
    if a[1] == b[0]:  # m06
        return (a[0], b[1], va(a[2], b[2]))  # m07
    return None


def mm(a, b):
    out = {}
    for i, u in a.items():
        for j, v in b.items():
            k = keyprod(i, j)
            if k is not None:
                acc(out, k, u * v)  # m08
    return out


def tensor(a, b):
    return {(x, y): p * q for x, p in a.items() for y, q in b.items()}  # m09


def left(a, v):
    out = {}
    for i, u in a.items():
        for (p, q), w in v.items():
            k = keyprod(i, p)
            if k is not None:
                acc(out, (k, q), u * w)  # m10
    return out


def right(u, b):
    out = {}
    for (p, q), w in u.items():
        for j, s in b.items():
            k = keyprod(q, j)
            if k is not None:
                acc(out, (p, k), w * s)  # m11
    return out


def ext(r, s):
    a, u = r
    b, v = s
    return mm(a, b), plus(left(a, v), right(u, b), tensor(a, b))  # m12


def bracket(r, s):
    a, u = ext(r, s)
    b, v = ext(s, r)
    return plus(a, cp(b, -1)), plus(u, cp(v, -1))  # m13


def get(a, i, j):
    return {g: v for (r, s, g), v in a.items() if (r, s) == (i, j)}


def place(i, j, terms):
    return {(i, j, g): c for g, c in terms.items()}


def three(a):
    h = get(a, 0, 0)
    b = get(a, 0, 1)
    c = get(a, 1, 0)
    u = plus(place(0, 0, h), place(0, 1, h), place(1, 0, cp(h, -1)), place(1, 1, cp(h, -1)))  # m14
    v = place(0, 1, plus(b, cp(h, -1)))  # m15
    w = place(1, 0, plus(c, h))  # m16
    return u, v, w


def generic(start):
    return plus(*(unit(j // 2, j % 2, t(start + j)) for j in range(4)))


def mul3(r):
    return ext(ext(r, r), r)


def cert_matrices():
    # Algebraically independent positive monomials: polynomial identities in generic entries are universal.
    a, b, c, d, f, h, j, k, l = (generic(n) for n in range(1, 34, 4))
    u, v, w = tensor(d, f), tensor(h, j), tensor(k, l)
    r, s, z = (a, u), (b, v), (c, w)
    ab = mm(a, b)
    ck(get(ab, 0, 1) == {va(t(1), t(6)): 1, va(t(2), t(8)): 1}, 'generic product')
    ck(ext(r, s)[0] == ab, 'projection')
    lhs = ext(ext(r, s), z)
    rhs = ext(r, ext(s, z))
    normal = plus(tensor(mm(ab, k), l), tensor(mm(a, h), mm(j, c)),
                  tensor(d, mm(mm(f, b), c)), tensor(a, mm(b, c)), tensor(ab, c))
    ck(lhs == rhs == (mm(ab, c), normal), 'multilinear associativity')
    ck(ext(({}, u), ({}, v)) == ({}, {}), 'square-zero kernel')
    x, e = bracket(r, s)
    ck(x == plus(ab, cp(mm(b, a), -1)), 'commutator first projection')
    ck(e == plus(left(a, v), right(u, b), tensor(a, b), cp(left(b, u), -1),
                 cp(right(v, a), -1), cp(tensor(b, a), -1)), 'commutator second projection')
    ck(not plus(get(x, 0, 0), get(x, 1, 1)), 'generic trace')
    # Use independent h,b,c also, not just commutators of generic matrices.
    g = plus(unit(0, 0, t(1)), unit(0, 1, t(2)), unit(1, 0, t(3)), unit(1, 1, t(1), -1))
    for target in (x, g):
        terms = three(target)
        ck(plus(*terms) == target, 'three-square decomposition')
        for z0 in terms:
            lift = z0, {}
            ck(not mm(z0, z0), 'base square')
            ck(ext(lift, lift) == ({}, tensor(z0, z0)), 'lift square')
            ck(mul3(lift) == ({}, {}), 'lift cube')
    ck(plus(e, {}) == e and ext(({}, e), ({}, e)) == ({}, {}), 'fourth summand')


def cert_cover():
    # Every nonzero value has a first nonzero coordinate j. Tails can be arbitrary signed integers.
    for j in range(1, 12):
        for tail, n0, z0 in itertools.product((-13, 0, 7), (1, 3), (-11, 9)):
            c = trim((0,) * (j - 1) + (n0, tail, z0))
            x = trim((0,) * j + (2, -15))
            b = t(j + 1)  # m17
            d = va(va(c, vn(b)), vn(x))  # m18
            ck(prime(c, j) and not prime(x, j), 'quotient membership')
            ck(pos(b) and pos(d) and d[:j] == c[:j], 'sandwich factors in D')
            ck(va(va(b, x), d) == c, 'sandwich recovers coefficient')
            ck(pos(va(c, vn(b))) and va(b, va(c, vn(b))) == c, 'idempotent valuation ideal')
        zz = t(j + 1)
        dx = unit(0, 1, zz)
        dy = unit(1, 0, zz)
        w, tensorpart = bracket((dx, {}), (dy, {}))
        g = va(zz, zz)
        ck(w == plus(unit(0, 0, g), unit(1, 1, g, -1)), 'full commutator in quotient')
        ck(not prime(g, j) and prime(g, j + 1), 'prime chain strict')
        ck(cp(w, 2) != {} and not prime(zz, j), 'characteristic two excluded')
        ck(tensorpart == plus(tensor(dx, dy), cp(tensor(dy, dx), -1)), 'witness tensor component')
    for r, i, l, s in itertools.product(range(2), repeat=4):
        x = generic(1)
        b, d = t(5), t(6)
        u = mm(mm(unit(r, i, b), x), unit(l, s, d))  # m19
        want = plus(*(unit(r, s, va(va(b, g), d), v) for g, v in get(x, i, l).items()))
        ck(u == want, 'isolate arbitrary entry')
        a, h = generic(8), generic(12)
        pr = mm(mm(a, unit(i, l, t(16))), h)  # m20
        want = va(va(t(8 + 2 * r + i), t(16)), t(12 + 2 * l + s))
        ck(get(pr, r, s) == {want: 1}, 'prime sandwich: selected entry has no other terms')
        # M=A tensor A is generated by A*M: factor an arbitrary elementary first leg, coefficients included.
        p, q = unit(r, i, t(1), 5), unit(l, s, t(2), 7)
        f = unit(r, 0, t(2), 5)
        k = unit(0, i, va(t(1), vn(t(2))))
        ck(ext((f, {}), ({}, tensor(k, q))) == ({}, tensor(p, q)), 'kernel inside square')


def valmin(a):
    n = max(len(g) for i, j, g in a)
    return trim(min(g + (0,) * (n - len(g)) for i, j, g in a))  # m21


def coeff(a, key):
    return a.get(key, 0)


def cert_obstruction():
    # Detect the coefficient at the minimal-value leading entry in both independent tensor legs.
    # Coefficient comparison here lives in the Laurent subalgebra. The proof for all rational functions
    # is the vector-space quotient argument, not an assumption that rational functions have finite support.
    a = plus(unit(1, 0, t(2), 3), unit(0, 1, t(1), -2))
    key = (1, 0, t(2))
    ck(valmin(a) == key[2] and coeff(a, key) == 3, 'leading term')
    p, q = generic(4), generic(9)
    u = plus(tensor(p, q), cp(tensor(q, p), -3))
    for d in (mm(a, p), mm(q, a)):
        ck(pos(va(valmin(d), vn(valmin(a)))), 'strict increase')
    eq = ext((a, u), (a, u))[1]
    ck(coeff(left(a, u), (key, key)) == 0, 'left obstruction term')
    ck(coeff(right(u, a), (key, key)) == 0, 'right obstruction term')
    ck(coeff(eq, (key, key)) == 9, 'pure tensor survives')
    # A square-zero x downstairs is deliberately tested; failure of x^2=0 downstairs is not the reason.
    x = unit(0, 1, t(1), 2)
    y = (x, u)
    ck(not mm(x, x) and ext(y, y)[1].get(((0, 1, t(1)), (0, 1, t(1)))) == 4, 'square-zero nonlift')
    w, v = bracket((unit(0, 1, t(1)), {}), (unit(1, 0, t(1)), {}))
    ck(get(w, 0, 0) == {(2,): 1} and get(w, 1, 1) == {(2,): -1}, 'named commutator not in kernel')


def char2():
    # The GLT definition is conjunctive: M_2(F_2) is exceptional (s4=0); M_3(F_2) is not.
    def sp4(seq):
        signs_free = {}
        for perm in itertools.permutations(seq):
            p = perm[0]
            for a in perm[1:]:
                p = mm(p, a)
            signs_free = plus(signs_free, p)
        return {k: v % 2 for k, v in signs_free.items() if v % 2}
    e = [unit(i, j, ()) for i in range(2) for j in range(2)]
    # Alternating multilinearity: repeated arguments pair by transposition even in characteristic two.
    ck(all(not sp4(v) for v in itertools.combinations(e, 4)), 's4 vanishes in degree two')
    f = [unit(i, j, ()) for i, j in ((0, 0), (0, 1), (1, 1), (1, 2))]
    ck(sp4(f) == unit(0, 2, ()), 's4 nonzero in degree three')


def run():
    ck(va((2, -3), (-2, 3)) == (), 'group inverse')
    ck(vn((1, -3)) == (-1, 3), 'group negative')
    ck(pos((1, -8)) and not pos((-1, 7)), 'lex sign')
    ck(not prime(t(3), 2) and prime(t(3), 3), 'convex cutoff')
    e = unit(0, 1, ())
    f = unit(1, 0, ())
    ck(mm(e, f) == unit(0, 0, ()) and mm(f, e) == unit(1, 1, ()), 'elementary matrices')
    ck(tensor(e, f) == {((0, 1, ()), (1, 0, ())): 1}, 'ordered tensor')
    cert_matrices()
    cert_cover()
    cert_obstruction()
    char2()


# Each entry replaces one mathematical source line selected by its tag, not an expected test count.
changes = (
    ('01', 'x + y', 'x - y'), ('02', '-x', 'x'), ('03', '> 0', '< 0'), ('04', 'a[:n]', 'a[n:]'),
    ('05', '(1,)', '(2,)'), ('06', '==', '!='), ('07', 'a[0], b[1]', 'b[0], a[1]'),
    ('08', 'u * v', '-u * v'), ('09', '(x, y)', '(y, x)'), ('10', '(k, q)', '(q, k)'),
    ('11', '(p, k)', '(k, p)'), ('12', 'tensor(a, b)', 'tensor(b, a)'), ('13', 'cp(b, -1)', 'cp(b, 1)'),
    ('14', 'place(1, 0, cp(h, -1))', 'place(1, 0, h)'), ('15', 'cp(h, -1)', 'cp(h, 1)'),
    ('16', 'plus(c, h)', 'plus(c, cp(h, -1))'), ('17', 't(j + 1)', 't(j)'),
    ('18', 'vn(x)', 'x'), ('19', 'unit(l, s, d)', 'unit(s, l, d)'), ('20', 'unit(i, l,', 'unit(l, i,'),
    ('21', 'min(g +', 'max(g +'),
)


def mutate():
    src = Path(__file__).read_bytes()
    flags = ['-B', '-S'] + ['-O'] * sys.flags.optimize
    env = dict(os.environ)
    env['VERIFY_CHILD_MODE'] = str(sys.flags.optimize)
    with tempfile.TemporaryDirectory() as td:
        p = Path(os.path.join(td, 'mutant.py'))
        for tag, old, new in changes:
            lines = src.decode('ascii').splitlines(True)
            hit = [i for i, line in enumerate(lines) if line.rstrip().endswith('# m' + tag)]
            ck(len(hit) == 1 and lines[hit[0]].count(old) == 1, 'mutation anchor ' + tag)
            idx = hit[0]
            lines[idx] = lines[idx].replace(old, new)
            p.write_bytes(''.join(lines).encode('ascii'))
            res = subprocess.run([sys.executable] + flags + [str(p), '--child'], capture_output=True, env=env)
            ck(res.returncode == 42 and res.stderr.startswith(b'MATH:') and not res.stdout, 'survivor ' + tag)
    print('Physical single-line mathematical mutants killed: %d/%d' % (len(changes), len(changes)))


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    if sys.argv[1:] == ['--child']:
        if (not sys.flags.no_site or not sys.dont_write_bytecode
                or os.environ.get('VERIFY_CHILD_MODE') != str(sys.flags.optimize)):
            return 43
    elif sys.argv[1:] not in ([], ['--mutate']):
        return 2
    try:
        run()
        if sys.argv[1:] == ['--mutate']:
            mutate()
        else:
            print('PASS: tensor extension, prime cover, fullness, four cube-zero summands, obstruction, s4.')
        return 0
    except Wrong as ex:
        print('MATH: ' + str(ex), file=sys.stderr)
        return 42


if __name__ == '__main__':
    sys.exit(main())
