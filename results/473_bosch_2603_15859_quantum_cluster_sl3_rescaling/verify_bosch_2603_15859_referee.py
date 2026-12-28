"""Independent exact calculation. Q records twice a q-exponent in the seed arithmetic."""
import ast
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Bad(Exception):
    pass


def ck(truth, label):
    if not truth:
        raise Bad(label)


def add(a, b):
    return tuple(i + j for i, j in zip(a, b))


def dot(a, b):
    return sum(i * j for i, j in zip(a, b))


def neg(a):
    return tuple(-i for i in a)


def put(d, key, coeff):
    d[key] = d.get(key, 0) + coeff
    if not d[key]:
        del d[key]


def clean(d):
    return {k: v for k, v in d.items() if v}


def signed(*pairs):
    d = {}
    for s, p in pairs:
        for key, val in p.items():
            put(d, key, s * val)
    return d


# Source: the two TikZ drawings, frozen Bosch v5. A denotes vertex 10. B2 is twice B.
XARR = "94 45 51 12 25 59 97 78 89 23 37 56 67 72 7A A5"
XHALF = "14 83"
YARR = "12 26 3A 45 51 58 59 65 67 73 79 86 92 94 9A A6"
YHALF = "14 38"
ORIGINAL = ("8 89", "3 37 37A 37A5", "4 45 456 4567", "1 12", "894", "37A51", "45678", "123")
MID = ("8 78 789", "3 3A 35A", "4 45 456", "1 12 127", "4789", "135A", "4568", "1237")
END = ("8 86 867 8679", "3 3A 3A6 3A65", "4 45", "1 12 126 1267", "46789", "1356A", "458", "12367")
I10 = range(10)
ZERO = (0,) * 10
UNIT = [tuple(int(i == j) for j in I10) for i in I10]


def idx(ch):
    return int(ch, 16) - 1


def mat(full, half):
    m = [[0] * 10 for i in I10]
    for block, w in [(full, 2), (half, 1)]:
        for e in block.split():
            i, j = map(idx, e)
            m[i][j], m[j][i] = w, -w
    return m


def change(m, k):
    n = [[0] * 10 for i in I10]
    for i in I10:
        for j in I10:
            a, b = m[i][k], m[k][j]
            delta = max(a, 0) * max(b, 0) - min(a, 0) * min(b, 0)
            ck(not delta % 2, "nonintegral doubled matrix")
            n[i][j] = -m[i][j] if k in (i, j) else m[i][j] + delta // 2
    return n


def pair(m, u, v):
    return sum(x * dot(r, v) for x, r in zip(u, m) if x)


def signature(m, w):
    letters = list(map(idx, w))
    v = tuple(letters.count(i) for i in I10)
    c2 = sum(m[i][j] for i, j in combinations(letters, 2))
    return v, c2


def word(v):
    return ''.join("123456789A"[i] * n for i, n in enumerate(v))


def read_rows(m):
    rows = []
    for row in ORIGINAL:
        p = {}
        for w in row.split():
            v, c = signature(m, w)
            put(p, (v, 2 * (len(w) - 1) - c), 1)
        rows.append(p)
    return rows


# Normal form W(u)*P(U,q^(1/2))/prod(1+q^(a/2)*U^b); u_k=0.
# Generate substitutions from the vertex rule itself, multiply *ordered* letters.
# No Weyl monomial mutation formula is used. Denominators are cleared before exact Laurent division.
ONE = {(0, 0): 1}


def bump(p, du, dq):
    return {(j + du, e + dq): c for (j, e), c in p.items()}


def factor(p, j, e):
    return signed((1, p), (1, bump(p, j, e)))


def conv(p, r):
    t = {}
    for x, c in p.items():
        for y, d in r.items():
            put(t, add(x, y), c * d)
    return t


def vertex(m, k, i):
    if i == k:
        return ZERO, {(-1, 0): 1}, Counter()
    h = m[k][i]
    ck(h % 2 == 0, "fractional mutable arrow")
    p, den = ONE, Counter()
    for z in range(1, abs(h) // 2 + 1):
        exponent = 2 * (2 * z - 1)
        if h > 0:
            den[(-1, exponent)] += 1
        else:
            p = factor(p, 1, exponent)
    return UNIT[i], p, den


def multiply(m, k, left, right):
    u, p, den = left
    v, r, denomin = right
    slide = -2 * dot(m[k], v)
    pp = {(j, e + slide * j): c for (j, e), c in p.items()}
    dd = Counter({(j, e + slide * j): c for (j, e), c in den.items()})
    return add(u, v), bump(conv(pp, r), 0, -pair(m, u, v)), dd + denomin


def divide_factor(p, step, e):
    # Long division after extracting the minimum Laurent power. Both end coefficients are units.
    if not p:
        return {}
    if step < 0:
        return divide_factor(bump(p, 1, -e), 1, -e)
    ck(step == 1, "unexpected binomial degree")
    low = min(j for j, z in p)
    q = {}
    residual = p.copy()
    while residual:
        j, z = max(residual)
        ck(j > low, "non-Laurent mutation")
        c = residual[(j, z)]
        a = (j - 1, z - e)
        put(q, a, c)
        put(residual, (j, z), -c)
        put(residual, a, -c)
    return q


def transform(old, new, k, row):
    groups = defaultdict(list)
    for (v, e), c in row.items():
        w = word(v)
        u, p, den = ZERO, bump(ONE, 0, e + signature(old, w)[1]), Counter()
        for ch in w:
            u, p, den = multiply(new, k, (u, p, den), vertex(new, k, idx(ch)))
        groups[u].append(({z: c * a for z, a in p.items()}, den))
    ans = {}
    for u, terms in groups.items():
        common = Counter()
        for p, den in terms:
            common |= den
        total = {}
        for p, den in terms:
            for j, e in (common - den).elements():
                p = factor(p, j, e)
            total = signed((1, total), (1, p))
        for j, e in common.elements():
            total = divide_factor(total, j, e)
        for (j, e), c in total.items():
            v = list(u)
            v[k] = j
            put(ans, (tuple(v), e - j * sum(u[i] * new[i][k] for i in I10)), c)
    return ans


def chart():
    m = mat(XARR, XHALF)
    stages = []
    rows = read_rows(m)
    for labels, k in [(ORIGINAL, 6), (MID, 5), (END, None)]:
        for actual, expected in zip(rows, labels):
            ck(actual == {(signature(m, w)[0], 0): 1 for w in expected.split()}, "quantum word")
        stages.append((m, rows))
        if k is not None:
            n = change(m, k)
            rows = [transform(m, n, k, row) for row in rows]
            m = n
    ck(m == mat(YARR, YHALF), "second diagram")
    return stages


# Operators read off the original public TeX equations. Vectors (x1,x2,x3,D1,D2,D3,T1,T2).
# Each row gives: power of i, x powers, shift powers, central powers.
YS = [
    (3, (1, -1, 0), (0, 1, 0), (0, 0)),
    (2, (0, 0, 0), (0, -2, 0), (0, 0)),
    (3, (0, 0, 1), (0, 0, -1), (0, 1)),
    (3, (-1, 0, 0), (1, 0, 0), (0, 0)),
    (2, (0, 0, 0), (-2, 0, 0), (0, 0)),
    (2, (-1, 1, -1), (1, 0, 1), (0, 0)),
    (2, (0, 0, 0), (0, 0, -2), (0, 0)),
    (3, (1, 0, 0), (-1, -1, 1), (1, 0)),
    (2, (1, -1, 1), (1, 2, -1), (-2, 0)),
    (2, (0, 0, 0), (0, 0, 2), (0, -2)),
]
KREF = (0, -1, 0, 0, -1, 0, -1, 0, -2, -1)
EXPECTED_C = ((0, 1, 2, 3), (0, 1, 2, 3), (0, 1), (0, 1, 2, 3), (0,), (-2,), (2,), (2,))
EXPECTED_D = ((0, -1, -1, 0), (0, 0, -1, -1), (0, 0), (0, 0, -1, -1), (3,), (4,), (-1,), (0,))
WZERO = (0,) * 8


def shift(v, j):
    return {(v, j): 1}


def product(p, r, cocycle):
    out = {}
    for (x, e), a in p.items():
        for (y, z), b in r.items():
            put(out, (add(x, y), e + z + cocycle(x, y)), a * b)
    return out


def qshift(p, e):
    return {(v, j + e): c for (v, j), c in p.items()}


def weyl(a, b):
    return dot(a[3:6], b[:3])


def dword(w, root):
    phase = int(root)
    e, v = 0, WZERO
    for ch in w:
        s, x, d, t = YS[idx(ch)]
        z = x + d + t
        e += weyl(v, z)
        v = add(v, z)
        phase += s
    ck(phase % 2 == 0, "phase")
    return v, e, (-1 if phase % 4 else 1)


# Construct Bosch's targets directly in factorized operator order, not from final cluster words.
def target():
    basis = [tuple(int(i == j) for i in range(8)) for j in range(8)]

    def op(*tokens):
        z = WZERO
        e = 0
        for tok in tokens:
            v = basis[abs(tok) - 1]
            if tok < 0:
                v = neg(v)
            e += weyl(z, v)
            z = add(z, v)
        return shift(z, e)

    def diff(i):
        return signed((1, op(i)), (-1, op(-i)))

    def m(left, right):
        return product(left, right, weyl)

    k1 = op(-7, 4, 4, 5, -6)
    k2 = op(-8, -4, 5, 6, 6)
    l1 = { (neg(x), -e): n for (x, e), n in k1.items() }
    l2 = { (neg(x), -e): n for (x, e), n in k2.items() }
    f1 = m(op(-1), diff(4))
    f2 = signed((1, m(op(-2, 1), diff(5))), (1, m(op(-3, 4, -5), diff(6))))
    e1a = m(op(1), signed((1, op(7, -4, -5, 6)), (-1, op(-7, 4, 5, -6))))
    e1 = signed((1, e1a), (-1, m(op(7, -3, 2, -5, 6), diff(6))))
    e2a = m(op(3), signed((1, op(8, -6)), (-1, op(-8, 6))))
    e2 = signed((1, e2a), (1, m(op(-1, 2, -8, 6, 6), diff(4))))
    return [e1, e2, f1, f2, k1, k2, l1, l2]


def ano():
    # Independently specialize the three indexed sums of ANO Thm I at n=3.
    # Diagonal coordinates x_kk are units. Exponent vectors contain Cartan lambdas in slots 6,7.
    n = 3
    coords = {(1, 2): 0, (1, 3): 1, (2, 3): 2}
    unit = [tuple(int(i == j) for i in range(8)) for j in range(8)]

    def x(i, j):
        return WZERO if i == j else unit[coords[i, j]]

    def theta(i, j):
        return unit[3 + coords[i, j]]

    def vs(*vectors):
        return tuple(map(sum, zip(WZERO, *vectors)))

    def theta_diff(i, j, k, l):
        return vs(theta(i, j), neg(theta(k, l)))

    def sym(v):
        return signed((1, shift(v, 0)), (-1, shift(neg(v), 0)))

    def term(*items):
        p = shift(WZERO, 0)
        for arg in items:
            p = product(p, arg if isinstance(arg, dict) else shift(arg, 0), weyl)
        return p

    out = [[], [], [], []]
    for i in (1, 2):
        lam = unit[5 + i]
        t = theta(i, i + 1)
        above = [theta_diff(j, i, j, i + 1) for j in range(1, i)]
        across = [theta_diff(i + 1, j, i, j) for j in range(i + 2, n + 1)]
        cartan = vs(*above, lam, neg(t), neg(t), *across)
        raising = {}
        for k in range(1, i + 1):
            z = term(vs(*above[:k - 1]), x(k, i), neg(x(k, i + 1)), sym(theta(k, i + 1)))
            raising = signed((1, raising), (1, z))
        lowering = term(x(i, i + 1), sym(vs(lam, neg(t), *across)))
        for k in range(1, i):
            tail = neg(vs(*above[k:], lam, neg(t), neg(t), *across))
            z = term(x(k, i + 1), neg(x(k, i)), sym(theta(k, i)), tail)
            lowering = signed((1, lowering), (1, z))
        for k in range(i + 2, n + 1):
            right = vs(lam, *across[k - i - 2:])
            z = term(x(i, k), neg(x(i + 1, k)), sym(theta(i + 1, k)), right)
            lowering = signed((1, lowering), (-1, z))
        for col, thing in zip(out, (lowering, raising, shift(neg(cartan), 0), shift(cartan, 0))):
            col.append(thing)
    return sum(out, [])


def echelon(matrix, n):
    a = [list(map(Fraction, row)) for row in matrix]
    pivots = []
    det, i = 1, 0
    for j in range(n):
        r = next((r for r in range(i, len(a)) if a[r][j]), None)
        if r is None:
            continue
        if r != i:
            a[i], a[r] = a[r], a[i]
            det = -det
        p = a[i][j]
        det *= p
        a[i] = [v * Fraction(p.denominator, p.numerator) for v in a[i]]
        for r in range(len(a)):
            if r != i:
                b = a[r][j]
                a[r] = [v - b * w for v, w in zip(a[r], a[i])]
        pivots.append(j)
        i += 1
    return a, pivots, det


def coefficients(m, targets):
    eqs, naive, images = [], [], []
    for r, words in enumerate(END):
        actual = {}
        for j, w in enumerate(words.split()):
            v, c2 = signature(m, w)
            u, d, sign = dword(w, r < 4)
            ck(targets[r].get((u, 0)) == sign, "source target/sign")
            ck(c2 == 2 * EXPECTED_C[r][j] and d == EXPECTED_D[r][j], "order scalars")
            eqs.append(v + (-c2 // 2 - d,))
            naive.append(v + (-d,))
            put(actual, (u, c2 // 2 + d + dot(v, KREF)), sign)
        ck(actual == targets[r], "all coefficients")
        images.append(actual)
    a, pivots, det = echelon(eqs, 10)
    ck(len(pivots) == 10 and tuple(z[-1] for z in a[:10]) == KREF, "unique normalization")
    ck(all(not any(z) for z in a[10:]), "affine consistency")
    basis_rows = [eqs[j] for j in (0, 4, 8, 10, 1, 5, 9, 11, 2, 3)]
    ck(abs(echelon(basis_rows, 10)[2]) == 1, "unimodular root rows")
    b, _, _ = echelon(naive, 10)
    ck(any(not any(z[:10]) and z[-1] for z in b), "naive obstruction")
    return images


def relations(rows, cocycle, qpow, identity=None, with_root_phases=False):
    def m(p, r):
        return product(p, r, cocycle)

    def sub(p, r):
        return signed((1, p), (-1, r))

    E, F, K, L = rows[:2], rows[2:4], rows[4:6], rows[6:]
    for c in K + L:
        for d in K + L:
            ck(m(c, d) == m(d, c), "Cartan commute")
    for i in range(2):
        for j in range(2):
            w = 2 if i == j else -1
            for c, cw in [(K[i], w), (L[i], -w)]:
                for d, dw in [(E[j], cw), (F[j], -cw)]:
                    ck(m(c, d) == qshift(m(d, c), dw * qpow), "Cartan weight")
            comm = sub(m(E[i], F[j]), m(F[j], E[i]))
            if with_root_phases:
                comm = signed((-1, comm))
            d = sub(K[i], L[i]) if i == j else {}
            ck(comm == sub(qshift(d, qpow), qshift(d, -qpow)), "mixed bracket")
            if i != j:
                for roots in [E, F]:
                    u, v = roots[i], roots[j]
                    alternating = m(m(u, v), u)
                    residual = signed((1, m(m(u, u), v)), (1, m(v, m(u, u))),
                                      (-1, qshift(alternating, qpow)), (-1, qshift(alternating, -qpow)))
                    ck(not residual, "Serre")
        if identity is not None:
            ck(m(K[i], L[i]) == identity == m(L[i], K[i]), "inverse quotient")


def boundaries(m, imgs):
    cols = [x + d + t for _, x, d, t in YS]
    for i, j in combinations(I10, 2):
        ck(weyl(cols[i], cols[j]) - weyl(cols[j], cols[i]) == -m[i][j], "Y commutator")
    # Common q=1 evaluation x=1,D=i,T=-1. Return exponent of i modulo 4.
    for s, x, d, t in YS:
        ck((s + sum(d) + 2 * sum(t)) % 4 == 0, "positive test point")
    mat8 = list(zip(*cols))
    _, piv, minor = echelon([r[:8] for r in mat8], 8)
    ck(len(piv) == 8 and minor == 8, "column minor")
    roots = []
    for i in range(2):
        k, _ = signature(m, END[4 + i])
        l, _ = signature(m, END[6 + i])
        v = add(k, l)
        ck(all(dot(r, v) == 0 for r in mat8), "kernel vector")
        roots.append(v)
    ck(roots[0] == (0, 0, 0, 2, 1, 1, 1, 2, 1, 0), "kernel one")
    ck(roots[1] == (2, 1, 2, 0, 1, 2, 1, 0, 0, 1), "kernel two")
    s, x, d, t = YS[3]
    ck((s, x, t) == (3, (-1, 0, 0), (0, 0)), "vacuum Y4 pole")
    # Each negative x power is simple. For each shift and coordinate with a pole,
    # coefficient divisibility by D_j-1 is equivalent to vanishing at D_j=1.
    poles = 0
    for image in imgs:
        for v in {u[:3] for u, e in image}:
            for j, xpower in enumerate(v):
                if xpower < 0:
                    ck(xpower == -1, "higher pole")
                    res = {}
                    for (u, e), c in image.items():
                        if u[:3] == v:
                            put(res, (u[:3 + j] + (0,) + u[4 + j:], e), c)
                    ck(not res, "uncancelled coordinate pole")
                    poles += 1
    ck(poles == 5, "pole blocks")


def verify():
    stages = chart()
    for m, rows in stages:
        relations(rows, lambda a, b: -pair(m, a, b), 2, with_root_phases=True)
    m = stages[-1][0]
    images = coefficients(m, target())
    ck(images == ano(), "ANO Theorem I")
    relations(images, weyl, 1, shift(WZERO, 0))
    boundaries(m, images)
    print("PASS charts 8/8 each; final ordered q-powers 18; commutators 45; affine ranks 10/10 vs 10/11")
    print("PASS double relations 40 per seed and 40 in Weyl target; both inverse pairs; 5 pole blocks")
    print("PASS ANO Theorem I: three indexed formulas specialize to all 8 target rows")
    print("PASS 8x8 determinant +8; 2-dimensional saturated kernel; 10/10 positive initial residues")


def audit_style(source):
    ck(b'\r' not in source and source.endswith(b'\n') and source.isascii(), "encoding")
    ck(not source.startswith(b'#!') and max(map(len, source.splitlines())) <= 115, "source layout")
    tree = ast.parse(source)
    ck(not any(isinstance(n, (ast.Div, ast.Assert)) or
               (isinstance(n, ast.Constant) and isinstance(n.value, float)) or
               (isinstance(n, ast.Attribute) and n.attr == 'write_text') for n in ast.walk(tree)), "AST")


def mutations():
    src = Path(__file__).read_bytes()
    audit_style(src)
    body, sep, tail = src.decode("ascii").partition("def mutations():")
    marks = [
        ('XARR = "94', 'XARR = "49'),
        ('XHALF = "14 83"', 'XHALF = "14 38"'),
        ('YARR = "12 26', 'YARR = "21 26'),
        ('YHALF = "14 38"', 'YHALF = "41 38"'),
        ('"37A51", "45678"', '"37A59", "45678"'),
        ('"4789", "135A"', '"4785", "135A"'),
        ('"46789", "1356A"', '"4678A", "1356A"'),
        ('2 * (len(w) - 1) - c', '2 * (len(w) - 1) + c'),
        ('+ delta // 2', '- delta // 2'),
        ('return ZERO, {(-1, 0)', 'return ZERO, {(1, 0)'),
        ('2 * (2 * z - 1)', '2 * (2 * z + 1)'),
        ('den[(-1, exponent)]', 'den[(1, exponent)]'),
        ('factor(p, 1, exponent)', 'factor(p, 1, -exponent)'),
        ('slide = -2 * dot', 'slide = 2 * dot'),
        ('0, -pair(m, u, v)', '0, pair(m, u, v)'),
        ('e - j * sum(u[i]', 'e + j * sum(u[i]'),
        ('e + signature(old, w)[1]', 'e - signature(old, w)[1]'),
        ('dd = Counter({(j, e + slide', 'dd = Counter({(j, e - slide'),
        ('(0, -2, 0), (0, 0)', '(0, -1, 0), (0, 0)'),
        ('(1, 2, -1), (-2, 0)', '(1, 2, -1), (2, 0)'),
        ('(0, 0, 2), (0, -2)', '(0, 0, -2), (0, -2)'),
        ('return dot(a[3:6], b[:3])', 'return dot(b[3:6], a[:3])'),
        ('phase = int(root)', 'phase = 3 * int(root)'),
        ('KREF = (0, -1', 'KREF = (0, 1'),
        ('(3,), (4,), (-1,), (0,)', '(3,), (4,), (1,), (0,)'),
        ('(0,), (-2,), (2,), (2,)', '(0,), (2,), (2,), (2,)'),
        ('op(-7, 4, 4, 5, -6)', 'op(7, 4, 4, 5, -6)'),
        ('op(-8, -4, 5, 6, 6)', 'op(-8, 4, 5, 6, 6)'),
        ('m(op(-1), diff(4))', 'm(op(-1), diff(5))'),
        ('op(-3, 4, -5)', 'op(-3, 4, 5)'),
        ('op(7, -3, 2, -5, 6)', 'op(7, -3, 2, 5, 6)'),
        ('op(-1, 2, -8, 6, 6)', 'op(-1, 2, 8, 6, 6)'),
        ('w = 2 if i == j', 'w = 1 if i == j'),
        ('d = sub(K[i], L[i])', 'd = sub(L[i], K[i])'),
        ('(-1, qshift(alternating, -qpow))', '(1, qshift(alternating, -qpow))'),
        ('identity == m(L[i], K[i])', 'identity == m(L[1-i], K[i])'),
        ('+ 2 * sum(t)', '+ 1 * sum(t)'),
        ('lowering = signed((1, lowering), (-1, z))', 'lowering = signed((1, lowering), (1, z))'),
        ('above[:k - 1]', 'above[:k]'),
        ('across[k - i - 2:]', 'across[k - i - 1:]'),
        ('ck(not res, "uncancelled coordinate pole")', 'ck(bool(res), "uncancelled coordinate pole")'),
        ('minor == 8', 'minor == -8'),
        ('(0, 0, 0, 2, 1, 1, 1, 2, 1, 0)', '(0, 0, 0, 2, 1, 1, 1, 2, 0, 1)'),
        ('(2, 1, 2, 0, 1, 2, 1, 0, 0, 1)', '(2, 1, 2, 0, 1, 2, 1, 0, 1, 0)'),
        ('(3, (-1, 0, 0), (0, 0))', '(3, (1, 0, 0), (0, 0))'),
    ]
    with TemporaryDirectory() as folder:
        for i, (old, new) in enumerate(marks, 1):
            ck(body.count(old) == 1, "bad mutation site " + str(i))
            altered = (body.replace(old, new) + sep + tail).encode("ascii")
            mutant = Path(folder).joinpath("case%02d.py" % i)
            mutant.write_bytes(altered)
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            run = subprocess.run([sys.executable] + flags + [str(mutant)], capture_output=True)
            ck(run.returncode == 2 and run.stdout.startswith(b"FAIL ") and not run.stderr,
               "mutant survived or crashed " + str(i) + " " + repr(run.stdout[:100]) + repr(run.stderr[:100]))
            print("KILL %02d %s" % (i, run.stdout.decode("ascii").strip()))
    print("PASS physical mutants %d/%d" % (len(marks), len(marks)))


if __name__ == "__main__":
    try:
        verify()
        if sys.argv[1:] == ["--mutations"]:
            mutations()
        else:
            ck(not sys.argv[1:], "unknown flag")
    except Bad as exc:
        print("FAIL", exc)
        sys.exit(2)
