"""Independent exact graded syzygy and colon audit. Run: python -B -S this_file.py."""
import ast
import itertools
import math
import subprocess
import sys
import tempfile
import tokenize
from fractions import Fraction
from functools import lru_cache
from io import BytesIO
from pathlib import Path

sys.stdout.reconfigure(encoding='utf-8', newline='\n')
sys.stderr.reconfigure(encoding='utf-8', newline='\n')


class Failed(Exception):
    pass


def check(ok, msg):
    if not ok:
        raise Failed(msg)


@lru_cache(None)
def mons(n, q):
    if q < 0:
        return ()
    if n == 1:
        return ((q,),)
    return tuple((a,) + t for a in range(q + 1) for t in mons(n - 1, q - a))


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def unit(n, j):
    return tuple(int(i == j) for i in range(n))


def clean(v):
    return {k: a for k, a in v.items() if a}


def mix(v, a, w, b):
    out = {k: a * x for k, x in v.items()}
    for k, x in w.items():
        out[k] = out.get(k, 0) + b * x
    return clean(out)


def sparse_reduce(v, piv):
    while v:
        j = min(v)
        if j not in piv:
            return j, v
        w = piv[j]
        v = mix(v, w[j], w, -v[j])
        if v:
            common = math.gcd(*v.values())
            if common > 1:
                v = {k: x // common for k, x in v.items()}
    return None, {}


def rank(vectors):
    piv = {}
    for v in vectors:
        j, w = sparse_reduce(v, piv)
        if w:
            piv[j] = w
    return len(piv)


def graph_kernel(cols):
    # Output keys start with 0, graph-tracking coordinates with 1.
    piv = {}
    null = []
    for j, col in enumerate(cols):
        v = {(0, i): a for i, a in col.items()}
        v[(1, j)] = 1
        p, v = sparse_reduce(v, piv)
        if p[0] == 0:
            piv[p] = v
        else:
            null.append({i: a for (_, i), a in v.items()})
    check(len(cols) == len(piv) + len(null), 'rank-nullity')
    for v in null:
        t = {}
        for j, a in v.items():
            t = mix(t, 1, cols[j], a)
        check(not t, 'null residual')
    return null


def shift(poly, m):
    return {plus(e, m): c for e, c in poly.items()}


def syz_spectrum(row, n, top):
    before = []
    out = []
    for q in range(top + 1):
        labels = [(i, e) for i in range(len(row)) for e in mons(n, q)]
        cols = [shift(row[i], e) for i, e in labels]
        null = [{labels[j]: a for j, a in v.items()} for v in graph_kernel(cols)]
        border = []
        for v in before:
            for j in range(n):
                border.append({(i, plus(e, unit(n, j))): a for (i, e), a in v.items()})
        new = len(null) - rank(border)
        check(new >= 0, 'negative generator count')
        out.extend([q] * new)
        before = null
    return tuple(out)


def grad(poly, n):
    out = []
    for i in range(n):
        v = {}
        for e, a in poly.items():
            if e[i]:
                t = list(e)
                t[i] -= 1
                v[tuple(t)] = a * e[i]
        out.append(v)
    return out


def node_form(d):
    return {(d, 0, 0): 1, (0, d, 0): 1, (1, 1, d - 2): 1}


@lru_cache(None)
def nf(d, a, b, c):
    # Monic x^D and y^D rules; one monomial normalizes to one monomial.
    D = d - 1
    if a >= D:
        t, k = nf(d, a - D, b + 1, c + D - 1)
        return t, k * Fraction(-1, d)
    if b >= D:
        t, k = nf(d, a + 1, b - D, c + D - 1)
        return t, k * Fraction(-1, d)
    return (a, b, c), Fraction(1)


def normal(d, poly):
    out = {}
    for e, b in poly.items():
        k, q = nf(d, *e)
        out[k] = out.get(k, 0) + b * q
    return clean(out)


def intvec(v):
    h = 1
    for q in v.values():
        h = math.lcm(h, q.denominator)
    return {k: int(x * h) for k, x in v.items()}


def colon(d):
    D = d - 1
    h = 2 * D - 2
    A, B, C = grad(node_form(d), 3)
    H = {(D - 1, D - 1, 0): d * d, (0, 0, h): -1}
    check(not normal(d, A) and not normal(d, B), 'Groebner relations')
    S = mix(shift(A, (0, D, 0)), 1, shift(B, (D, 0, 0)), -1)
    check((D, D, 0) not in S and not normal(d, S), 'critical pair')
    check(normal(d, H) == H, 'H nonzero normal')
    check(not normal(d, shift(H, (1, 0, 0))), 'xH')
    check(not normal(d, shift(H, (0, 1, 0))), 'yH')
    cols = []
    for a, b in itertools.product(range(D), repeat=2):
        nfcol = normal(d, shift(C, (a, b, 0)))
        # z=1; generic matrix conjugate after x=zX,y=zY (homogeneity).
        cols.append(intvec({e[:2]: c for e, c in nfcol.items()}))
    check(rank(cols) == D * D - 1, 'generic annihilator')
    # Unit pivot of homogeneous annihilator in fixed k[z]-basis: saturation in every degree.
    check(H.get((D - 1, D - 1, 0)) == d ** 2, 'integral annihilator basis')
    for q in range(2 * D + 2):
        cs = [intvec(normal(d, shift(C, e))) for e in mons(3, q)]
        colon_dim = len(cs) - rank(cs)
        A_span = [shift(A, e) for e in mons(3, q - D)]
        B_span = [shift(B, e) for e in mons(3, q - D)]
        H_span = [shift(H, e) for e in mons(3, q - h)]
        ce, ca = next(iter(C.items()))
        for candidate in A_span + B_span + H_span:
            check(not normal(d, shift(candidate, ce)), 'colon inclusion')
        check(rank(A_span + B_span + H_span) == colon_dim, 'graded colon space')
        check(colon_dim - rank(A_span + B_span) == int(q >= h), 'colon quotient')


def nodes(d):
    D = d - 1
    row = grad(node_form(d), 3)
    got = syz_spectrum(row, 3, 2 * D)
    check(got == (D, D, D, 2 * D - 2), 'node graded syzygies')
    # Full four-variable audit at extremal and neighboring grades.
    cone = [{e + (0,): a for e, a in p.items()} for p in row] + [{}]
    has = syz_spectrum(cone, 4, 2 * D - 1)
    check(has == (0,) + got, 'cone new generators')
    colon(d)


def transverse(d):
    n = d - 1
    f = {(n, 0, 0, 1): 1, (0, n, 0, 1): 1, (0, 0, n, 1): 1}
    row = grad(f, 4)
    test = {}
    for i in range(4):
        k = n if i == 3 else -1
        test = mix(test, 1, shift(row[i], unit(4, i)), k)
    check(not test, 'transverse splitting vector')
    got = syz_spectrum(row, 4, d - 1)
    expect = (0, 0, 1) if d == 2 else tuple(sorted([1] + [d - 2] * 3))
    check(got == expect, 'transverse spectrum')


def lcm_m(a, b):
    return tuple(max(x, y) for x, y in zip(a, b))


def divides(a, b):
    return all(x <= y for x, y in zip(a, b))


def lcm_spectrum(row, D):
    # At multidegree l, mod out pair differences that already occur at proper divisors.
    exps = [next(iter(p)) for p in row if p]
    pairs = list(itertools.combinations(range(len(exps)), 2))
    labels = {lcm_m(exps[i], exps[j]) for i, j in pairs}
    out = [0] * (len(row) - len(exps))
    for l in labels:
        ds = [i for i, e in enumerate(exps) if divides(e, l)]
        cols = [{i: 1, j: -1} for i, j in pairs if i in ds and j in ds and lcm_m(exps[i], exps[j]) != l]
        mult = len(ds) - 1 - rank(cols)
        out.extend([sum(l) - D] * mult)
    return tuple(sorted(out))


def patterns():
    count = 0
    for d in range(2, 6):
        for sizes in ((1, 1), (2, 1), (3, 1), (2, 2), (1, 1, 1), (2, 1, 1), (1, 1, 1, 1)):
            if max(sizes) > d:
                continue
            parts = [[e for e in mons(s, d) if min(e) > 0] for s in sizes]
            u = sum(sizes)
            for blocks in itertools.product(*parts):
                f = {}
                start = 0
                for k, block in enumerate(blocks):
                    e = (0,) * start + block + (0,) * (4 - start - len(block))
                    f[e] = 2 * k + 1
                    start += len(block)
                row = grad(f, 4)
                cross = sum(i * j for i, j in itertools.combinations(sizes, 2))
                expected = tuple(sorted([0] * (4 - u) + [1] * (u - len(sizes)) + [d - 1] * cross))
                check(lcm_spectrum(row, d - 1) == expected, 'monomial lcm graph')
                if all(block == parts[i][0] for i, block in enumerate(blocks)) and d <= 4:
                    check(syz_spectrum(row, 4, d) == expected, 'monomial graded kernel')
                count += 1
    return count


def boundaries():
    x, y, z = [{unit(3, j): 1} for j in range(3)]
    cases = [
        ([{}, x, y], 1, (0, 1), True),
        ([{}, x, y, z], 1, (0, 1, 1, 1), False),
        ([x, y], 1, (1,), True),
        ([{}, {(0, 0, 0): 3}, {}], 0, (0, 0), True),
        ([x, x, y, {}], 1, (0, 0, 1), True),
        ([x, y, z], 1, (1, 1, 1), False),
        ([{(2, 0, 0): 1}, {(1, 1, 0): 1}, {(0, 2, 0): 1}], 2, (1, 1), True),
    ]
    for row, D, required, free in cases:
        got = syz_spectrum(row, 3, D + 2)
        check(got == required, 'boundary spectrum')
        b = sum(q <= D for q in got)
        check(b >= len(row) - 1 and (b == len(row) - 1) == free, 'equality criterion')



def product(f, g):
    h = {}
    for e, c in f.items():
        h = mix(h, 1, shift(g, e), c)
    return h


def koszul_witness():
    # A non-Koszul linear syzygy, a blank entry and a polynomial coefficient (not just a point test).
    x = {(1, 0, 0): 1}
    y = {(0, 1, 0): 1}
    z = {(0, 0, 1): 1}
    row = [{}, product(x, x), product(x, y), product(y, y)]
    v = [product(z, z), product(y, z), mix({}, 0, product(x, z), -1), {}]
    van = {}
    for g, a in zip(row, v):
        van = mix(van, 1, product(g, a), 1)
    check(not van, 'input relation')
    for i in range(4):
        rhs = [{} for _ in row]
        for j in range(4):
            rhs[j] = mix(rhs[j], 1, product(v[j], row[i]), 1)
            rhs[i] = mix(rhs[i], 1, product(v[j], row[j]), -1)
        check(rhs == [product(row[i], a) for a in v], 'Koszul homotopy')
    # Removing a common factor preserves the entire syzygy module, including the single-entry edge.
    check(syz_spectrum([{}, x, {}], 3, 3) == (0, 0), 'single nonprimitive')
    core = [x, y, z]
    check(syz_spectrum([product(x, p) for p in core], 3, 3) == (1, 1, 1), 'gcd normalization')


def basic():
    check(mons(3, 3) == tuple((a, b, 3-a-b) for a in range(4) for b in range(4-a)), 'homogeneous basis')
    check(plus((2, 1), (4, 3)) == (6, 4), 'product exponents')
    check(unit(3, 1) == (0, 1, 0), 'variable')
    check(mix({0: 2, 1: 1}, 3, {0: -3, 2: 4}, 2) == {1: 3, 2: 8}, 'polynomial combination')
    c = [{0: 2, 1: 3}, {0: -3, 1: -1}, {0: 3, 1: 1}, {}]
    check(rank(c) == 2, 'integer rank')
    check(len(graph_kernel(c)) == 2, 'graph dimension')
    check(grad({(2, 1): 5}, 2) == [{(1, 1): 10}, {(2, 0): 5}], 'formal derivative')
    check(lcm_m((1, 3), (4, 2)) == (4, 3), 'coordinate lcm')
    check(divides((1, 2), (1, 3)) and not divides((1, 4), (1, 3)), 'divisor order')
    check(intvec({0: Fraction(2, 3), 1: Fraction(1, 2)}) == {0: 4, 1: 3}, 'clearing denominators')


def physical():
    # Each source edit changes a distinct mathematical instruction/fixture in the program above.
    # Target literals in this data are outside the mutation region; never edit a checksum or an output string.
    bank = [
        ('basic', '((q,),)', '((q + 1,),)'),
        ('basic', 'range(q + 1) for t', 'range(q) for t'),
        ('basic', 'tuple(x + y for', 'tuple(x - y for'),
        ('basic', 'int(i == j)', 'int(i != j)'),
        ('basic', 'a * x for k, x in v.items()', 'a + x for k, x in v.items()'),
        ('basic', 'out.get(k, 0) + b * x', 'out.get(k, 0) - b * x'),
        ('basic', 'return len(piv)', 'return len(piv) + 1'),
        ('basic', 'v[(1, j)] = 1', 'v[(1, j)] = -1 if j % 2 else 1'),
        ('basic', 't[i] -= 1', 't[i] += 1'),
        ('basic', 'a * e[i]', 'a + e[i]'),
        ('basic', 'tuple(max(x, y)', 'tuple(min(x, y)'),
        ('basic', 'all(x <= y', 'all(x < y'),
        ('basic', 'math.lcm(h, q.denominator)', 'math.gcd(h, q.denominator)'),
        ('colon', '(1, 1, d - 2): 1', '(1, 1, d - 2): 2'),
        ('colon', 'a - D, b + 1, c + D - 1', 'a - D, b + 2, c + D - 1'),
        ('colon', 'a + 1, b - D, c + D - 1', 'a + 1, b - D, c + D'),
        ('colon', 'h = 2 * D - 2', 'h = 2 * D - 1'),
        ('colon', '0): d * d, (0, 0, h)', '0): d + d, (0, 0, h)'),
        ('colon', '(0, 0, h): -1', '(0, 0, h): 1'),
        ('colon', 'shift(B, (D, 0, 0)), -1', 'shift(B, (D - 1, 1, 0)), -1'),
        ('colon', 'shift(C, (a, b, 0))', 'shift(A, (a, b, 0))'),
        ('colon', 'rank(cols) == D * D - 1', 'rank(cols) == D * D'),
        ('colon', 'shift(A, e) for e in mons(3, q - D)', 'shift(C, e) for e in mons(3, q - D)'),
        ('colon', 'shift(H, e) for e in mons(3, q - h)', 'shift(H, e) for e in mons(3, q - h - 1)'),
        ('colon', 'int(q >= h)', 'int(q > h)'),
        ('boundary', 'new = len(null) - rank(border)', 'new = len(null)'),
        ('boundary', 'out.extend([q] * new)', 'out.extend([q + 1] * new)'),
        ('boundary', 'before = null', 'before = []'),
        ('boundary', 'sum(q <= D for q', 'sum(q < D for q'),
        ('boundary', '([{}, x, y], 1', '([{}, x, x], 1'),
        ('boundary', '([x, x, y, {}], 1', '([x, z, y, {}], 1'),
        ('boundary', '{(0, 0, 0): 3}', '{}'),
        ('plane', 'n if i == 3 else -1', '-n if i == 3 else -1'),
        ('plane', '(0, 0, n, 1): 1', '(0, 0, n, 2): 1'),
        ('mono', 'len(ds) - 1 - rank(cols)', 'len(ds) - rank(cols)'),
        ('mono', 'lcm_m(exps[i], exps[j]) != l', 'lcm_m(exps[i], exps[j]) == l'),
        ('mono', '[sum(l) - D] * mult', '[sum(l)] * mult'),
        ('mono', 'sum(i * j for i, j', 'sum(i + j for i, j'),
    ]
    original = Path(__file__).read_bytes()
    head, tail = original.split(b'\ndef physical():', 1)
    rejects = 0
    with tempfile.TemporaryDirectory() as tmp:
        for i, (group, s, t) in enumerate(bank):
            a, b = s.encode('ascii'), t.encode('ascii')
            check(head.count(a) == 1 and a != b, 'nonunique mutant ' + str(i))
            mutant = head.replace(a, b) + b'\ndef physical():' + tail
            check(sum(x != y for x, y in zip(original.splitlines(), mutant.splitlines())) == 1, 'physical diff')
            name = Path(tmp).joinpath('mutation_%02d.py' % i)
            name.write_bytes(mutant)
            check(name.read_bytes() == mutant, 'mutation disk roundtrip')
            flags = ['-B', '-S'] + (['-O'] if sys.flags.optimize else [])
            proc = subprocess.run([sys.executable] + flags + [str(name), group], capture_output=True, timeout=120)
            check(proc.returncode == 7 and proc.stdout.startswith(b'REFUSED: ') and not proc.stderr,
                  'mutant not mathematically rejected: ' + str(i) + ' ' + str(proc.stdout[:200]))
            rejects += 1
    return rejects


def hygiene():
    raw = Path(__file__).read_bytes()
    check(raw.isascii() and b'\r' not in raw and raw.endswith(b'\n'), 'source encoding')
    check(max(map(len, raw.splitlines())) <= 115 and not raw.startswith(b'#!'), 'line conventions')
    tree = ast.parse(raw.decode('ascii'), feature_version=(3, 9))
    for node in ast.walk(tree):
        check(not isinstance(node, (ast.Div, ast.Assert)), 'source operators')
        if isinstance(node, ast.Constant):
            check(not isinstance(node.value, (float, complex)), 'source number')
    for tok in tokenize.tokenize(BytesIO(raw).readline):
        if tok.type == tokenize.NUMBER:
            check(tok.string.isdecimal(), 'numeric spelling')


def main():
    if len(sys.argv) > 1:
        modes = {'basic': basic, 'boundary': boundaries, 'colon': lambda: colon(4),
                 'plane': lambda: transverse(3), 'mono': patterns}
        modes[sys.argv[1]]()
        return
    hygiene()
    basic()
    boundaries()
    koszul_witness()
    for d in (4, 5):
        nodes(d)
    for d in (2, 3, 4, 5):
        transverse(d)
    n = patterns()
    k = physical()
    print('PASS: node d=4,5; transverse d=2,3,4,5; boundary rows=7; monomial cases=%d; mutants=%d' % (n, k))


if __name__ == '__main__':
    try:
        main()
    except Failed as err:
        print('REFUSED: ' + str(err))
        sys.exit(7)
