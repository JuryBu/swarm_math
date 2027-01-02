"""Exact finite certificates for a spectral obstruction in framed twist-knot representations."""
import ast
import json
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def reject_json_num(tok):
    raise ValueError('non-integer json token: ' + str(tok))


def strict_pairs(pairs):
    out = {}
    for k, v in pairs:
        need(k not in out, 'duplicate json key: ' + str(k))
        out[k] = v
    return out


def need_int(val, msg):
    need(type(val) is int, msg)
    return val


def need_int_list(vals, length, msg):
    need(isinstance(vals, list) and len(vals) == length, msg)
    for item in vals:
        need_int(item, msg)
    return vals


def put(out, key, value):
    if value:
        value = out.get(key, 0) + value
        if value:
            out[key] = value
        else:
            out.pop(key, None)
    return out


def add(x, y, s=1):
    out = x.copy()
    for key, v in y.items():
        put(out, key, s * v)
    return out


def scale(x, c):
    return {k: c * v for k, v in x.items() if c * v}


def unit(n):
    return {(i, i, 0): 1 for i in range(n)}


def mul(x, y):
    out = {}
    for (i, j, d), v in x.items():
        for (h, l, e), w in y.items():
            if j == h and d + e <= 3:
                put(out, (i, l, d + e), v * w)
    return out


def cinv(x, n):
    a = [[Q(x.get((i, j, 0), 0)) for j in range(n)] + [Q(i == j) for j in range(n)] for i in range(n)]
    for j in range(n):
        k = next(i for i in range(j, n) if a[i][j])
        a[j], a[k] = a[k], a[j]
        a[j] = [v * Q(1, a[j][j]) for v in a[j]]
        for i in range(n):
            if i != j:
                a[i] = [v - a[i][j] * w for v, w in zip(a[i], a[j])]
    return {(i, j, 0): a[i][j + n] for i in range(n) for j in range(n) if a[i][j + n]}


def inv(x, n):
    one = unit(n)
    y = cinv(x, n)
    h = add(one, mul(y, x), -1)
    s = one
    for unused in range(3):
        s = add(one, mul(h, s))
    z = mul(s, y)
    need(mul(x, z) == one and mul(z, x) == one, 'jet inverse')
    return z


def power(x, m, n):
    if m < 0:
        x, m = inv(x, n), -m
    result = unit(n)
    while m:
        if m % 2:
            result = mul(result, x)
        x, m = mul(x, x), m // 2
    return result


def datum(n, lam, d, top, rev):
    k = n - 2
    sg = (-1) ** k
    a = unit(n)
    a[0, 0, 0], a[1, 1, 0] = lam, Q(1, lam)
    a[0, 0, 1] = lam
    for i in range(2, n - 1):
        a[i, i + 1, 0] = 1
    s0 = [0, top, d, 0]
    s1 = [0, sg + top, d - sg, sg]
    for j in range(4):
        put(a, (n - 1, 2, j), -s0[j])
        put(a, (n - 1, 3, j), -s1[j])
    x = {}
    for i in range(2):
        drift = 1 - i
        rr = [1, 0, 0, 0]
        for b in range(k - 1, -1, -1):
            for j in range(3):
                put(x, (i, 2 + b, j + 1), rr[j])
            rr = [0] + [drift * v for v in rr[:3]]
            if b == 1:
                rr = [u + v for u, v in zip(rr, s1)]
    if rev:
        put(x, (2, 0, 2), 3)
        put(x, (2, 1, 2), -5)
    return a, x


def rel(a, x, m, n):
    d = add(unit(n), x)
    ai = inv(a, n)
    w = mul(mul(d, ai), mul(inv(d, n), a))
    h = power(w, -m, n)
    return add(mul(mul(h, a), mul(inv(h, n), ai)), d, -1)


def put_blk(out, r, c, deg, c0, c1):
    # Embed c0 + c1*L in Q[L]/(L^2 - L + 1) via companion [[0, -1], [1, 1]].
    vals = ((0, 0, c0), (0, 1, -c1), (1, 0, c1), (1, 1, c0 + c1))
    for dr, dc, v in vals:
        put(out, (2 * r + dr, 2 * c + dc, deg), v)


def trefoil_neg_m_check():
    # Exact m = -1 (trefoil, n = 4) over Q[L]/(L^2 - L + 1), exercising power(w, +1, 8).
    for d, rev in ((0, False), (3, True)):
        a = unit(8)
        for p in range(4):
            a.pop((p, p, 0), None)
        put_blk(a, 0, 0, 0, 0, 1)
        put_blk(a, 0, 0, 1, 0, 1)
        put_blk(a, 1, 1, 0, 1, -1)
        put_blk(a, 2, 3, 0, 1, 0)
        s0 = (0, 0, d, 0)
        s1 = (0, 1, d - 1, 1)
        for j in range(4):
            put_blk(a, 3, 2, j, -s0[j], 0)
            put_blk(a, 3, 3, j, -s1[j], 0)
        x = {}
        for i in range(2):
            step = 1 - i
            rr = [1, 0, 0, 0]
            for bi in (1, 0):
                for j in range(3):
                    put_blk(x, i, 2 + bi, j + 1, rr[j], 0)
                rr = [0] + [step * v for v in rr[:3]]
                if bi == 1:
                    rr = [u + v for u, v in zip(rr, s1)]
        if rev:
            put_blk(x, 2, 0, 2, 3, 0)
            put_blk(x, 2, 1, 2, -5, 0)
        r = rel(a, x, -1, 8)
        need(not slice_at(r, 0) and not slice_at(r, 1) and not slice_at(r, 2), 'trefoil low jet')
        exp0 = {}
        put_blk(exp0, 0, 0, 3, d + 2, -2 * (d + 2))
        exp1 = {}
        put_blk(exp1, 0, 0, 3, -d, 2 * d)
        for dr in range(2):
            for dc in range(2):
                need(r.get((dr, 4 + dc, 3), 0) == exp0.get((dr, dc, 3), 0), 'trefoil plus cubic')
                need(r.get((2 + dr, 4 + dc, 3), 0) == exp1.get((dr, dc, 3), 0), 'trefoil minus cubic')


def getblock(a, start, n):
    return {(i - start, j - start, d): v for (i, j, d), v in a.items() if i >= start and j >= start}


def tr(x, n):
    return [sum(x.get((i, i, d), 0) for i in range(n)) for d in range(4)]


def conv(x, y):
    return [sum(x[j] * y[d - j] for j in range(d + 1)) for d in range(4)]


def newton(x, n):
    powers = []
    xm = unit(n)
    coeff = [[1, 0, 0, 0]]
    for i in range(1, n + 1):
        xm = mul(xm, x)
        powers.append(tr(xm, n))
        terms = [conv(powers[j - 1], coeff[i - j]) for j in range(1, i + 1)]
        coeff.append([-Q(sum(t[d] for t in terms), i) for d in range(4)])
    return coeff[::-1]


def decode(rows):
    need(isinstance(rows, list), 'witness encoding')
    res = {}
    for row in rows:
        need_int_list(row, 4, 'witness encoding')
        i, j, p, q = row
        need(q > 0 and (i, j) not in res and p, 'witness encoding')
        res[i, j] = Q(p, q)
    return res


def slice_at(a, e):
    return {(i, j): v for (i, j, d), v in a.items() if d == e}


def expected_dim(n):
    return [n*n + 3, n*n + 2, n*n + 1]


def linear_suite(n):
    m, lam = 2, Q(2)
    a = {(i, j, 0): v for (i, j), v in slice_at(datum(n, lam, 0, 0, False)[0], 0).items()}
    ai = inv(a, n)
    positions = [(0, n - 1), (1, n - 1), (2, 0), (2, 1)]
    out = [(0, 2), (1, 2), (n - 1, 0), (n - 1, 1)]
    units = [m * (Q(1, z) - z) for z in (lam, Q(1, lam), lam, Q(1, lam))]
    basis = {}
    kernel = []
    for i in range(n):
        for j in range(n):
            y = {(i, j, 0): 1}
            ty, sy = mul(mul(a, y), ai), mul(mul(ai, y), a)
            lin = add(scale(add(ty, sy), m), scale(y, -2*m - 1))
            need(all(lin.get((p, q, 0), 0) == 0 for p, q in out), 'cokernel coordinates')
            if not lin:
                kernel.append((i, j))
            while lin:
                key = min(lin)
                if key not in basis:
                    basis[key] = scale(lin, Q(1, lin[key]))
                    break
                lin = add(lin, basis[key], -lin[key])
            # All n^2 meridian velocities, including ambient GL scalar and off-block conjugations.
            di = scale(mul(mul(ai, y), ai), -1)
            for h, (p, q) in enumerate(positions):
                x = {(p, q, 0): 1}
                d1 = add(mul(mul(y, x), ai), mul(mul(a, x), di))
                d2 = add(mul(mul(di, x), a), mul(mul(ai, x), y))
                dl = scale(add(d1, d2), m)
                got = [dl.get((r, s, 0), 0) for r, s in out]
                want = [int((i, j) == (n - 1, 2) and h == b) * units[h] for b in range(4)]
                need(got == want, 'full mixed cup polarization')
    need(len(basis) == n*n - 4 and set(kernel) == set(positions), 'full Fox rank and kernel')
    for h, (i, j) in enumerate(positions):
        for p, q in positions[h:]:
            x = add({(i, j, 1): 1}, {(p, q, 1): 1})
            rr = rel(a, x, m, n)
            need(all(not rr.get((r, s, 2), 0) for r, s in out), 'all arrow-pair cup projections')


def cases(records):
    need(isinstance(records, list) and len(records) == 4, 'rank inventory')
    need([need_int(v['n'], 'rank n') for v in records] == [4, 5, 6, 7], 'rank inventory')
    for v in records:
        need(isinstance(v, dict), 'record schema')
        n = need_int(v['n'], 'rank n')
        k = n - 2
        linear_suite(n)
        gap = (-1) ** k + int(k == 2)
        need(need_int_list(v['dims_Z1_TQ_TC'], 3, 'dimensions') == expected_dim(n), 'dimensions')
        need(need_int(v['spectral_gap'], 'gap') == gap and gap != 0, 'gap')
        for m, lam in ((2, Q(2)), (6, Q(3, 2))):
            need(m*(lam - 1)**2 == lam, 'Alexander root')
            for d, top, rev in ((0, 0, False), (2, 0, True), (-3, 0, False), (0, 1, True)):
                a, x = datum(n, lam, d, top, rev)
                if m == 2 and (d, top, rev) == (0, 0, False):
                    for z, e, name in ((a, 0, 'A0'), (a, 1, 'A1'), (x, 1, 'X1')):
                        need(slice_at(z, e) == decode(v[name]), 'rational witness ' + name)
                det = newton(a, n)[0]
                need(det == [(-1)**n, 0, 0, 0], 'SL determinant')
                b = add(getblock(a, 2, n), unit(k), -1)
                pc = newton(b, k)
                need(pc[0] == [0, top, d, 0], 'constant trace coefficient')
                need(pc[1] == [0, (-1)**k + top, d - (-1)**k, (-1)**k], 'linear trace coefficient')
                r = rel(a, x, m, n)
                need(not slice_at(r, 0) and not slice_at(r, 1), 'linear relator')
                if not top:
                    need(not slice_at(r, 2), 'unrestricted second lift')
                obs = []
                for i, root in enumerate((lam, Q(1, lam))):
                    u = m * (Q(1, root) - root)
                    need(u != 0, 'simple root unit')
                    b2 = r.get((i, 2, 2), 0)
                    need(b2 == -top * u, 'cup probe')
                    if not top:
                        obs.append(-r.get((i, 2, 3), 0) * Q(1, u))
                if not top:
                    need(obs == [d + gap, d], 'indeterminate constant cancels')
                    if m == 2 and d == 0:
                        rcub = need_int_list(v['relator_cubic'], 2, 'relator')
                        need(rcub == [r.get((i, 2, 3), 0) for i in (0, 1)], 'relator')


# Sparse polynomials over Z; sorted variable words identify monomials.
def symprod(x, y):
    out = {}
    for k, a in x.items():
        for l, b in y.items():
            put(out, ''.join(sorted(k + l)), a * b)
    return out


def sympow(x, n):
    y = {'': 1}
    for unused in range(n):
        y = symprod(y, x)
    return y


def symbolic():
    # m(L+L^-1-2)=1, with L+L^-1=(2m+1)/m.
    s = {'m': 2, '': 1}
    mm = {'mm': 1}
    need(add(sympow(s, 2), scale(mm, -4)) == {'m': 4, '': 1}, 'discriminant')
    need(add(add(sympow(s, 2), scale(mm, -4)), {'m': -1}) == {'m': 3, '': 1}, 'outer relay')
    # Clear denominators: m*(Y-L^(-1)*A)*(Y-L*A) = mY^2-(2m+1)AY+mA^2.
    # Monic block remainder H(Y) at Y=q=A/L and its invertible other factor suffice.
    yq = {'y': 1, 'q': -1}
    yl = {'y': 1, 'llq': -1}
    lhs = symprod(yq, yl)
    need(lhs == {'yy': 1, 'qy': -1, 'llqy': -1, 'llqq': 1}, 'spectral factors')
    a, b, c = {'a': 1}, {'b': 1}, {'c': 1}
    diff = add(a, b, -1)
    for k2 in (0, 1):
        left = add(symprod(c, diff), scale(add(sympow(a, 2), sympow(b, 2), -1), k2))
        right = symprod(diff, add(c, scale(add(a, b), k2)))
        need(left == right, 'universal spectral divided difference')
    # Descending companion recursion: l_(j-1)=z*l_j+p_j, on every interior column.
    prev = add(symprod({'z': 1}, {'v': 1}), {'p': 1})
    need(add(add(prev, {'p': -1}), {'vz': -1}) == {}, 'companion induction step')
    # t-adic induction: z=t*a; z^3=0 mod t^3, zero times z stays zero for all k>=3.
    z = [0, 1, 0, 0]
    cube = conv(conv(z, z), z)
    need(cube == [0, 0, 0, 1] and conv(cube, z) == [0, 0, 0, 0], 'power induction')
    # Orders in even/odd block grading. Upper order e, lower >=e+1, even >=2e+1.
    # Certify affine-in-e inequalities coefficientwise for all positive e (e=u+1).
    upper, lower, even = (1, 1), (1, 2), (2, 3)
    tot = lambda *ls: tuple(sum(p[i] for p in ls) for i in (0, 1))
    need(tot(upper, lower) == even and tot(upper, even) == (3, 4), 'ramified even estimate')
    need(tot(upper, lower, upper) == (3, 4), 'ramified reverse relay estimate')


def verify(path):
    data = json.loads(
        Path(path).read_text(encoding='utf-8'),
        parse_float=reject_json_num,
        parse_constant=reject_json_num,
        object_pairs_hook=strict_pairs,
    )
    need(isinstance(data, dict), 'root schema')
    need(need_int(data['twist_m'], 'base data') == 2, 'base data')
    need(need_int(data['index_base'], 'base data') == 0, 'base data')
    symbolic()
    trefoil_neg_m_check()
    cases(data['witnesses'])


MUT = [
    ('len(basis) == n*n - 4', 'len(basis) == n*n - 3'),
    ('(n - 1, 2) and h == b', '(n - 1, 3) and h == b'),
    ('scale(mul(mul(ai, y), ai), -1)', 'scale(mul(mul(ai, y), ai), 1)'),
    ('sg = (-1) ** k', 'sg = 1'),
    ('a[0, 0, 1] = lam', 'a[0, 0, 1] = -lam'),
    ('s0 = [0, top, d, 0]', 's0 = [0, top, 0, d]'),
    ('d - sg, sg]', 'd + sg, sg]'),
    ('drift = 1 - i', 'drift = i'),
    ('if b == 1:', 'if b == 0:'),
    ('put(x, (2, 0, 2), 3)', 'put(x, (2, 0, 1), 3)'),
    ('power(w, -m, n)', 'power(w, m, n)'),
    ('mul(d, ai), mul(inv(d, n), a)', 'mul(d, a), mul(inv(d, n), ai)'),
    ('range(1, i + 1)]', 'range(1, i)]'),
    ('n*n + 2, n*n + 1', 'n*n + 1, n*n + 1'),
    ('int(k == 2)', 'int(k == 3)'),
    ('m * (Q(1, root) - root)', 'm * (root - Q(1, root))'),
    ("{'m': -1}) ==", "{'m': 1}) =="),
    ("'llq': -1", "'llq': 1"),
    ('add(a, b), k2', 'add(a, b, -1), k2'),
    ('lower, even = (1, 1), (1, 2), (2, 3)', 'lower, even = (1, 1), (1, 1), (2, 3)'),
    ("{'vz': -1})", "{'vz': 1})"),
    ('if m < 0:', 'if m > 0:\n        return unit(n)\n    if m < 0:'),
]

DATA_MUT = [
    ('"relator_cubic": [\n        6,\n        0\n      ]',
     '"relator_cubic": [\n        6.000000000000000000000000000000000001,\n        0\n      ]'),
    ('"dims_Z1_TQ_TC": [\n        19,\n        18,\n        17\n      ]',
     '"dims_Z1_TQ_TC": [\n        19,\n        18,\n        17.00000000000000000001\n      ]'),
    ('"index_base": 0', '"index_base": false'),
]


def negatives(src, data, original):
    # Mutate the executable prefix only; a match in MUT's own strings is not an implementation site.
    prefix, tail = original.split('\nMUT = ', 1)
    wit_raw = Path(data).read_text(encoding='utf-8')
    with tempfile.TemporaryDirectory() as d:
        target = Path(d).joinpath(src.name)
        bad_wit = Path(d).joinpath('bad_witness.json')
        code = "import runpy,sys;runpy.run_path(sys.argv[1])['verify'](sys.argv[2])"
        flags = ['-B', '-S'] + ['-O'] * sys.flags.optimize
        for j, (old, new) in enumerate(MUT):
            need(prefix.count(old) == 1, 'mutation location ' + str(j))
            target.write_bytes((prefix.replace(old, new) + '\nMUT = ' + tail).encode('ascii'))
            cmd = [sys.executable] + flags + ['-c', code, str(target), str(data)]
            pr = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            err = pr.stderr.replace(b'\r\n', b'\n')
            need(pr.returncode == 1 and not pr.stdout and b'ValueError:' in err, 'surviving mutant ' + str(j))
        for j, (old, new) in enumerate(DATA_MUT):
            need(wit_raw.count(old) == 1, 'data mutation location ' + str(j))
            bad_wit.write_bytes(wit_raw.replace(old, new, 1).encode('utf-8'))
            cmd = [sys.executable] + flags + ['-c', code, str(src), str(bad_wit)]
            pr = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            err = pr.stderr.replace(b'\r\n', b'\n')
            ok_dm = pr.returncode == 1 and not pr.stdout and b'ValueError:' in err
            need(ok_dm, 'surviving data mutant ' + str(j))


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    if len(sys.argv) != 1:
        print('CLI_USAGE', file=sys.stderr)
        return 2
    src = Path(__file__).resolve()
    data = src.with_name('dir732_second_proof_witness.json')
    raw = src.read_bytes()
    original = raw.decode('ascii')
    need(b'\r' not in raw and max(map(len, raw.splitlines())) <= 110, 'source bytes')
    tree = ast.parse(original)
    for node in ast.walk(tree):
        need(type(node).__name__ not in ('Div', 'Assert'), 'source operator')
        if isinstance(node, ast.Constant):
            need(type(node.value) in (int, str, bytes, bool, type(None)), 'source literal')
    verify(data)
    negatives(src, data, original)
    print('FRAMED_REPRESENTATION_GERM spectral collision: J(2,-2m), C_m + J_(n-2).')
    print('n        4   5   6   7')
    print('Z1      19  28  39  52')
    print('TQ      18  27  38  51')
    print('TC      17  26  37  50')
    print('Full primary order 2; selected two-arrow direction lifts to order 2, not order 3.')
    print('Trefoil m=-1 exact Q[L] positive-exponent check: PASS. Mutants: 22/22 src + 3/3 JSON rejected.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
