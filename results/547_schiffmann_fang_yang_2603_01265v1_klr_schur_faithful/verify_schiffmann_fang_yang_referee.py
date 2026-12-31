"""Clean-room finite tests over Z and Q. No author code; no certificate of the stack theorem."""
import ast
from itertools import product
from math import comb, factorial, gcd, prod
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class MathFailure(Exception):
    pass


def ck(ok, label):
    if not ok:
        raise MathFailure(label)


def add(a, b, coeff=1):
    d = a.copy()
    for k, v in b.items():
        d[k] = d.get(k, 0) + coeff * v
        if not d[k]:
            del d[k]
    return d


def scale(a, c):
    return {e: v * c for e, v in a.items() if v * c}


def basis(caps):
    return list(product(*(range(k + 1) for k in caps)))


def mul(a, b, caps):
    d = {}
    for e, v in a.items():
        for f, w in b.items():
            g = tuple(x + y for x, y in zip(e, f))  # m01
            if all(j <= k for j, k in zip(g, caps)):  # m02
                d[g] = d.get(g, 0) + v * w
    return {g: z for g, z in d.items() if z}


def power(x, n, caps):
    out = {(0,) * len(caps): 1}
    for _ in range(n):
        out = mul(out, x, caps)
    return out


def prim(a):
    g = 0
    for v in a.values():
        g = gcd(g, v)
    return {k: v // g for k, v in a.items()} if a else {}


def insert(piv, a):
    a = prim(a)
    while a:
        k = min(a)
        if k not in piv:
            piv[k] = a
            return True
        b = piv[k]
        a = prim(add(scale(a, b[k]), b, -a[k]))
    return False


def rank(rows):
    piv = {}
    for row in rows:
        insert(piv, row)
    return len(piv)


def mon(i, n):
    return {tuple(int(j == i) for j in range(n)): 1}


def spread(d, s):
    q, r = divmod(d, s)
    return [q + int(i < r) for i in range(s)]  # m03


# Ambient split E = T plus four line slots. A subobject is a torsion length and
# a dictionary {slot: (vanishing order at 0, vanishing order at infinity)}.
def flags(kind, x):
    if kind == 'u':
        b, c = spread(x, 2)
        E = [x, 0, -b, -c]  # m04
        A = {0: (x, 0), 1: (0, 0)}
        C = {0: (0, x), 1: (0, 0)}  # m05
        return E, 0, 0, A, C
    if kind == 'w' and x < 0:
        E = [x, -x, -x, x]  # m06
        return E, 0, 0, {0: (0, 0), 1: (0, 0)}, {0: (0, 0), 2: (0, 0)}
    if kind == 'w':
        b, c, d = spread(x, 3)
        E = [x, -b, -c, -d]
        A = {0: (0, 0), 1: (x - b, 0)}  # m07
        C = {0: (0, 0), 2: (x - c, 0)}  # m08
        return E, 0, 0, A, C
    b, c, d, f = spread(x, 4)
    E = [-b, -c, -d, -f]
    A = {0: (d + f, 0), 1: (0, 0)}  # m09
    C = {2: (b + c, 0), 3: (0, 0)}  # m10
    return E, x, x, A, C


def cls(E, t, sub):
    ck(all(min(v) >= 0 for v in sub.values()), 'effective modification')
    return (len(sub), t + sum(E[i] - sum(v) for i, v in sub.items()))  # m11


def minus(x, y):
    return tuple(a - b for a, b in zip(x, y))


def test_windows():
    counts = []
    for B in range(10):
        seen = set()
        for family, r in [('u', 2), ('w', 1), ('v', 0)]:
            for x in range(-4 * B - 3, 4 * B + 4):
                j = -x if r == 2 else x
                if (r != 1 and x < 0) or j + r * B < 0 or -j + (4 - r) * B < 0:
                    continue
                E, t, tsub, A, C = flags(family, x)
                ck(min(E) >= -B and sum(E) + t == 0, 'window and total class')
                iac = {i: tuple(max(y, z) for y, z in zip(A[i], C[i])) for i in A.keys() & C.keys()}  # m12
                abc, cdc, h = cls(E, tsub, A), cls(E, tsub, C), cls(E, tsub, iac)
                ck(abc == cdc == (2, 0), 'both half flags')
                ck(h == (r, j), 'intersection')
                full = (4, t + sum(E))
                s = minus(abc, minus(h, cdc))
                grid = (h, minus(cdc, h), minus(abc, h), minus(full, s))
                ck(grid == ((r, j), (2 - r, -j), (2 - r, -j), (r, j)), 'associated grid')
                seen.add((family, x))
        expected = {('u', n) for n in range(2 * B + 1)}
        expected |= {('w', m) for m in range(-B, 3 * B + 1)}
        expected |= {('v', d) for d in range(4 * B + 1)}
        ck(seen == expected and len(seen) == 10 * B + 3, 'exact window')  # m36
        counts.append(len(seen))
    return counts


# Regular Kronecker (1,1), U = C^2 minus origin of weight y-x twice.
# Separate arithmetic in H_T(U)=Q[x,d]/d^2, y=x+d, and Q[x,y].
def kronecker():
    def rem(i, j):
        a = {(i + j, 0): 1}
        if j:
            a[i + j - 1, 1] = j  # m13
        return a
    for i in range(4):
        for j in range(4):
            linear = add(rem(i, j + 1), rem(i + 1, j), -1)
            ck(linear == {(i + j, 1): 1}, 'delta nonzero')
            euler = add(add(rem(i, j + 2), rem(i + 1, j + 1), -2), rem(i + 2, j))  # m14
            ck(not euler, 'Euler relation')
    wt = [(1, -1), (1, -1)]  # m15
    ck(all(w != (0, 0) for w in wt), 'no fixed nonzero arrow pair')
    ck(rem(0, 0) == {(0, 0): 1}, 'unit survives before localization')


def falling(n, k):
    return factorial(n) // factorial(n - k) if n >= k else 0


def jets(nodes, K):
    size = len(nodes) * (K + 1)
    return [[falling(n, k) * u ** (n - k) if k <= n else 0  # m16
             for u in nodes for k in range(K + 1)] for n in range(size)]


def determinant(M):
    a = [row[:] for row in M]
    prev = 1
    sign = 1
    for j in range(len(a) - 1):
        pivot = next((i for i in range(j, len(a)) if a[i][j]), None)
        if pivot is None:
            return 0
        if j != pivot:
            a[pivot], a[j] = a[j], a[pivot]
            sign = -sign
        for i in range(j + 1, len(a)):
            for k in range(j + 1, len(a)):
                val = a[j][j] * a[i][k] - a[i][j] * a[j][k]
                ck(val % prev == 0, 'Bareiss exactness')
                a[i][k] = val // prev
        prev = a[j][j]
    return sign * a[-1][-1]


def hermite():
    for nodes in [(-3,), (0, 3), (-2, 1, 5), (1, 1), (4, -1, -3)]:
        for K in (1, 2, 3):
            e = len(nodes)
            J = jets(nodes, K)
            v = prod((nodes[j] - nodes[i]) ** ((K + 1) ** 2) for j in range(e) for i in range(j))  # m17
            v *= prod(factorial(k) for k in range(K + 1)) ** e  # m18
            ck(determinant(J) == v, 'confluent determinant')
            qr = rank([{j: z for j, z in enumerate(row) if z} for row in J])
            ck(qr == (K + 1) * len(set(nodes)), 'jet rank with or without collision')


# One nontrivial stage of rank 1 and degree c, then E. Fixed component
# (i,mask,k) with divisor P^k, labelled support (P^1)^t; k=0 kept as P^0.
def components(lines, t, c):
    ans = []
    for i, a in enumerate(lines):
        for mask in product((0, 1), repeat=t):
            k = a + sum(mask) - c  # m19
            if k >= 0:
                ans.append((i, mask, k))
    return ans


def restrictions(lines, t, c, nodes):
    out = []
    parts = components(lines, t, c)
    biggest = max(p[2] for p in parts)
    J = jets(nodes, max(2, biggest + 1))
    for i, mask, k in parts:
        caps = (1,) * t + (k, 1)
        N = len(caps)
        one = {(0,) * N: 1}
        h = mon(t, N) if k else {}
        omega = mon(t + 1, N)
        vals = []
        for final in (False, True):
            roots = []
            for s, a in enumerate(lines):
                if s == i or final:
                    e = a if final else a - k  # m20
                    neg_h = {} if final else scale(h, -1)  # m21
                    roots.append((nodes[s], add(neg_h, omega, e), 1, 'line'))
            for s in range(t):
                if mask[s] or final:
                    p = mon(s, N)
                    roots.append((nodes[len(lines) + s], {}, 1, 'tor'))
                    roots.append((nodes[len(lines) + s], scale(add(p, omega), -1), -1, 'tor'))  # m22
            for n in range(len(J)):
                actual = {}
                for u, z, sign, _ in roots:
                    actual = add(actual, power(add(scale(one, u), z), n, caps), sign)
                # Compute independently by separated jets, n! ch_n, not a truncated
                # evaluation of the preceding power. Torsion has one diagonal divisor.
                xa, xb = {}, {}
                short = caps[:-1]
                o = {(0,) * len(short): 1}
                for s, a in enumerate(lines):
                    if not final and s != i:
                        continue
                    u = nodes[s]
                    K = 0 if final else k
                    for l in range(min(n, K) + 1):
                        monom = (0,) * t + (l,)
                        acoef = comb(n, l) * u ** (n - l) * (-1) ** l  # m23
                        xa = add(xa, {monom: acoef})
                        if n > l:
                            bc = falling(n, l + 1) // factorial(l)
                            bc *= u ** (n - l - 1) * (-1) ** l * (a - K)  # m24
                            xb = add(xb, {monom: bc})
                for s in range(t):
                    if not final and not mask[s]:
                        continue
                    p = mon(s, len(short))
                    u = nodes[len(lines) + s]
                    if n >= 1:
                        ac = n * u ** (n - 1)  # m25
                        xa = add(xa, p, ac)
                        xb = add(xb, o, ac)
                    if n >= 2:
                        bc = -n * (n - 1) * u ** (n - 2)  # m26
                        xb = add(xb, p, bc)
                A = {g[:-1]: v for g, v in actual.items() if g[-1] == 0}  # m27
                B = {g[:-1]: v for g, v in actual.items() if g[-1] == 1}  # m28
                ck(A == xa and B == xb, 'universal K-class vs separated jets')
                vals.extend([A, B])
        out.append(vals)
    return parts, out


def algebra(parts, inputs, t):
    caps = [(1,) * t + (k,) for _, _, k in parts]
    coords = [(i, e) for i, cap in enumerate(caps) for e in basis(cap)]
    dim = len(coords)
    gens = []
    for j in range(len(inputs[0])):
        gens.append({(i, e): a for i, co in enumerate(inputs) for e, a in co[j].items()})
    def mult(x, y):
        d = {}
        for (i, e), a in x.items():
            for (j, f), b in y.items():
                if i != j:  # m29
                    continue
                g = tuple(v + w for v, w in zip(e, f))
                if all(v <= w for v, w in zip(g, caps[i])):
                    d[i, g] = d.get((i, g), 0) + a * b
        return {m: a for m, a in d.items() if a}
    unit = {(i, (0,) * (t + 1)): 1 for i in range(len(parts))}
    ck(all(mult(unit, y) == y for y in [unit] + gens), 'componentwise unit')
    piv, todo = {}, []
    # No injection of component units or separate support classes.
    for g in [unit] + gens:
        if insert(piv, g):
            todo.append(g)
    small = todo[:]
    for x in todo:
        if len(piv) == dim:
            break
        for y in small:
            g = mult(x, y)
            if insert(piv, g):
                todo.append(g)
    ck(len(piv) == dim, 'global ch algebra spans each monomial on each piece')
    return dim


def kernel_rank(parts, t, on_diag=False, outputs=None):
    # On diagonal the two integral generators restrict to the same h; the
    # domain for this separate test is the pulled-back geometrical fiber product.
    nb = 1 if on_diag else t
    H = basis((1,) * nb)
    dims = [k + 1 for _, _, k in parts]
    mats = []
    target = dims if outputs is None else [k + 1 for _, _, k in outputs]
    for v, a in enumerate(target):
        for w, b in enumerate(dims):
            for e in H:
                for i, j in product(range(a), range(b)):
                    img = {}
                    for f, l in product(H, range(b)):
                        if j + l != b - 1:  # m30
                            continue
                        g = tuple(x + y for x, y in zip(e, f))
                        if any(z > 1 for z in g):  # m31
                            continue
                        # (input component, support exponent, source degree;
                        #  output component, support exponent, target degree).
                        key = (w, f, l, v, g, i)  # m32
                        img[key] = 1
                    mats.append(img)
    qdim = len(H) * sum(dims) * sum(target)
    ck(len(mats) == qdim and rank(mats) == qdim, 'relative kernel injectivity')
    return qdim


def collision_test():
    cap = (1, 1)
    p, q = mon(0, 2), mon(1, 2)
    def pull(a):
        y = {}
        for e, v in a.items():
            n = sum(e)
            if n <= 1:  # m33
                y = add(y, {(n,): v})
        return y
    ck(pull(p) == pull(q) == {(1,): 1}, 'diagonal support restriction')
    ck(mul(p, q, cap) == {(1, 1): 1} and not pull(mul(p, q, cap)), 'diagonal nilpotents')
    # Two separate labelled characters remain separable at coinciding support.
    for n in range(1, 6):
        x = add(scale(p, n * 2 ** (n - 1)), q, n * 5 ** (n - 1))
        ck(pull(x) == {(1,): n * (2 ** (n - 1) + 5 ** (n - 1))}, 'labelled support')


def multistage():
    # O(-3) subset O(-1) subset O, drop spaces P^2 x P^1. Recover
    # their hyperplane classes from consecutive A linear terms.
    h, g = mon(0, 2), mon(1, 2)
    cap = (2, 1)
    A1 = scale(add(h, g), -1)  # m34
    A2 = scale(g, -1)  # m35
    ck(add(A2, A1, -1) == h and scale(A2, -1) == g, 'two independent drops')
    rows = [mul(power(A1, i, cap), power(A2, j, cap), cap) for i in range(4) for j in range(2)]
    ck(rank(rows) == 6 and power(A1, 3, cap) == {(2, 1): -3}, 'joint nilpotent order')


def run():
    counts = test_windows()
    kronecker()
    hermite()
    collision_test()
    multistage()
    cases = [((0,), 0, -2, 1, 3, 9), ((0, 0), 0, -1, 2, 4, 16),
             ((0,), 1, 0, 2, 6, 18), ((1, -1), 1, 0, 3, 12, 72),
             ((0,), 2, 0, 4, 32, 256)]
    summary = []
    for lines, t, c, npart, dim, km in cases:
        nodes = (-3, 2, 7, 11)[:len(lines) + t]
        parts, vals = restrictions(lines, t, c, nodes)
        ck(len(parts) == npart, 'number of fixed pieces')
        ar, kr = algebra(parts, vals, t), kernel_rank(parts, t)
        ck((ar, kr) == (dim, km), 'known dimensions')
        if t == 2:
            ck(kernel_rank(parts, t, True) == 128, 'diagonal kernel dimension')  # m37
        summary.append((len(lines), sum(lines) + t, npart, ar, kr))
    a = (1, -1)
    src, vals = restrictions(a, 1, 1, (3, 5, 7))
    ck(algebra(src, vals, 1) == 6, 'asymmetric input')
    ck(kernel_rank(src, 1, outputs=components(a, 1, 0)) == 36, 'rectangular word pair')  # m38
    return counts, summary


# Physical mutations are applied to the executable prefix only.
MUT = [
    ('x + y', 'x + 2 * y'), ('j <= k', 'j < k'), ('q + int', 'q - int'),
    ('-b, -c', 'b, -c'), ('(0, x)', '(x, 0)'), ('-x, -x', 'x, -x'),
    ('x - b', 'x + b'), ('x - c', 'x + c'), ('d + f', 'd + f + 1'),
    ('b + c', 'b + c + 1'), ('E[i] - sum', 'E[i] + sum'), ('max(y, z)', 'min(y, z)'),
    ('] = j', '] = 2 * j'), (', -2)', ', -1)'), ('(1, -1), (1, -1)', '(0, 0), (1, -1)'),
    ('falling(n, k)', 'comb(n, k)'), ('** 2)', '** 1)'), ('factorial(k)', 'factorial(k + 1)'),
    ('a + sum(mask)', 'a - sum(mask)'), ('a - k', 'a + k'), ('scale(h, -1)', 'scale(h, 1)'),
    ('add(p, omega)', 'add(p, omega, -1)'), ('(-1) ** l', '1 ** l'), ('(a - K)', '(a + K)'),
    ('n * u', '(n + 1) * u'), ('-n * (n - 1)', 'n * (n - 1)'), ('== 0', '== 1'),
    ('== 1', '== 0'), ('i != j', 'i == j'), ('b - 1', 'b'), ('z > 1', 'z >= 1'),
    ('v, g, i', 'v, g, 0'), ('n <= 1', 'n <= 2'), ('add(h, g)', 'add(h, g, -1)'),
    ('scale(g, -1)', 'scale(g, 1)'), ('10 * B + 3', '10 * B + 2'),
    ('== 128', '== 64'), ('== 36', '== 18'),
]


def policy(raw):
    if not raw.isascii() or b'\r' in raw or not raw.endswith(b'\n') or raw.startswith(b'#!'):
        raise RuntimeError('source format')
    if max(map(len, raw.splitlines())) > 115 or b'bit_' + b'count' in raw:
        raise RuntimeError('source limits')
    for x in ast.walk(ast.parse(raw, feature_version=(3, 9))):
        is_fl = isinstance(x, ast.Constant) and type(x.value).__name__ == 'fl' + 'oat'
        if isinstance(x, (ast.Div, ast.Assert)) or is_fl:
            raise RuntimeError('source syntax constraints')


def flags_ok(lev):
    return (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize) == (1, 1, lev)


def mutate(raw):
    prefix, tail = raw.decode('ascii').split('# Physical mutations', 1)
    lines = prefix.splitlines(True)
    drv_src = (
        "import importlib.util, sys\n"
        "sp = importlib.util.spec_from_file_location('mut', sys.argv[1])\n"
        "m = importlib.util.module_from_spec(sp)\n"
        "sp.loader.exec_module(m)\n"
        "try:\n"
        "    m.run()\n"
        "except m.MathFailure as ex:\n"
        "    print('MATH_FAIL:', ex)\n"
        "    sys.exit(17)\n"
        "sys.exit(0)\n"
    )
    with tempfile.TemporaryDirectory(prefix='sy_ref_') as tmp:
        p = Path(tmp, 'mutant.py')
        drv = Path(tmp, 'run_mut.py')
        drv.write_bytes(drv_src.encode('ascii'))
        lev = sys.flags.optimize
        if lev not in (0, 1) or not flags_ok(lev):
            raise RuntimeError('run with -B -S, optionally -O')
        for i, (old, new) in enumerate(MUT, 1):
            tag = '# m%02d' % i
            hits = [n for n, line in enumerate(lines) if line.rstrip().endswith(tag)]
            if len(hits) != 1 or lines[hits[0]].count(old) != 1:
                raise RuntimeError('bad physical mutation target %02d' % i)
            copy = lines[:]
            j = hits[0]
            copy[j] = copy[j].replace(old, new)
            p.write_bytes((''.join(copy) + '# Physical mutations' + tail).encode('ascii'))
            args = [sys.executable, '-B', '-S'] + (['-O'] if lev else []) + [str(drv), str(p)]
            res = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=60)
            if res.returncode != 17 or res.stderr or not res.stdout.startswith(b'MATH_FAIL: '):
                note = (i, res.stdout[:200], res.stderr[:200])
                raise RuntimeError('survived/nonmath failure %02d: %r %r' % note)
    return len(MUT)


def main():
    if sys.argv[1:]:
        sys.stderr.write('ERROR: unexpected CLI arguments\n')
        return 24
    if sys.flags.optimize not in (0, 1) or not flags_ok(sys.flags.optimize):
        sys.stderr.write('ERROR: run with -B -S (and optional -O)\n')
        return 25
    try:
        counts, rows = run()
    except MathFailure as ex:
        print('MATH_FAIL:', ex)
        return 17
    raw = Path(__file__).read_bytes()
    policy(raw)
    print('Exact counts B=0..9:', ','.join(map(str, counts)), 'witness grids:', sum(counts))
    print('Regular (1,1): unit nonzero, delta nonzero, delta^2 zero; generic localization kills.')
    print('Hermite: 15 exact determinant/rank tests, including repeated-character controls.')
    print('alpha | components | global ring span | relative operator rank')
    for r, d, n, ar, kr in rows:
        print('(%d,%d) | %d | %d | %d' % (r, d, n, ar, kr))
    print('Two supports: diagonal pullback rank 128; two successive line drops: span 6.')
    print('Distinct input/output words over (2,1): source dimension 6; relative kernel rank 36.')
    print('Finite exact tests only; no assertion of general geometric faithfulness or priority.')
    print('One-line physical mathematical mutants rejected:', mutate(raw))
    return 0


if __name__ == '__main__':
    sys.exit(main())

