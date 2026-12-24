import sys
import subprocess
import tempfile
from fractions import Fraction
from functools import lru_cache
from itertools import product
from pathlib import Path

P = 1009


def need(x, why):
    if not x:
        raise ValueError(why)


@lru_cache(None)
def mons(n, d):
    if d < 0:
        return ()
    if n == 1:
        return ((d,),)
    return tuple(u + (j,) for j in range(d + 1) for u in mons(n - 1, d - j))


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def divides(x, y):
    return all(a <= b for a, b in zip(x, y))


def dense(degs, flag, seed):
    fs = []
    n = len(degs)
    v = seed
    for i, d in enumerate(degs):
        f = {}
        for u in mons(n, d):
            if flag and any(u[i + 1:]):
                continue
            v = (48271 * v) % 2147483647
            f[u] = (v % 47) - 23
        fs.append(f)
    return fs


def sparse(n, m):
    if n == 4:
        fs = [
            {'2000': 1, '0110': 1},
            {'0200': 1, '1010': 1},
            {'0020': 1, '1100': 1},
            {'0030': 1, '1011': 1, '0111': 2, '0021': -1,
             '1002': -1, '0102': -2, '0012': 2, '0003': 3},
        ]
    else:
        fs = [
            {'200': 1, '110': 1, '020': 1},
            {'120': 1, '030': -1},
            {'300': 2, '210': -1, '120': 3, '030': 1, '201': -1,
             '111': 2, '021': 3, '102': 1, '012': -2, '003': 3},
        ]
    result = []
    for i, f in enumerate(fs):
        poly = {}
        for w, v in f.items():
            u = tuple(map(int, w))
            if i == n - 1:
                u = u[:-1] + (u[-1] + m - 3,)
            poly[u] = v
        result.append(poly)
    return result


def matrix(fs, degs, d):
    n = len(degs)
    mon = mons(n, d)
    ix = dict((u, j) for j, u in enumerate(mon))
    mat = []
    for i, f in enumerate(fs):
        for a in mons(n, d - degs[i]):
            if any(a[j] >= degs[j] for j in range(i)):
                continue
            row = [0] * len(mon)
            for b, c in f.items():
                row[ix[add(a, b)]] = c % P
            mat.append(row)
    return mat


def echelon(mat):
    if not mat:
        return [], []
    a = [x[:] for x in mat]
    piv = []
    j = 0
    for k in range(len(a[0])):
        t = next((t for t in range(j, len(a)) if a[t][k]), None)
        if t is None:
            continue
        a[t], a[j] = a[j], a[t]
        inv = pow(a[j][k], P - 2, P)
        a[j] = [(v * inv) % P for v in a[j]]
        for t in range(len(a)):
            if t == j or a[t][k] == 0:
                continue
            c = a[t][k]
            a[t] = [(v - c * w) % P for v, w in zip(a[t], a[j])]
        piv.append(k)
        j += 1
        if j == len(a):
            break
    return piv, a


def checksys(fs, ds, end, mode):
    n = len(ds)
    old = []
    stats = []
    for d in range(2, end + 1):
        mon = mons(n, d)
        inherited = set(i for i, u in enumerate(mon) if any(divides(g, u) for g in old))
        h = sum(sum(b) == d for b in product(*(range(a) for a in ds)))
        rank = len(mon) - h
        new = [i for i in range(len(mon)) if i not in inherited][:rank - len(inherited)]
        predicted = sorted(inherited.union(new))
        mat = matrix(fs, ds, d)
        piv, rr = echelon(mat)
        need(len(mat) == rank and piv == predicted, ('shape', n, ds, d, mode, piv, predicted))
        free = [k for k in range(len(mon)) if k not in piv]
        nonzero = 0
        exact_vals = []
        for k in new:
            vals = [rr[piv.index(k)][j] for j in free]
            if mode == 'full' or (mode == 'high' and d >= ds[-1]):
                need(all(vals), ('tail', ds, d, mon[k], vals))
                nonzero += len(vals)
            if mode == 'high' and d == ds[-1] + 2 and n == 4:
                exact_vals.extend(vals)
        if mode == 'high' and d == ds[-1] + 2 and n == 4:
            need(exact_vals == [(-v * pow(28, P - 2, P)) % P for v in (45, 33, 9)], 'exact tail residues')
        old.extend(mon[k] for k in new)
        stats.append((d, h, len(new), nonzero))
    return stats


def exact_row(n):
    ds = ((2, 3) if n == 3 else (2, 2, 2)) + (3,)
    mat = matrix(sparse(n, 3), ds, 5)
    a = [[v if 2 * v < P else v - P for v in row] for row in mat]
    N = len(a)
    need(len(a[0]) == N + 1, 'one free monomial')
    last = 1
    for j in range(N - 1):
        i = next(i for i in range(j, N) if a[i][j])
        a[i], a[j] = a[j], a[i]
        t = a[j][j]
        for i in range(j + 1, N):
            s = a[i][j]
            for z in range(j + 1, N + 1):
                val, rem = divmod(t * a[i][z] - s * a[j][z], last)
                need(rem == 0, 'exact division')
                a[i][z] = val
            a[i][j] = 0
        last = t
    sol = [Fraction(0)] * N
    for j in reversed(range(N)):
        sol[j] = Fraction(a[j][-1] - sum(a[j][i] * sol[i] for i in range(j + 1, N)), a[j][j])
    return sol[-(n - 1):]


def exact_block(n, k):
    ds = (2, 3) if n == 2 else (2, 2, 2)
    fs = [dict((u[:-1], v) for u, v in f.items()) for f in sparse(n + 1, 3)[:-1]]
    a = [[x if 2 * x < P else x - P for x in row] for row in matrix(fs, ds, k)]
    N = len(a)
    need(len(a[0]) == N, 'square block')
    last = 1
    for j in range(N - 1):
        i = next(i for i in range(j, N) if a[i][j])
        a[i], a[j] = a[j], a[i]
        t = a[j][j]
        for i in range(j + 1, N):
            s = a[i][j]
            for z in range(j + 1, N):
                q, r = divmod(t * a[i][z] - s * a[j][z], last)
                need(r == 0, 'divisibility')
                a[i][z] = q
            a[i][j] = 0
        last = t
    return abs(a[-1][-1])


def quick():
    need(mons(2, 2) == ((2, 0), (1, 1), (0, 2)), 'grevlex order')
    need(not mons(2, -1), 'negative degree')
    need(add((1, 0), (2, 3)) == (3, 3), 'multiply monomials')
    need(divides((2, 1), (2, 2)) and not divides((2, 2), (3, 1)), 'divisor')
    ds = (2, 2, 2, 2)
    ff = dense(ds, True, 42)
    need(all(not any(u[i + 1:]) for i, f in enumerate(ff) for u in f), 'genuine flag')
    need(ff[0].get((2, 0, 0, 0)) == ((48271 * 42) % 2147483647) % 47 - 23, 'coefficient')
    need(len(matrix(ff, ds, 4)) == 34, 'specified columns')
    piv, rr = echelon([[0, 1, 5], [1, 1, 2]])
    need(piv == [0, 1] and rr == [[1, 0, P - 3], [0, 1, 5]], 'normalized elimination')
    need(echelon([[2, 6]]) == ([0], [[1, 3]]), 'nonunit pivot')
    need(exact_block(2, 4) == 3 and exact_block(3, 4) == 8, 'determinants')
    need(sparse(3, 5)[-1].get((0, 0, 5)) == 3, 'translated column')
    need(exact_row(3) == [Fraction(57, 185), Fraction(-69, 185)], 'ternary tail')
    need(exact_row(4) == [Fraction(-45, 28), Fraction(-33, 28), Fraction(-9, 28)], 'quaternary tail')


def comprehensive():
    quick()
    full_totals = {}
    sparse_high = {}
    for n in (3, 4):
        full_totals[n] = []
        for m in range(3 if n == 3 else 2, 6):
            ds = ((2, 3) if n == 3 else (2, 2, 2)) + (m,)
            for mode in ('full', 'flag'):
                st = checksys(dense(ds, mode == 'flag', 42), ds, m + 3, mode)
                if mode == 'full':
                    full_totals[n].append(sum(item[3] for item in st))
            if m == 5:
                sh = checksys(sparse(n, m), ds, m + 3, 'high')
                sparse_high[n] = [item[3] for item in sh if item[0] >= 5]
        dets = [exact_block(n - 1, k) for k in range(4, 10)]
        need(dets == ([3] * 6 if n == 3 else [8] * 6), ('block dets', n, dets))
    need(full_totals[3] == [23, 29, 30], ('ternary full totals', full_totals[3]))
    need(full_totals[4] == [43, 57, 66, 67], ('quaternary full totals', full_totals[4]))
    need(sparse_high[3] == [5, 6, 2, 0], ('ternary sparse high', sparse_high[3]))
    need(sparse_high[4] == [7, 12, 3, 0], ('quaternary sparse high', sparse_high[4]))
    return full_totals, sparse_high


def mutations():
    pairs = [
        ('range(d + 1) for u in mons', 'reversed(range(d + 1)) for u in mons'),
        ('tuple(a + b for', 'tuple(a - b for'),
        ('all(a <= b for', 'all(a < b for'),
        ('if flag and any(u[i + 1:])', 'if flag and any(u[i + 2:])'),
        ('(48271 * v)', '(48273 * v)'),
        ('(v % 47) - 23', '(v % 47) - 21'),
        ('a[j] >= degs[j]', 'a[j] > degs[j]'),
        ('P - 2, P)' + chr(10) + '        a[j]', 'P - 1, P)' + chr(10) + '        a[j]'),
        ('v - c * w', 'v + c * w'),
        (chr(39) + '110' + chr(39) + ': 1, ' + chr(39) + '020' + chr(39) + ': 1',
         chr(39) + '110' + chr(39) + ': 2, ' + chr(39) + '020' + chr(39) + ': 1'),
        (chr(39) + '120' + chr(39) + ': 1, ' + chr(39) + '030' + chr(39) + ': -1',
         chr(39) + '120' + chr(39) + ': 1, ' + chr(39) + '030' + chr(39) + ': 1'),
        (chr(39) + '2000' + chr(39) + ': 1, ' + chr(39) + '0110' + chr(39) + ': 1',
         chr(39) + '2000' + chr(39) + ': 1, ' + chr(39) + '0110' + chr(39) + ': 2'),
        (chr(39) + '1002' + chr(39) + ': -1, ' + chr(39) + '0102' + chr(39) + ': -2',
         chr(39) + '1002' + chr(39) + ': 1, ' + chr(39) + '0102' + chr(39) + ': -2'),
        (chr(39) + '111' + chr(39) + ': 2, ' + chr(39) + '021' + chr(39) + ': 3',
         chr(39) + '111' + chr(39) + ': 3, ' + chr(39) + '021' + chr(39) + ': 3'),
        ('u[-1] + m - 3', 'u[-1] + m - 2'),
    ]
    raw = Path(__file__).read_text(encoding='ascii')
    core, sep, harness = raw.partition('def mutations():')
    need(sep != '', 'mutation boundary')
    killed = 0
    with tempfile.TemporaryDirectory() as td:
        for i, (src, dst) in enumerate(pairs):
            need(core.count(src) == 1, ('ambiguous mutation', i, src, core.count(src)))
            variant = core.replace(src, dst) + sep + harness
            path = Path(td, 'mutant' + str(i) + '.py')
            path.write_bytes(variant.encode('ascii'))
            args = [sys.executable, '-B', '-S']
            if not __debug__:
                args.append('-O')
            cp = subprocess.run(args + [str(path), '--leaf'], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            need(cp.returncode == 7 and cp.stdout.startswith(b'REJECT '),
                 ('surviving or invalid mutation', i, cp.stdout, cp.stderr))
            killed += 1
    return killed


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
    sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))
    if sys.argv[1:] == ['--leaf']:
        try:
            quick()
        except (ValueError, StopIteration, ZeroDivisionError) as e:
            print('REJECT', type(e).__name__, e)
            return 7
        return 0
    full_totals, sparse_high = comprehensive()
    killed = mutations()
    print('PASS: KLING_2612_36742 TERNARY_FULL=' + str(full_totals[3]) +
          ' QUAT_FULL=' + str(full_totals[4]) +
          ' BLOCK_DETS=(3,8) MUTATIONS=' + str(killed) + '_KILLED')
    return 0


if __name__ == '__main__':
    sys.exit(main())
