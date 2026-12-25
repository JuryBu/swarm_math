import itertools as it
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import sys


def check(flag, tag):
    if not flag:
        print('MATH_FAIL:' + tag)
        raise SystemExit(73)


def norm(seq):
    d = {}
    return tuple(d.setdefault(x, len(d)) for x in seq)


def join(p, q):
    parent = list(range(len(p)))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for w in (p, q):
        first = {}
        for i, a in enumerate(w):
            parent[find(i)] = find(first.setdefault(a, i))
    return norm(find(i) for i in range(len(p)))


def meet(p, q):
    return norm(zip(p, q))


def partitions(n):
    if n == 0:
        yield ()
    else:
        for row in partitions(n - 1):
            for a in range(max(row, default=-1) + 2):
                yield row + (a,)


def compatible(p, f):
    return len(set(zip(p, (p[i] for i in f)))) == len(set(p))


def copied(a, b, d):
    pts = [(i, j) for i in range(len(a)) for j in range(len(a)) if a[i] == a[j]]
    b2 = norm((b[i], b[j]) for i, j in pts)
    d2 = norm((d[i], d[j]) for i, j in pts)
    s = join(b2, d2)
    eta = norm(x for x, y in pts)
    cross = meet(s, eta)
    isdiag = tuple(x == y for x, y in pts)
    check(len(set(zip(s, isdiag))) == len(set(s)), 'T4')
    check(meet(s, eta) != eta, 'T4')
    return pts, s, cross


def grids():
    perms = list(it.permutations(range(6)))
    def form(p):
        rows = tuple(sorted(tuple(sorted(p[v:v + 3])) for v in (0, 3)))
        cols = tuple(sorted(tuple(sorted((p[i], p[i + 3]))) for i in range(3)))
        return rows, cols
    gs = sorted({form(p) for p in perms})
    A, B, D = [], [], []
    for i, (rows, cols) in enumerate(gs):
        for x in range(6):
            A.append(i * 2 + next(j for j, row in enumerate(rows) if x in row))
            B.append(x)
            D.append(i * 3 + next(j for j, col in enumerate(cols) if x in col))
    A, B, D = map(norm, (A, B, D))
    gamma = norm(divmod(i, 6)[0] for i in range(len(A)))
    zero = tuple(range(len(A)))
    check(join(A, D) == gamma and meet(A, D) == zero and meet(B, gamma) == zero, 'T4')
    check(len(set(join(B, A))) == 1 and len(set(join(B, D))) == 1, 'T4')
    pts, s, t = copied(A, B, D)
    check(len(gs) == 60 and len(A) == 360 and len(pts) == 1080, 'T4')
    check(sorted(s.count(c) for c in set(s)) == [360, 720], 'T4')
    check(len(set(t)) == 720 and t[1] == t[2], 'T4')
    return perms, form


def freese():
    a = (0, 0, 1, 2)
    b = (0, 1, 0, 1)
    d = (0, 1, 2, 2)
    ops = [f for f in it.product(range(4), repeat=4) if all(compatible(p, f) for p in (a, b, d))]
    actual = {p for p in partitions(4) if all(compatible(p, f) for f in ops)}
    check(actual == {tuple(range(4)), a, b, d, join(a, d), (0, 0, 0, 0)}, 'T4')
    pts, s, t = copied(a, b, d)
    check(len(ops) == 10 and len(pts) == 6 and len(set(t)) == 6, 'T4')
    lift = [tuple(pts.index((f[i], f[j])) for i, j in pts) for f in ops]
    cs = [p for p in partitions(6) if all(compatible(p, f) for f in lift)]
    check(len(cs) == 21, 'T4')
    grids()


def subgroups():
    ps, form = grids()
    idx = {p: i for i, p in enumerate(ps)}
    mul = [[idx[tuple(p[i] for i in q)] for q in ps] for p in ps]
    inv = [row.index(0) for row in mul]
    def gen(gens):
        seen = {0}
        q = [0]
        for x in q:
            for t in gens:
                y = mul[x][t]
                if y not in seen:
                    seen.add(y)
                    q.append(y)
        return frozenset(seen)
    swaps = []
    for i in range(5):
        q = list(range(6))
        q[i], q[i + 1] = q[i + 1], q[i]
        swaps.append(idx[tuple(q)])
    auto = [[mul[t][mul[x][inv[t]]] for x in range(len(ps))] for t in swaps]
    subs = {frozenset([0])}
    reps = [((), frozenset([0]))]
    for gens, h in reps:
        done = set(h)
        for x in range(len(ps)):
            if x in done:
                continue
            done.update(mul[x][v] for v in h)
            cand = gen(gens + (x,))
            if cand in subs:
                continue
            reps.append((gens + (x,), cand))
            conj = [cand]
            subs.add(cand)
            for t in conj:
                for row in auto:
                    v = frozenset(row[j] for j in t)
                    if v not in subs:
                        subs.add(v)
                        conj.append(v)
    hs = {i for i, p in enumerate(ps) if form(p) == form(ps[0])}
    hc = {i for i, p in enumerate(ps) if p[0] == 0}
    h0 = hs & hc
    fam = [k for k in subs if k <= hs]
    a = [k for k in fam if h0 <= k]
    sep = len(fam) * len(a) + 2 * len(subs)
    mix = sum(divmod(len(hs), len(k))[0] for k in a) + 7
    check((len(subs), len(reps), len(hs), len(hc), len(h0)) == (1455, 56, 12, 120, 2), 'T4')
    check((len(fam), len(a), sep, mix) == (16, 4, 2974, 19), 'T4')
    check(len(a) + sum(hc <= h for h in subs) == 6, 'T4')
    print('DUPLICATE', len(fam), len(a), sep, mix, sep + mix)


MUTATIONS = (
    ('i * 2 + next', 'i * 1 + next'),
    ('i * 3 + next', 'i * 2 + next'),
    ('b2 = norm((b[i], b[j])', 'b2 = norm((b[i] % 1, b[j])'),
    ('d2 = norm((d[i], d[j])', 'd2 = norm((d[i], d[j] % 1)'),
    ('eta = norm(x for x, y in pts)', 'eta = norm(x + y for x, y in pts)'),
    ('d = (0, 1, 2, 2)', 'd = (0, 0, 2, 2)'),
    ('a = (0, 0, 1, 2)', 'a = (0, 0, 1, 1)'),
    ('b = (0, 1, 0, 1)', 'b = (0, 0, 1, 1)'),
)

def worker(path, mode, args):
    return run([sys.executable, '-B', '-S'] + mode + [str(path)] + args, capture_output=True, timeout=140)


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
    sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))
    args = sys.argv[1:]
    if args == ['clean']:
        freese()
        subgroups()
        print('FIORAVANTI_39309_OK')
        return
    if args == ['mut']:
        freese()
        return
    if args:
        raise SystemExit(2)
    source = Path(__file__).resolve()
    raw = source.read_bytes()
    check(not any(c > 127 or c in (13, 47, 92) for c in raw), 'FORMAT')
    check(max(map(len, raw.splitlines())) <= 115 and bytes((42, 42)) not in raw, 'FORMAT')
    code = raw.decode('ascii')
    core, sep, tail = code.partition('MUTATIONS = (')
    check(bool(sep), 'FORMAT')
    modes = ([], ['-O'])
    clean = [worker(source, mode, ['clean']) for mode in modes]
    for got in clean:
        check(got.returncode == 0 and not got.stderr, 'BASE')
    check(clean[0].stdout == clean[1].stdout, 'BYTES')
    with TemporaryDirectory() as td:
        path = Path(td).joinpath('change.py')
        for pos, (old, new) in enumerate(MUTATIONS):
            check(core.count(old) == 1 and old != new, 'LOCUS' + str(pos))
            path.write_bytes((core.replace(old, new, 1) + sep + tail).encode('ascii'))
            for mode in modes:
                got = worker(path, mode, ['mut'])
                expect = ('MATH_FAIL:T4' + chr(10)).encode('ascii')
                check((got.returncode, got.stdout, got.stderr) == (73, expect, b''), 'KILL' + str(pos))
    sys.stdout.write(clean[0].stdout.decode('ascii'))
    print('PHYSICAL', len(MUTATIONS), 'EACH_MODE', 'STDOUT_IDENTICAL')


if __name__ == '__main__':
    main()
