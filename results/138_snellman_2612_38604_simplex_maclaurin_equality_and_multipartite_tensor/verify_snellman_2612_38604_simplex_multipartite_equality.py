import itertools as it
from math import comb, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import sys


def check(flag, tag):
    if not flag:
        print('MATH_FAIL:' + tag)
        raise SystemExit(73)


def verify_simplex():
    for k, r, u in [(2, 3, (0, 2, 2)), (3, 3, (2, 2, 2)), (3, 4, (0, 1, 1, 0, 1, 0))]:
        eval_simplex(k, r, u)
    for k, r in ((2, 4), (3, 4), (4, 5)):
        for weights in it.product((0, 1), repeat=comb(r, k - 1)):
            eval_simplex(k, r, weights)
        for c in (0, 1, 3):
            eval_simplex(k, r, [c] * comb(r, k - 1))
    # One rectangular three-colour tensor; the local Holder bound is exact.
    q = ((1, 2), (0, 3), (2, 1))
    faces = ((0, 1), (0, 2), (1, 2))
    def fv(f, x):
        return prod(q[i][x[i]] for i in f)
    xlist = list(it.product((0, 1), repeat=3))
    total = sum(prod(fv(f, x) for f in faces) for x in xlist)
    norms = [sum(pow(fv(f, x), 2) for x in xlist if x[3 - sum(f)] == 0) for f in faces]
    check(total == 225 and total * total == prod(norms), 'T3')


def eval_simplex(k, r, vals):
    labels = list(it.combinations(range(r), k - 1))
    weights = dict(zip(labels, vals))
    power = k - 1
    mass = sum(pow(x, power) for x in vals)
    energy = sum(prod(weights[b] for b in it.combinations(a, k - 1)) for a in it.combinations(range(r), k))
    lhs = pow(energy, k - 1) * pow(comb(r, k - 1), k)
    rhs = pow(comb(r, k), k - 1) * pow(mass, k)
    check(lhs <= rhs and (lhs == rhs) == (len(set(vals)) == 1), 'T3')
    ds = [sum(pow(v, power) for b, v in weights.items() if i in b) for i in range(r)]
    check(sum(ds) == (k - 1) * mass, 'T3')
    residual = r * sum(x * x for x in ds) - sum(ds) * sum(ds)
    check(residual == sum((x - y) * (x - y) for x, y in it.combinations(ds, 2)), 'T3')


MUTATIONS = (
    ('power = k - 1', 'power = k'),
    ('pow(energy, k - 1)', 'pow(energy, k)'),
    ('pow(comb(r, k - 1), k)', 'pow(comb(r, k - 1), k - 1)'),
    ('pow(comb(r, k), k - 1)', 'pow(comb(r, k), k)'),
    ('pow(mass, k)', 'pow(mass, k + 1)'),
    ('r * sum(x * x for x in ds)', '(r + 1) * sum(x * x for x in ds)'),
    ('pow(fv(f, x), 2)', 'pow(fv(f, x), 3)'),
    ('x[3 - sum(f)] == 0', 'x[3 - sum(f)] >= 0'),
)

def worker(path, mode, args):
    return run([sys.executable, '-B', '-S'] + mode + [str(path)] + args, capture_output=True, timeout=140)


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
    sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))
    args = sys.argv[1:]
    if args == ['clean']:
        verify_simplex()
        print('SNELLMAN_38604_OK')
        return
    if args == ['mut']:
        verify_simplex()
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
                expect = ('MATH_FAIL:T3' + chr(10)).encode('ascii')
                check((got.returncode, got.stdout, got.stderr) == (73, expect, b''), 'KILL' + str(pos))
    sys.stdout.write(clean[0].stdout.decode('ascii'))
    print('PHYSICAL', len(MUTATIONS), 'EACH_MODE', 'STDOUT_IDENTICAL')


if __name__ == '__main__':
    main()
