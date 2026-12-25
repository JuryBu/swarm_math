from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import sys


def check(flag, tag):
    if not flag:
        print('MATH_FAIL:' + tag)
        raise SystemExit(73)


def map_faces():
    # Two antipodally attached decagons and two transverse paths.
    rim = 10
    sep = 5
    stem = 2
    rot = {}
    for z in (0, rim):
        for i in range(rim):
            rot[z + i] = [z + (i - 1) % rim, z + (i + 1) % rim]
    for t, i in enumerate((0, sep)):
        chain = [i] + [2 * rim + t * (stem - 1) + j for j in range(stem - 1)] + [rim + i]
        rot[i].append(chain[1])
        rot[rim + i].insert(1, chain[-2])
        for j in range(1, stem):
            rot[chain[j]] = [chain[j - 1], chain[j + 1]]
    edges = {(u, v) for u in rot for v in rot[u]}
    fs = []
    rem = set(edges)
    while rem:
        x = min(rem)
        f = []
        while x in rem:
            f.append(x)
            rem.remove(x)
            v, u = x
            r = rot[u]
            x = (u, r[(r.index(v) + 1) % len(r)])
        check(x == f[0], 'T1')
        fs.append(f)
    check((len(rot), len(edges), sorted(map(len, fs))) == (22, 48, [10, 10, 14, 14]), 'T1')
    check(len(rot) - divmod(len(edges), 2)[0] + len(fs) == 2, 'T1')
    check(len(edges) == 4 * rim + 4 * stem, 'T1')
    ix = {x: i for i, face in enumerate(fs) for x in face}
    for f in fs:
        if len(f) == 14:
            seq = [ix[v, u] for u, v in f]
            ids = {i for i in seq if len(fs[i]) == 10}
            check(sorted(seq.count(i) for i in ids) == [5, 5], 'T1')
            for i, a in enumerate(seq):
                for j, b in enumerate(seq):
                    if a != b and a in ids and b in ids:
                        check((j - i - 1) % len(seq) >= 2, 'T1')
    check(all(len({u for u, v in f}) == len(f) for f in fs), 'T1')
    # Independent transfer accounting, in thousandths.
    target = 12120
    q12 = 10
    extra = (1010, 505, 202)
    cap = (2, 3, 4)
    sep2 = (6, 4, 2)
    check(all((v + q12) * s == target - 1000 * s for v, s in zip(extra, (6, 8, 10))), 'T1')
    check(q12 * 12 == target - 12000, 'T1')
    check(cap == tuple(divmod(s, 2)[0] - 1 for s in (6, 8, 10)), 'T1')
    check(sep2 == tuple(12 - s for s in (6, 8, 10)), 'T1')
    for lo, num, den, first in ((18, 505, 2, 0), (16, 1515, 7, 1)):
        check(all(extra[i] * cap[i] * den <= num * (cap[i] + sep2[i]) for i in range(first, 3)), 'T1')
        check((1000 - q12) * lo * den >= target * den + lo * num, 'T1')
    for d in (14, 16, 18):
        for i, s in enumerate((6, 8, 10)):
            if s + d >= 24:
                check((1000 - q12) * d - extra[i] * cap[i] >= target, 'T1')
    tmax = max(min(4 * j, 14 - 2 * j) for j in range(2, 8))
    check(tmax == 8 and (1000 - q12) * 14 >= target + extra[2] * tmax, 'T1')


MUTATIONS = (
    ('sep = 5', 'sep = 4'),
    ('stem = 2', 'stem = 3'),
    ('target = 12120', 'target = 12121'),
    ('q12 = 10', 'q12 = 11'),
    ('(1010, 505, 202)', '(1009, 505, 202)'),
    ('cap = (2, 3, 4)', 'cap = (2, 3, 5)'),
    ('sep2 = (6, 4, 2)', 'sep2 = (6, 3, 2)'),
    ('min(4 * j, 14 - 2 * j)', 'min(5 * j, 14 - 2 * j)'),
)

def worker(path, mode, args):
    return run([sys.executable, '-B', '-S'] + mode + [str(path)] + args, capture_output=True, timeout=140)


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
    sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))
    args = sys.argv[1:]
    if args == ['clean']:
        map_faces()
        print('FILKOVIC_39642_OK')
        return
    if args == ['mut']:
        map_faces()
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
                expect = ('MATH_FAIL:T1' + chr(10)).encode('ascii')
                check((got.returncode, got.stdout, got.stderr) == (73, expect, b''), 'KILL' + str(pos))
    sys.stdout.write(clean[0].stdout.decode('ascii'))
    print('PHYSICAL', len(MUTATIONS), 'EACH_MODE', 'STDOUT_IDENTICAL')


if __name__ == '__main__':
    main()
