"""Exhaustive exact bitmask verification of H(2,10)=59, H(3,10)=61 < 62 <= Y(3,10)."""
import itertools
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path


def need(cond, name):
    if not cond:
        raise ValueError(name)


def rules(k, lim, span):
    result = []

    def walk(left, tip, mask, used, rev, avail):
        if left == 0:
            result.append(mask)
            return
        cap = lim - span[left]
        if cap <= tip:
            return
        cand = avail & ((1 << (cap + 1)) - 1)
        while cand:
            bit = cand & -cand
            cand ^= bit
            y = bit.bit_length() - 1
            g = rev << (y - tip)
            nd = used | g
            rest = avail & -(bit << 1) & ~(nd << y)
            walk(left - 1, y, mask | bit, nd, g | 1, rest)

    walk(k - 1, 0, 1, 0, 1, (1 << (lim + 1)) - 2)
    return sorted(result)


def marks(x):
    return tuple(i + 1 for i in range(x.bit_length()) if (1 << i) & x)


def direct(points):
    ds = [b - a for a, b in itertools.combinations(points, 2)]
    return len(ds) == len(set(ds))


def shifts(roots, size):
    return sorted(a << i for a in roots for i in range(size + 1 - a.bit_length()))


def families(pool):
    pairs = []
    triples = []
    for j, b in enumerate(pool):
        for i in range(j):
            a = pool[i]
            if a & b:
                continue
            pairs.append((a, b))
            for c in pool[j + 1:]:
                if not (a | b) & c:
                    triples.append((a, b, c))
    return pairs, triples


def core(triples, size):
    h = (1 << size) - 1
    for a, b, c in triples:
        h &= a | b | c
    return h


def probes():
    for k, lim in [(2, 4), (3, 8), (4, 11), (5, 15)]:
        goal = []
        for t in itertools.combinations(range(1, lim + 1), k - 1):
            if direct((0,) + t):
                goal.append(1 + sum(1 << x for x in t))
        need(rules(k, lim, [0, 0, 1, 3, 6]) == sorted(goal), 'rules')
    need(marks(22) == (2, 3, 5), 'marks')
    need(direct((0, 1, 4)) and not direct((0, 1, 2)), 'differences')
    need(shifts([5, 9], 5) == [5, 9, 10, 18, 20], 'shifts')
    p, t = families([1, 2, 4, 6, 8])
    ps = list(itertools.combinations([1, 2, 4, 6, 8], 2))
    ts = list(itertools.combinations([1, 2, 4, 6, 8], 3))
    need(sorted(p) == [pair for pair in ps if sum(pair) == (pair[0] | pair[1])], 'pairs')
    need(sorted(t) == [row for row in ts if sum(row) == (row[0] | row[1] | row[2])], 'triples')
    need(core([(1, 2, 4), (1, 4, 8)], 4) == 5, 'common-core')


def census():
    span = [0, 0]
    for k, bound in enumerate((1, 3, 6, 11, 17, 25, 34, 44), 2):
        data = rules(k, bound, span)
        need(data and min(x.bit_length() - 1 for x in data) == bound, 'lower-span')
        span.append(bound)
    roots = rules(10, 61, span)
    need(Counter(x.bit_length() - 1 for x in roots) == {55: 2, 58: 2, 59: 4, 60: 28, 61: 62}, 'roots')
    pool = shifts(roots, 62)
    need(len(pool) == len(set(pool)) == 152, 'translated')
    need(all(len(marks(a)) == 10 and direct(marks(a)) for a in pool), 'all-rulers')
    p, t = families(pool)
    need(Counter(b.bit_length() for a, b in p) == {59: 1, 60: 6, 61: 40, 62: 312}, 'pair-census')
    need(Counter(c.bit_length() for a, b, c in t) == {61: 2, 62: 8}, 'triple-census')
    need(marks(core(t, 62)) == (2, 3, 60, 61), 'punctures')
    print('ROOTS 98 TRANSLATIONS 152 PAIRS 359 TRIPLES 10 H2 59 H3 61 CORE 2 3 60 61')
    for row in sorted(t):
        print('TRIPLE', *(format(x, 'x') for x in row))


def versions():
    return [
        ('result.append(mask)', 'result.append(mask >> 1)'),
        ('lim - span[left]', 'lim - span[left] - 1'),
        ('cap + 1', 'cap'),
        ('rev << (y - tip)', 'rev << y'),
        ('nd = used | g', 'nd = g'),
        ('~(nd << y)', '~(used << y)'),
        ('nd, g | 1, rest', 'nd, g, rest'),
        ('(lim + 1)) - 2', '(lim + 1)) - 4'),
        ('i + 1 for i in range(x.bit_length())', 'i for i in range(x.bit_length())'),
        ('b - a for a, b', 'b + a for a, b'),
        ('size + 1 - a.bit_length()', 'size - a.bit_length()'),
        ('if a & b:', 'if not a & b:'),
        ('pool[j + 1:]', 'pool[j + 2:]'),
        ('not (a | b) & c', 'not a & c'),
        ('h &= a | b | c', 'h &= a | b'),
    ]


def mutations():
    raw = Path(__file__).read_bytes()
    need(raw.isascii() and chr(13).encode() not in raw and raw.endswith(bytes([10])), 'ascii-lf')
    body = raw.decode('ascii')
    need(max(map(len, body.splitlines())) <= 115, 'line-width')
    for bad in (chr(47), chr(92), chr(42) * 2, '.bit' + '_count(', 'as' + 'sert '):
        need(bad not in body, 'forbidden-token')
    head, sep, tail = body.partition('def versions():')
    edits = versions()
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(edits):
            need(head.count(old) == 1, 'mutation-anchor-' + str(i))
            path = Path(tmp).joinpath('mut' + str(i) + '.py')
            path.write_bytes((head.replace(old, new, 1) + sep + tail).encode('ascii'))
            mode = ['-O'] if sys.flags.optimize else []
            run = subprocess.run(
                [sys.executable, '-B', '-S'] + mode + [str(path), 'probe'],
                capture_output=True,
                timeout=15,
            )
            need(run.returncode == 3 and run.stderr.startswith(b'CHECK '), 'survivor-' + str(i))
            print('KILLED', i + 1, run.stderr.decode('ascii').strip().split()[-1])


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    try:
        probes()
        if sys.argv[1:] != ['probe']:
            census()
            mutations()
            print('DIR186_GOLOMB_3_10_VERIFIED')
    except ValueError as error:
        print('CHECK', error, file=sys.stderr)
        return 3
    return 0


if __name__ == '__main__':
    sys.exit(main())
