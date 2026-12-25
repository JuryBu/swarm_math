import pathlib
import subprocess
import sys
import tempfile


class BadMath(Exception):
    pass


def test(name, good):
    if not good:
        raise BadMath(name)


def parity(x):
    return bin(x).count('1') & 1


def shift(u, q, step):
    step %= q
    return ((u >> step) | (u << (q - step))) & ((1 << q) - 1)  # W1


def hval(q, step, a, b, E, O):
    one = (1 << q) - 1
    w = E ^ O  # W2
    c, d = parity(w), parity(O)
    u = w ^ (c * one)  # W3
    v = O ^ (d * one)
    h, t = a ^ d, a ^ b ^ c  # W4
    au = shift(u, q, step)
    lu = au ^ ((1 ^ t) * shift(u, q, -step))  # W5
    return (h & (c ^ parity(u & au))) ^ (d & t) ^ parity(v & lu)  # W6


def transform(v, walsh):
    step = 1
    while step < len(v):
        for start in range(0, len(v), step * 2):
            for j in range(start, start + step):
                p, q = v[j], v[j + step]
                if walsh:
                    v[j], v[j + step] = p + q, p - q  # W7
                else:
                    v[j + step] = p ^ q  # W8
        step <<= 1
    return v


def cubics():
    test('W1', shift(1, 3, 1) == 4 and shift(1, 3, -1) == 2)
    for q, terms, amp in ((3, 24, 16), (5, 100, 64)):
        one = (1 << q) - 1
        values, syms = [], []
        for i in range(1 << (2 * q + 2)):
            a, b, E, O = i & 1, (i >> 1) & 1, (i >> 2) & one, i >> (q + 2)
            values.append(hval(q, 1, a, b, E, O))
            syms.append(hval(q, 1, b, a, shift(O, q, 1), shift(E, q, 1)))
        W = transform([1 - 2 * u for u in values], True)
        if q == 3:
            direct = [sum(1 - 2 * (u ^ parity(i & j)) for i, u in enumerate(values)) for j in range(len(W))]
            test('W7', W == direct)
        anf = [i for i, u in enumerate(transform(values[:], False)) if u]
        test('WALSH', {abs(x) for x in W} == {amp})
        test('CUBIC', len(anf) == terms and {bin(i).count('1') for i in anf} == {3})
        test('SYM', values == syms)
    for q, step, kern in ((3, 1, 1), (5, 1, 1), (9, 1, 1), (9, 3, 4)):
        k = sum(parity(u) == 0 and shift(u, q, step) == shift(u, q, -step) for u in range(1 << q))  # W9
        test('W9', k == kern)
    weights = []
    for subset in range(16):
        m = [7, 11, 13, 14]
        vals = [sum(((subset >> j) & 1) * ((i & v) == v) for j, v in enumerate(m)) & 1 for i in range(16)]
        weights.append(sum(vals))
    test('W10', set(weights).isdisjoint((6, 10)) and max(weights) <= 5)


def mutants():
    return [
        ('W1', 'u >> step', 'u << step', 'W1'), ('W2', 'E ^ O', 'E | O', 'WALSH'),
        ('W3', 'c * one', 'd * one', 'WALSH'), ('W4', 'a ^ b ^ c', 'a ^ b ^ d', 'CUBIC'),
        ('W5', '1 ^ t', '0 ^ t', 'CUBIC'), ('W6', 'd & t', 'd & c', 'WALSH'),
        ('W7', 'p - q', 'p + q', 'W7'), ('W8', 'p ^ q', 'p & q', 'CUBIC'),
        ('W9', 'parity(u) == 0', 'parity(u) == 1 or u == 0', 'W9'),
    ]

def main():
    sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
    sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == 'run':
        try:
            cubics()
        except BadMath as err:
            print('MATH:' + str(err))
            return 37
        print('BASE:DUPREEZ_37774')
        return 0
    source = pathlib.Path(__file__)
    raw = source.read_bytes()
    if any(b > 127 or b in (13, 47, 92) for b in raw) or max(map(len, raw.splitlines())) > 115:
        raise RuntimeError('bad source')
    data = raw.decode('ascii').splitlines(True)
    options = [['-B', '-S'], ['-B', '-S', '-O']]
    def child(p, flags):
        return subprocess.run([sys.executable] + flags + [str(p), 'run'], capture_output=True)
    for flags in options:
        out = child(source, flags)
        if (out.returncode, out.stdout, out.stderr) != (0, b'BASE:DUPREEZ_37774' + bytes([10]), b''):
            raise RuntimeError(('baseline', out.returncode, out.stdout, out.stderr))
    with tempfile.TemporaryDirectory() as tmp:
        for label, old, new, want in mutants():
            i, = [i for i, row in enumerate(data) if row.rstrip().endswith('  # ' + label)]
            if data[i].count(old) != 1:
                raise RuntimeError(label)
            copy = data[:]
            copy[i] = data[i].replace(old, new)
            p = pathlib.Path(tmp).joinpath(label + '.py')
            p.write_bytes(''.join(copy).encode('ascii'))
            for flags in options:
                out = child(p, flags)
                expect = ('MATH:' + want + chr(10)).encode('ascii')
                if (out.returncode, out.stdout, out.stderr) != (37, expect, b''):
                    raise RuntimeError((label, flags, out.returncode, out.stdout, out.stderr))
    print('PASS: du Preez 37774 symmetric cubic bent n>=2 and kernel dim')
    print('PHYSICAL:' + str(len(mutants())) + ' mutants; both modes; exact exit and bytes')
    return 0


if __name__ == '__main__':
    sys.exit(main())
