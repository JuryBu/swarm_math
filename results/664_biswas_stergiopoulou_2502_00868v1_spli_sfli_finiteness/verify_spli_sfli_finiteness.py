"""Exact finite witnesses. Running with --mutate also executes isolated, physically changed sources."""
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class WitnessError(Exception):
    pass


def need(condition, tag):
    if not condition:
        raise WitnessError(tag)


def dot(a, b):
    return bin(a & b).count("1") % 2


def linear(cols, v):
    y = 0
    for i, c in enumerate(cols):
        if v & (1 << i):
            y ^= c
    return y


def rank(cols):
    piv = {}
    for c in cols:
        while c:
            j = c.bit_length() - 1
            if j not in piv:
                piv[j] = c
                break
            c ^= piv[j]
    return len(piv)


def radical(a, b):
    c = ((a & 1) * b) ^ ((b & 1) * (a & 6))
    return c


def rdual(a, f):
    return sum(dot(f, radical(a, 1 << j)) << j for j in range(3))


def cover(v):
    a, b = v & 7, v >> 3
    return rdual(a, 2) ^ rdual(b, 4)


def multi(a, v, n):
    return sum(radical(a, (v >> (3 * j)) & 7) << (3 * j) for j in range(n))


def syzygies():
    for a in range(8):
        need(radical(a, 1) == a and radical(1, a) == a, 'radical')
        for b in range(8):
            expected = (a & 1) * (b & 1)
            for j in (1, 2):
                expected ^= (((a >> j) & b & 1) ^ ((b >> j) & a & 1)) << j
            need(radical(a, b) == expected, 'radical')
            for f in range(8):
                need(dot(rdual(a, f), b) == dot(f, radical(a, b)), 'dual')
    ker = {v for v in range(64) if cover(v) == 0}
    basis = [4, 16, 34]
    need(ker == {linear(basis, v) for v in range(8)} and len(ker) == 8, 'cover')
    need({cover(v) for v in range(64)} == set(range(8)), 'cover')
    for v in ker:
        need(multi(2, v, 2) == multi(4, v, 2) == 0, 'cover')
    old = [cover(1 << j) for j in range(6)]
    gens = basis
    target_width = 2
    betti = [2]
    for i in range(1, 9):
        cols = [multi(1 << a, g, target_width) for g in gens for a in range(3)]
        expected_rank = 3 << (i - 1)
        need(rank(cols) == expected_rank, 'resolution')
        need(rank(old) + rank(cols) == len(old), 'resolution')
        need(all(not linear(old, g) for g in gens), 'resolution')
        radical_mask = sum(6 << (3 * j) for j in range(target_width))
        need(all(g & radical_mask == g for g in gens), 'tor')
        betti.append(len(gens))
        target_width = len(gens)
        gens = [bit << (3 * j) for j in range(target_width) for bit in (2, 4)]
        old = cols
    need(betti == [2, 3, 6, 12, 24, 48, 96, 192, 384], 'resolution')
    return betti


def cyclic(a, b, n):
    out = 0
    for i in range(n):
        for j in range(n):
            if a & (1 << i) and b & (1 << j):
                out ^= 1 << ((i + j) % n)
    return out


def product(a, b):
    return radical(a & 7, b & 7) | ((a & b) & 8)


def presented_window():
    # S=F2[C2]. Free S[x]-relations r_i=x e_i-e_(i-1), e_(-1)=0.
    # Evaluation sends x^a e_i to u_(i-a) or zero, retaining both group coefficients.
    for n in range(1, 8):
        for h in (1, 2, 3):
            def coord(i, a, group):
                return 1 << ((i * (h + 1) + a) * 2 + group)

            def image(i, a, group):
                return 1 << ((i - a) * 2 + group) if i >= a else 0

            domain = [(i, a, group) for i in range(n) for a in range(h + 1) for group in (0, 1)]
            evaluation = [image(*v) for v in domain]
            rel = []
            for i, a, group in domain:
                if a < h:
                    r = coord(i, a + 1, group)
                    if i:
                        r ^= coord(i - 1, a, group)
                    rel.append(r)
            need(rank(rel) == 2 * n * h and rank(evaluation) == 2 * n, 'presentation')
            need(all(linear(evaluation, r) == 0 for r in rel), 'presentation')
            need(rank(rel) + rank(evaluation) == len(domain), 'presentation')
        # Special fibre: r_(i+1) maps to e_i; ker is the first free S coordinate.
        reduced = [0, 0] + [1 << j for j in range(2 * n)]
        need(rank(reduced) == 2 * n and rank(reduced) + 2 == len(reduced), 'special-fibre')
        need(linear(reduced, 3) == 0 and linear(reduced, 12) == 3, 'special-fibre')


def other_cases():
    for a in range(16):
        for b in range(16):
            c = product(a, b)
            need((c & 7) == radical(a & 7, b & 7) and (c >> 3) == ((a >> 3) * (b >> 3)), 'product')
            need((product(1, a) == product(1, b)) == ((a & 7) == (b & 7)), 'localize')
    # A square-zero ideal. The displayed maps multiply by 1+g on the regular module in characteristic two.
    cols = [cyclic(3, 1 << j, 2) for j in range(2)]
    aug = [1, 1]
    need(cols == [3, 3] and rank(cols) == 1, 'cyclic')
    need({v for v in range(4) if not linear(aug, v)} == {0, cols[0]}, 'augmentation')
    need(all(linear(cols, c) == 0 for c in cols), 'periodic')
    for n in (2, 3, 4, 5):
        coeff = [1 << ((-i) % n) for i in range(n)]
        orbit = (1 << n) - 1
        for a in range(1 << n):
            for b in range(1 << n):
                p = cyclic(a, b, n)
                need((p & 1) == dot(linear(coeff, a), b), 'frobenius')
                # Coinduced left action on a functional f: (a f)(b) = f(ba).
                dual_cols = [cyclic(1 << j, a, n) for j in range(n)]
                left = sum(dot(linear(coeff, b), c) << j for j, c in enumerate(dual_cols))
                need(left == linear(coeff, p), 'coinduction')
            fixed = cyclic(2, a, n) == a
            need(fixed == (a in (0, orbit)), 'orbit')
        need(rank(coeff) == n, 'frobenius')
    # Finite Laurent windows over F2 with *untruncated* target, not a cyclic wraparound.
    for n in range(1, 11):
        diff = [(1 << j) ^ (1 << (j + 1)) for j in range(n)]
        need(rank(diff) == n and all(dot(c, (1 << (n + 1)) - 1) == 0 for c in diff), 'line')
        need(rank(diff + [1]) == n + 1, 'line')
        # Polynomial mult. by x: degree < n to degree < n+1. The dual map lowers degree.
        reg = [1 << (j + 1) for j in range(n)]
        lower = [0] + [1 << j for j in range(n)]
        for f in range(1 << (n + 1)):
            need(all(dot(f, reg[j]) == ((linear(lower, f) >> j) & 1) for j in range(n)), 'transpose')
        need(rank(reg) == n and rank(lower) == n, 'regular')
        need({f for f in range(1 << (n + 1)) if not linear(lower, f)} == {0, 1}, 'annihilator')
    # Model a reduced resolution ending in a surjection between vector spaces.
    c1toc0 = [1, 2, 3, 0]
    c2toc1 = [7]
    ker = {v for v in range(16) if linear(c1toc0, v) == 0}
    image = {0, c2toc1[0]}
    need(rank(c1toc0) == 2 and ker == {0, 7, 8, 15}, 'split')
    need(image < ker and len(ker) == 2 * len(image), 'peel')
    # Finite group norm in the coefficient ring itself, not merely over the residue field.
    for x in range(8):
        v = x | (x << 3)
        need(((v >> 3) | ((v & 7) << 3)) == v and (v == 0) == (x == 0), 'norm')


MUTATIONS = [
    ('((b & 1) * (a & 6))', '((b & 1) * (a & 2))', 'radical'),
    ('dot(f, radical(a, 1 << j))', 'dot(f, radical(a, 1 << ((j + 1) % 3)))', 'dual'),
    ('rdual(a, 2) ^ rdual(b, 4)', 'rdual(a, 2) ^ rdual(b, 2)', 'cover'),
    ('basis = [4, 16, 34]', 'basis = [4, 16, 33]', 'cover'),
    ('for bit in (2, 4)', 'for bit in (2, 2)', 'resolution'),
    ('for a in range(3)]', 'for a in (1, 1, 2)]', 'resolution'),
    ('sum(6 << (3 * j)', 'sum(2 << (3 * j)', 'tor'),
    ('((i + j) % n)', '((i * j) % n)', 'cyclic'),
    ('((a & b) & 8)', '((a ^ b) & 8)', 'product'),
    ('(product(1, a) == product(1, b))', '(product(8, a) == product(8, b))', 'localize'),
    ('aug = [1, 1]', 'aug = [1, 0]', 'augmentation'),
    ('1 << ((-i) % n)', '1 << (i % n)', 'coinduction'),
    ('orbit = (1 << n) - 1', 'orbit = (1 << n) - 2', 'orbit'),
    ('(1 << (j + 1)) for j in range(n)]', '(1 << j) for j in range(n)]', 'line'),
    ('reg = [1 << (j + 1)', 'reg = [1 << j', 'transpose'),
    ('lower = [0] + [1 << j', 'lower = [1] + [1 << j', 'transpose'),
    ('c1toc0 = [1, 2, 3, 0]', 'c1toc0 = [1, 1, 3, 0]', 'split'),
    ('c2toc1 = [7]', 'c2toc1 = [3]', 'peel'),
    ('v = x | (x << 3)', 'v = x | (x << 2)', 'norm'),
    ('r ^= coord(i - 1, a, group)', 'r ^= coord(i - 1, a, 1 - group)', 'presentation'),
    ('reduced = [0, 0] +', 'reduced = [1, 2] +', 'special-fibre'),
    ('dot(linear(coeff, b), c)', 'dot(b, c)', 'coinduction'),
]


def mode():
    return (int(sys.dont_write_bytecode), int(sys.flags.no_site), sys.flags.optimize)


def mutations():
    source = Path(__file__).read_bytes().decode('ascii')
    head, sep, tail = source.partition('\nMUTATIONS =')
    need(bool(sep), 'source-layout')
    b, s, o = mode()
    flags = (['-B'] if b else []) + (['-S'] if s else []) + (['-O'] * o)
    with tempfile.TemporaryDirectory() as temp:
        for j, (before, after, tag) in enumerate(MUTATIONS):
            need(head.count(before) == 1, 'patch-locator-' + str(j))
            changed = head.replace(before, after) + sep + tail
            need(sum(a != z for a, z in zip(source.splitlines(), changed.splitlines())) == 1, 'patch-lines')
            path = Path(temp, 'mutant_' + str(j) + '.py')
            path.write_bytes(changed.encode('ascii'))
            child = subprocess.run([sys.executable] + flags + [str(path), '--child', ','.join(map(str, mode()))],
                                   stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=dict(os.environ))
            need(child.returncode == 42 and child.stdout == ('FAIL ' + tag + '\n').encode('ascii')
                 and not child.stderr, 'kill-' + str(j) + '-' + str(child.stdout))
    print('physical mathematical mutants killed:', len(MUTATIONS))


def main():
    if sys.argv[1:2] == ['--child']:
        need(sys.argv[2:] == [','.join(map(str, mode()))], 'child-flags')
    betti = syzygies()
    other_cases()
    presented_window()
    print('dual square-zero algebra resolution; Betti:', *betti)
    print('Frobenius and fixed vectors C2/C3/C4/C5; product localization; ten regular and Laurent windows: OK')
    print('cyclic periodic sequence; S[x] resolution windows 21; split-tail peeling: OK')
    if sys.argv[1:] == ['--mutate']:
        mutations()


if __name__ == '__main__':
    try:
        main()
    except WitnessError as exc:
        print('FAIL', str(exc))
        sys.exit(42)
