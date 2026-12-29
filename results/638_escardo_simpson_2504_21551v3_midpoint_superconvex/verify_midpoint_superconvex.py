import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from itertools import product

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
HALF = F(1, 2)
DAG = None


class Rejected(Exception):
    pass


def need(test):
    if not test:
        raise Rejected()


def mix(weights, points):
    need(len(weights) == len(points))
    need(all(x >= 0 for x in weights))
    need(sum(weights) == 1)
    active = [(a, v) for a, v in zip(weights, points) if a > 0]
    if any(v is DAG for a, v in active):
        return DAG
    return tuple(sum(a * v[k] for a, v in active) for k in range(2))


def midpoint(x, y):
    return mix((HALF, HALF), (x, y))


def columns(a, rows):
    return tuple(sum(w * row[k] for w, row in zip(a, rows)) for k in range(len(rows[0])))


def tail(q, n):
    return q ** n


def mass(q, n):
    return (1 - q) * tail(q, n)


def amplitude(t, n, k):
    return t ** n if k == n else F(0)


def kind(start, growth, uniform):
    # The sequence of nonzero diagonal heights is start * growth**n.
    if start == 0:
        return 'zero'
    if growth > 1:
        return 'sink'
    if uniform and growth == 1:
        return 'sink'
    return 'regular'


def flat_descriptor(q, t):
    return 1 - q, q * t


def row_probability(q, h, j):
    # P(N = j mod h), N has law (1-q) q**n on nonnegative integers.
    den = 1 - q ** h
    return F((1 - q) * q ** j, den)


def residue(q, t, h, j):
    # Row is indexed by n=j+h*i. Return its normalized diagonal heights.
    row_q = q ** h
    row_t = t ** h
    head = (1 - row_q) * t ** j
    ratio = row_q * row_t
    return head, ratio


def block(q, t, h, l):
    # Outer row l has support hl..hl+h-1 and a finite conditional law.
    first = h * l
    outer = (1 - q ** h) * q ** first
    probs = tuple(row_probability(q, h, j) for j in range(h))
    vals = tuple(t ** (first + j) for j in range(h))
    heights = tuple(p * v for p, v in zip(probs, vals))
    return outer, probs, heights


def finite_tests():
    z, o, v = (F(0), F(0)), (F(1), F(1)), (F(2), F(3))
    points = [z, o, v, DAG]
    need(z != o and midpoint(z, DAG) is DAG and midpoint(o, DAG) is DAG)
    need(midpoint(z, v) == (F(1), F(3, 2)))
    for x, y, w, u in product(points, repeat=4):
        need(midpoint(x, x) == x)
        need(midpoint(x, y) == midpoint(y, x))
        need(midpoint(midpoint(x, y), midpoint(w, u)) == midpoint(midpoint(x, w), midpoint(y, u)))
    for x in points:
        need(mix((1,), (x,)) == x)
        need(mix((0, 1), (DAG, x)) == x)
    for weights, values in [((F(-1), 2), (z, o)), ((1, 1), (z, z)), ((1,), (o, z))]:
        try:
            mix(weights, values)
        except Rejected:
            continue
        raise Rejected()
    probes = [(F(k, 3), 1 - F(k, 3)) for k in range(4)]
    for a, b, c in product(probes, repeat=3):
        d = columns(a, [b, c])
        need(sum(d) == 1 and d[0] == a[0] * b[0] + a[1] * c[0])
        for p in product(points, repeat=2):
            need(mix(d, p) == mix(a, (mix(b, p), mix(c, p))))


def infinite_tests():
    need(tail(HALF, 0) == 1 and tail(HALF, 3) == F(1, 8))
    need(mass(HALF, 0) == HALF and mass(HALF, 2) == F(1, 8))
    need(amplitude(2, 3, 3) == 8 and amplitude(2, 3, 2) == 0)
    need(flat_descriptor(F(1, 3), 6) == (F(2, 3), 2))
    need(residue(HALF, 3, 2, 1) == (F(9, 4), F(9, 4)))
    need(row_probability(HALF, 2, 1) == F(1, 3))
    need(block(HALF, 3, 2, 1) == (F(3, 16), (F(2, 3), F(1, 3)), (6, 9)))
    cases = [(0, 2, False, 'zero'), (1, 2, False, 'sink'), (1, 1, False, 'regular'),
             (1, 1, True, 'sink'), (1, HALF, True, 'regular')]
    for a, r, u, ref in cases:
        need(kind(a, r, u) == ref)
    for q, t in product((F(1, 3), HALF, F(2, 3)), (F(1), F(3, 2), F(2), F(3), F(4))):
        a, r = flat_descriptor(q, t)
        # Exact infinite-family descriptors, not a finite truncation as a convergence test.
        for h in (2, 3, 4):
            weights = tuple(row_probability(q, h, j) for j in range(h))
            need(sum(weights) == 1)
            for u in (False, True):
                direct = kind(a, r, u)
                states = []
                for j, w in enumerate(weights):
                    start, ratio = residue(q, t, h, j)
                    need(w * start == a * r ** j and ratio == r ** h)
                    states.append(kind(start, ratio, u))
                merged = 'sink' if 'sink' in states else 'regular'
                need(merged == direct)
                # Contiguous blocks are individually ordinary; outer norm-tail
                # heights form the geometric sequence maximum_j(a*r**j)*(r**h)**l.
                peak = max(a * r ** j for j in range(h))
                need(kind(peak, r ** h, u) == direct)
            for l in (0, 1, 5):
                w, law, row = block(q, t, h, l)
                need(sum(law) == 1 and w == mass(q ** h, l))
                for j, (p, v) in enumerate(zip(law, row)):
                    n = h * l + j
                    need(w * p == mass(q, n))
                    need(w * v == mass(q, n) * amplitude(t, n, n))
            # Repeated-column geometric splitting into infinitely many scalar pieces.
            for j in range(h):
                total = mass(q, j)
                for cut in (0, 2, 4):
                    pieces = sum(total * mass(HALF, k) for k in range(cut))
                    remainder = total * tail(HALF, cut)
                    need(pieces + remainder == total)
    # The manuscript's 1-based spike family translates to 2*(2**n)e_n at n>=0.
    head, ratio = flat_descriptor(HALF, 2)
    need(2 * head == 1 and ratio == 1)
    need(kind(2 * head, ratio, False) == 'regular' and kind(2 * head, ratio, True) == 'sink')


def run_suite():
    finite_tests()
    infinite_tests()


MUTATIONS = (
    ("HALF = F(1, 2)", "HALF = F(1, 3)"),
    ("len(weights) == len(points)", "len(weights) <= len(points)"),
    ("all(x >= 0", "all(x >= -1"),
    ("sum(weights) == 1", "sum(weights) >= 1"),
    ("if a > 0]", "if a >= 0]"),
    ("        return DAG", "        return (F(0), F(0))"),
    ("a * v[k] for a", "a + v[k] for a"),
    ("for k in range(2))", "for k in range(1))"),
    ("w * row[k] for w", "w * row[0] for w"),
    ("return q ** n", "return q ** (n + 1)"),
    ("(1 - q) * tail", "(1 + q) * tail"),
    ("return t ** n if", "return t ** (n + 1) if"),
    ("if k == n else", "if k != n else"),
    ("else F(0)", "else F(1)"),
    ("if start == 0:", "if start < 0:"),
    ("if growth > 1:", "if growth >= 1:"),
    ("if uniform and growth == 1:", "if uniform and growth < 1:"),
    ("return 1 - q, q * t", "return q, q * t"),
    ("return 1 - q, q * t", "return 1 - q, q + t"),
    ("den = 1 - q ** h", "den = 1 + q ** h"),
    ("* q ** j, den", "* q ** (j + 1), den"),
    ("row_q = q ** h", "row_q = q ** (h + 1)"),
    ("row_t = t ** h", "row_t = t ** (h - 1)"),
    ("head = (1 - row_q)", "head = (1 + row_q)"),
    ("* t ** j", "* t ** (j + 1)"),
    ("ratio = row_q * row_t", "ratio = row_q + row_t"),
    ("first = h * l", "first = h + l"),
    ("outer = (1 - q ** h)", "outer = (1 - q)"),
    ("* q ** first", "* q ** (first + 1)"),
    ("row_probability(q, h, j) for j", "row_probability(q, h, 0) for j"),
    ("(first + j) for j", "(first + 2 * j) for j"),
    ("tuple(p * v for p", "tuple(p + v for p"),
    ("'sink' if 'sink' in states", "'sink' if 'zero' in states"),
    ("remainder = total * tail", "remainder = total + tail"),
)


def mutate():
    with open(__file__, 'rb') as f:
        source = f.read()
    head, tail_part = source.split(b'\nMUTATIONS = ', 1)
    seen = set()
    with tempfile.TemporaryDirectory() as folder:
        for i, (old, new) in enumerate(MUTATIONS):
            old, new = old.encode(), new.encode()
            need(old in head)
            changed = head.replace(old, new, 1) + b'\nMUTATIONS = ' + tail_part
            need(changed not in seen)
            seen.add(changed)
            need(sum(a != b for a, b in zip(source.splitlines(), changed.splitlines())) == 1)
            compile(changed, 'mutation', 'exec')
            path = os.path.join(folder, 'mutant_%02d.py' % i)
            with open(path, 'wb') as f:
                f.write(changed)
            for opt in ([], ['-O']):
                cmd = [sys.executable, '-B', '-S'] + opt + [path, '--probe']
                out = subprocess.run(cmd, capture_output=True, timeout=30)
                if (out.returncode, out.stdout, out.stderr) != (81, b'REJECT\n', b''):
                    raise ValueError('uncontrolled or surviving mutant %d: %r' % (i, out))
    print('Controlled physical one-line mutations rejected in both modes:', len(seen))


if __name__ == '__main__':
    if sys.argv[1:] == ['--mutate']:
        mutate()
    else:
        try:
            run_suite()
        except Rejected:
            print('REJECT')
            sys.exit(81)
        print('Finite midpoint and barycentric checks: PASS')
        print('Exact geometric diagonal, row, column, tail and subdivision certificates: PASS')
