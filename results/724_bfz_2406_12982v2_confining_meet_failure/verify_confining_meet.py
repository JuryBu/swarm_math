import itertools
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding='utf-8', newline='\n')
sys.stderr.reconfigure(encoding='utf-8', newline='\n')

E = (0, 1)
A = (0, -1)
B = (1, -1)


def need(b, label):
    if not b:
        raise ValueError(label)


def mul(f, g):
    return f[0] + f[1] * g[0], f[1] * g[1]  # MUT01


def inverse(f):
    return -f[0] * f[1], f[1]  # MUT02


def length(f):
    b, q = f
    if q == 1:  # MUT03
        return 2 * abs(b)  # MUT04
    return abs(2 * b - 1)  # MUT05


def sign(x, y):
    # Sign of x+y*sqrt(2). The two mixed-sign cases cannot tie.
    if x == 0:  # MUT06
        return (y > 0) - (y < 0)  # MUT07
    if y == 0:  # MUT08
        return (x > 0) - (x < 0)
    if x * y > 0:  # MUT09
        return (x > 0) - (x < 0)
    if x * x > 2 * y * y:  # MUT10
        return (x > 0) - (x < 0)
    return (y > 0) - (y < 0)  # MUT11


def ok(kind, x, y, j, w, cursor=0):
    # Single inner lamp; a whole negative outer site also forbids the cursor.
    if sign(x, y) >= 0:  # MUT12
        return True
    if cursor:  # MUT13
        return False
    if w == E:
        return True
    if sign(x + j, y) < 0:  # MUT14
        return False
    if kind == 'A':
        return w == A  # MUT15
    if kind == 'B':
        return w == B  # MUT16
    # Compare word length to 2^floor((height+j)/kind) without floors of irrationals.
    exp = (length(w) - 1).bit_length()  # MUT17
    return sign(x + j - kind * exp, y) >= 0  # MUT18


def ball_check():
    table = {E: 0}
    frontier = {E}
    for i in range(1, 25):
        nbrs = {mul(g, s) for g in frontier for s in (A, B)} - table.keys()
        need(len(nbrs) == 2, 'dihedral sphere')
        table.update((g, i) for g in nbrs)
        frontier = nbrs
    for g, i in table.items():
        need(length(g) == i and mul(g, inverse(g)) == E and mul(inverse(g), g) == E, 'length/inverse')
        for h in table:
            # Check composition by evaluation, not by a second copy of the pair formula.
            z = -7
            lhs = mul(g, h)
            need(lhs[1] * z + lhs[0] == g[1] * (h[1] * z + h[0]) + g[0], 'composition')
    return table


def dense_check(table):
    # 1414213/1000000 and 1414214/1000000 straddle sqrt(2). Independent bounded-range oracle.
    count = 0
    for x, y in itertools.product(range(-13, 14), repeat=2):
        for e in range(-35, 30):
            lo = (x + e) * 1000000 + y * 1414213
            hi = (x + e) * 1000000 + y * 1414214
            need((lo > 0) == (hi > 0) and (lo < 0) == (hi < 0), 'rational bracket')
            need(sign(x + e, y) == (lo > 0) - (lo < 0), 'irrational sign')
    for x, y, j in itertools.product(range(-5, 3), range(-3, 4), range(9)):
        h = x * 1000000 + 1414213 * y
        for g, ell in table.items():
            for kind in ('A', 'B', 1, 3):
                if kind == 'A':
                    local = g in (E, A)
                elif kind == 'B':
                    local = g in (E, B)
                else:
                    local = ell <= 2 ** (max(0, h + j * 1000000) // (kind * 1000000))
                oracle = h >= 0 or g == E or (h + j * 1000000 >= 0 and local)
                need(oracle == ok(kind, x, y, j, g), 'dense membership')
                need(ok(kind, x, y, j, g, 1) == (h >= 0), 'cursor')
                if oracle:
                    for dx, dy in ((1, 0), (-1, 1), (3, -2)):
                        need(ok(kind, x + dx, y + dy, j, g), 'positive shift')
                count += 1
    return count


def product_check(table):
    count = 0
    for x, j, k in itertools.product(range(-5, 1), range(9), (1, 2, 3, 'A', 'B')):
        allowed = [g for g in table if ok(k, x, 0, j, g)]
        delta = 0 if isinstance(k, str) else k
        for g, f in itertools.product(allowed, repeat=2):
            need(ok(k, x + delta, 0, j, mul(g, f)), 'product absorption')
            count += 1
    return count


def witness(s, d, u):
    k = d + 1  # MUT19
    t = s + u + 1  # MUT20
    last = s + d * t + u  # MUT21
    j = last + 1  # MUT22
    x = -j  # MUT23
    need(ok('A', x, 0, j, A) and ok('B', x, 0, j, B), 'start')
    x += s  # MUT24
    first = A
    second = B
    for r in range(t):
        # Two alternating words, starting at different ends. At length >=2 both lengths are even.
        if r == 0:  # MUT25
            first, second = mul(first, second), mul(second, first)  # MUT26
        else:
            first, second = mul(first, first), mul(second, second)  # MUT27
        x += d  # MUT28
        need(length(first) == 1 << (r + 1) and length(second) == length(first), 'binary tree')
        need(x == -j + s + (r + 1) * d, 'round translation')
    x += u  # MUT29
    need(k == d + 1 and x == -1 and x + j == last, 'terminal site')
    need(j > last and k * t > last and last == s + d * t + u, 'strict margin')
    need(not ok(k, x, 0, j, first), 'separating word')


def run():
    table = ball_check()
    c = dense_check(table)
    p = product_check(table)
    for s, d, u in itertools.product(range(7), range(6), range(9)):
        witness(s, d, u)
    return c, p


CHANGES = [
    ('f[0] +', 'f[0] -'), ('-f[0]', 'f[0]'), ('== 1', '!= 1'), ('2 * abs', '3 * abs'),
    ('b - 1', 'b + 1'), ('x == 0', 'x != 0'), ('(y > 0) - (y < 0)', '(y < 0) - (y > 0)'),
    ('y == 0', 'y != 0'), ('x * y > 0', 'x * y < 0'), ('2 * y * y', '3 * y * y'),
    ('(y > 0) - (y < 0)', '(y < 0) - (y > 0)'), ('>= 0', '> 0'), ('if cursor:', 'if not cursor:'),
    ('< 0', '<= 0'), ('== A', '== B'), ('== B', '== A'), ('length(w) - 1', 'length(w)'),
    ('- kind * exp', '+ kind * exp'), ('d + 1', 'd + 2'), ('s + u + 1', 's + u'),
    ('s + d * t + u', 's + t + u'), ('last + 1', 'last'), ('-j', '1 - j'), ('x += s', 'x -= s'),
    ('r == 0', 'r != 0'), ('mul(first, second)', 'mul(first, first)'),
    ('mul(second, second)', 'mul(second, first)'), ('x += d', 'x -= d'), ('x += u', 'x -= u'),
]


def mutate():
    src = pathlib.Path(__file__).read_text(encoding='ascii').splitlines()
    with tempfile.TemporaryDirectory() as folder:
        target = pathlib.Path(folder, 'probe.py')
        for i, (old, new) in enumerate(CHANGES, 1):
            marker = '# MUT%02d' % i
            idx, = [k for k, v in enumerate(src) if v.endswith(marker)]
            trial = src[:]
            need(trial[idx].count(old) == 1, 'mutant anchor')
            trial[idx] = trial[idx].replace(old, new, 1)
            with target.open('w', encoding='ascii', newline='\n') as handle:
                handle.write('\n'.join(trial) + '\n')
            opts = ['-B', '-S'] + (['-O'] if sys.flags.optimize else [])
            ret = subprocess.run([sys.executable] + opts + [str(target)], capture_output=True)
            rejected = ret.returncode == 3 and ret.stdout.startswith(b'MATH-FAIL ') and not ret.stderr
            need(rejected, 'survivor %d' % i)
    print('Physical algebraic/height/witness mutants killed: %d/%d' % (len(CHANGES), len(CHANGES)))


if __name__ == '__main__':
    if sys.argv[1:] == ['--mutate']:
        mutate()
    else:
        try:
            C, P = run()
            print('PASS dihedral spheres 0..24; membership %d; product pairs %d; diagonal witnesses 378' % (C, P))
        except ValueError as error:
            print('MATH-FAIL', error)
            sys.exit(3)
