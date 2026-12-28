"""Independent finite model and signed-equation cross-check. No input files required."""
import ast
import itertools
import pathlib
import subprocess
import sys
import tempfile
from functools import lru_cache

for channel in (sys.stdout, sys.stderr):
    channel.reconfigure(encoding="utf-8", newline="\n")

FAIL = 73
EXPECTED = ((2, 2, 2, 2), (16, 13, 13, 12), (512, 216, 171, 140), (65536, 7505, 3994, 2824))


class MathMismatch(Exception):
    pass


def same(a, b, where):
    if a != b:
        raise MathMismatch((where, a, b))


@lru_cache(None)
def indices(bits):
    return tuple(i for i in range(bits.bit_length()) if bits & (1 << i))


def modal_table(rows):
    """D[s] lists worlds satisfying diamond s; subset recurrence on disjoint bits."""
    n = len(rows)
    d = [0] * (1 << n)
    for j in range(n):
        bit = 1 << j
        pre = sum(1 << i for i, row in enumerate(rows) if row & bit)  # M01
        for a in range(bit):
            d[bit + a] = pre | d[a]  # M02
    return d


def failures(d, p, m):
    q = m ^ p  # M03
    pos = p & d[q] & ~d[q & d[p]]  # M04
    neg = q & d[p] & ~d[p & d[q]]  # M05
    bad = d[p] & d[q] & ~d[pos | neg]  # M06
    return bad


def direct(rows, p):
    """Literal quantifier oracle; intentionally slow, used on the small challenge corpus."""
    n = len(rows)
    succ = [tuple(j for j in range(n) if row & (1 << j)) for row in rows]
    col = tuple(bool(p & (1 << j)) for j in range(n))

    def pen(y, c):
        return (col[y] == c and any(col[z] != c for z in succ[y]) and
                all(col[z] == c or all(col[t] != c for t in succ[z]) for z in succ[y]))

    result = 0
    for x, s in enumerate(succ):
        if len({col[y] for y in s}) == 2 and not any(pen(y, True) or pen(y, False) for y in s):
            result |= 1 << x
    return result


@lru_cache(None)
def merge(state, edge):
    """Component number in high bits, parity relative to component in bit 0. Empty means conflict."""
    y, z, weight = edge
    a, b = state[y], state[z]
    flip = (a ^ b ^ weight) & 1  # M07
    ca, cb = a >> 1, b >> 1  # M08
    if ca == cb:
        return () if flip else state  # M09
    dest = (ca << 1) | flip  # M10
    return tuple((dest ^ (v & 1)) if (v >> 1) == cb else v for v in state)  # M11


@lru_cache(None)
def attach(state, edges):
    for edge in edges:
        state = merge(state, edge)
        if not state:
            break
    return state


@lru_cache(None)
def options(y, zy, next_rows):
    zs = indices(zy)
    star = tuple((y, z, 0) for z in zs)  # M12
    walks = []
    for z, rt in zip(zs, next_rows):
        if y != z:
            for t in indices(rt):
                if z != t:
                    walks.append(((y, z, 1), (z, t, 1)))  # M13
    return (star,) + tuple(walks)  # M14


@lru_cache(None)
def forest(n):
    return tuple(i << 1 for i in range(n))


def balanced(s, families, n):
    """Existential balanced branch: conflicting prefixes prune; no colouring trials."""
    def visit(k, state):
        if k == len(s):
            return True
        for es in families[s[k]]:
            nxt = attach(state, es)  # M15
            if nxt and visit(k + 1, nxt):
                return True
        return False

    for a, b in itertools.combinations(s, 2):
        if visit(0, merge(forest(n), (a, b, 1))):  # M16
            return True
    return False


@lru_cache(None)
def edge_models(n, es):
    """Exact projection of one batch of parity equations onto ALL valuations."""
    mask = 0
    for v in range(1 << n):
        if all((((v >> i) ^ (v >> j)) & 1) == w for i, j, w in es):  # M17
            mask |= 1 << v
    return mask


@lru_cache(None)
def local_models(n, family):
    choices = 0
    for es in family:
        choices |= edge_models(n, es)  # M18
    return choices


@lru_cache(None)
def split_models(n, s):
    mix = 0
    for a, b in itertools.combinations(s, 2):
        mix |= edge_models(n, ((a, b, 1),))  # M19
    return mix


def is_trans(rows):
    return all(not (rows[j] & ~row) for row in rows for j in indices(row))  # M20


def cone_connected(rows, s):
    if not s:
        return True
    seen = s & -s
    while True:
        old = seen
        for i in indices(s):
            if seen & (1 << i):
                seen |= rows[i] & s  # M21
            elif rows[i] & seen:
                seen |= 1 << i  # M22
        if old == seen:
            return seen == s  # M23


def trans_class(rows):
    n = len(rows)
    pairs = itertools.combinations(range(n), 2)
    cluster = any((rows[i] & (1 << j)) and (rows[j] & (1 << i)) for i, j in pairs)  # M24
    return not cluster and all(cone_connected(rows, s) for s in rows)  # M25


def audit(rows, small=False):
    n = len(rows)
    m = (1 << n) - 1
    d = modal_table(rows)
    data = [0] * n
    for v in range(1 << n):
        bad = failures(d, v, m)
        if small:
            same(bad, direct(rows, v), (rows, v, 'literal'))
        for x in indices(bad):
            data[x] |= 1 << v
    families = tuple(options(y, s, tuple(rows[z] for z in indices(s))) for y, s in enumerate(rows))
    locals_ = tuple(local_models(n, f) for f in families)
    for x, sx in enumerate(rows):
        s = indices(sx)
        mask = split_models(n, s)
        for y in s:
            mask &= locals_[y]  # M26
        same(data[x], mask, (rows, x, 'all-valuations'))
        same(bool(data[x]), balanced(s, families, n), (rows, x, 'odd-walk'))
    ok = not any(data)
    tr = is_trans(rows)
    if tr:
        same(ok, trans_class(rows), (rows, 'K4-characterization'))
        bridges(rows)
    return ok, tr, ok and tr


def bridges(rows):
    """Check local bridge formulas on all enumerated transitive frames. No appeal to extension completeness."""
    n = len(rows)
    m = (1 << n) - 1
    d = modal_table(rows)
    c = modal_table(tuple(row | (1 << i) for i, row in enumerate(rows)))
    box = lambda v: m ^ d[m ^ v]
    for p in range(m + 1):
        q = m ^ p
        opened, closed = failures(d, p, m), failures(c, p, m)
        active = (p & d[q]) | (q & d[p])
        u_bad = d[p] & d[q] & ~d[active]  # M27
        same(u_bad & ~opened, 0, 'Phi implies U')
        same(closed & ~opened, 0, 'Phi implies closed Phi')
        same(opened & ~u_bad & ~d[closed], 0, 'U and boxed closed Phi')
        h = q & box(q | box(p))  # M28
        g = p | h | d[h]  # M29
        go = box(p) | d[h]  # M30
        same(box(g) & ~go, 0, 'boxed translated Grz gives Go')
        same(go & ~g, 0, 'Go gives translated Grz')
        cb = lambda v: m ^ c[m ^ v]
        literal_g = p | (m ^ cb((m ^ cb(q | cb(p))) | p))
        same(g, literal_g, 'closed Grz normal form')


def fence(k):
    """Root 0; path vertices numbered 1 through k+1. Even path indices send edges."""
    rows = [((1 << (k + 1)) - 1) << 1]  # M31
    for j in range(k + 1):
        r = 1 << (j + 1)  # M32
        if j % 2 == 0:
            if j:
                r |= 1 << j  # M33
            if j < k:
                r |= 1 << (j + 2)  # M34
        rows.append(r)
    return tuple(rows)


def balls(k, i):
    return ((1 << (min(k, i) + 1)) - 1) << 1  # M35


def fence_check(k):
    rows = fence(k)
    path = rows[0]
    same(indices(path), tuple(range(1, k + 2)), 'all endpoints seen')
    same(is_trans(rows) and trans_class(rows), True, 'valid fence')
    for i in range(1, k + 2):
        target = {i}
        if i % 2:
            target.update(j for j in (i - 1, i + 1) if 1 <= j <= k + 1)
        same(set(indices(rows[i])), target, 'directed fence')
    # Grow path balls edge by edge (do not shortcut via the root).
    reached = {1}
    for i in range(k + 1):
        now, later = balls(k, i), balls(k, i + 1)
        same(set(indices(now)), reached, 'metric balls')
        same(bool(now & (1 << (k + 1))), i == k, 'endpoint exclusion')
        for y in indices(path):
            if now & (1 << y):
                same(rows[y] & ~later, 0, 'forward clause')
            if rows[y] & now:
                same(bool(later & (1 << y)), True, 'backward clause')
        edge = {(a, b) for a in range(1, k + 2) for b in indices(rows[a])}
        reached |= {b for a, b in edge if a in reached} | {a for a, b in edge if b in reached}


def challenges():
    # Rows encoded as direct successor bit masks. Do not transitively close the diamond.
    samples = (
        ((6, 0, 0), (False, True, False)),
        ((7, 0, 0), (True, True, True)),
        ((6, 8, 8, 0), (True, False, False)),
        ((6, 8, 0, 0), (False, False, False)),
        ((3, 4, 2), (False, False, False)),
        ((2, 1), (True, False, False)),
        ((3, 3), (False, True, False)),
        ((1,), (True, True, True)),
    )
    for rows, answer in samples:
        same(audit(rows, True), answer, ('sample', rows))
    # At the looped root, the first selected walk ends outside, and the other goes through the outside.
    rows = (3, 4, 2)
    same([v for v in range(8) if direct(rows, v) & 1], [2, 5], 'outside two-step witnesses')
    for k in (1, 2, 3, 7, 12, 20):
        fence_check(k)
    # Spot-check the independently produced graph library on contradictory multiedges and self-loops.
    base = forest(4)
    for i in range(4):
        same(bool(attach(base, ((i, i, 1),))), False, 'odd loop')
    for e in itertools.product(range(3), range(3), range(2)):
        for f in itertools.product(range(3), range(3), range(2)):
            for g in ((0, 2, 1), (2, 0, 0)):
                es = (e, f, g)
                same(bool(attach(base, es)), bool(edge_models(4, es)), ('balance', es))
    for n in (1, 2, 3):
        enumerate_n(n, True)


def enumerate_n(n, small=False):
    counts = [0, 0, 0, 0]
    for rows in itertools.product(range(1 << n), repeat=n):
        ok, tr, both = audit(rows, small)
        for j, inc in enumerate((1, ok, tr, both)):
            counts[j] += inc
    same(tuple(counts), EXPECTED[n - 1], ('census', n))
    return counts


# Each entry replaces exactly one mathematical source line bearing its tag.
ALTER = (
    'pre = sum(1 << i for i, row in enumerate(rows) if not (row & bit))',
    'd[bit + a] = pre & d[a]',
    'q = p',
    'pos = p & d[q]',
    'neg = q & d[p]',
    'bad = d[p] | (d[q] & ~d[pos | neg])',
    'flip = (a ^ b) & 1',
    'ca, cb = a >> 1, a >> 1',
    'return state if flip else ()',
    'dest = ca << 1',
    'return tuple(dest if (v >> 1) == cb else v for v in state)',
    'star = tuple((y, z, 1) for z in zs)',
    'walks.append(((y, z, 1), (z, t, 0)))',
    'return (star,)',
    'nxt = state',
    'if visit(0, merge(forest(n), (a, b, 0))):',
    'if all((((v >> i) ^ (v >> j)) & 1) != w for i, j, w in es):',
    'choices &= edge_models(n, es)',
    'mix |= edge_models(n, ((a, b, 0),))',
    'return all(not (rows[j] & ~row) for row in rows for j in range(len(rows)))',
    'seen |= 0',
    'seen |= 0',
    'return bool(seen)',
    'cluster = any((rows[i] & (1 << j)) or (rows[j] & (1 << i)) for i, j in pairs)',
    'return all(cone_connected(rows, s) for s in rows)',
    'mask |= locals_[y]',
    'u_bad = d[p] & d[q]',
    'h = q & box(p)',
    'g = p | h',
    'go = box(p)',
    'rows = [((1 << k) - 1) << 1]',
    'r = 0',
    'r |= 0',
    'r |= 0',
    'return ((1 << min(k, i)) - 1) << 1',
)


def hygiene(raw):
    src = raw.decode('ascii')
    if b'\r' in raw or not raw.endswith(b'\n') or src.startswith('#!'):
        raise ValueError('source format')
    if max(map(len, src.splitlines())) > 115:
        raise ValueError('source width')
    for x in ast.walk(ast.parse(src)):
        if isinstance(x, (ast.Assert, ast.Div)) or (isinstance(x, ast.Constant) and isinstance(x.value, float)):
            raise ValueError('source language')
    return src


def mutations():
    src = hygiene(pathlib.Path(__file__).read_bytes()).splitlines()
    flags = []
    if sys.flags.dont_write_bytecode:
        flags.append('-B')
    if sys.flags.no_site:
        flags.append('-S')
    flags.extend(['-O'] * sys.flags.optimize)
    with tempfile.TemporaryDirectory() as tmp:
        p = pathlib.Path(tmp, 'physical.py')
        for k, replacement in enumerate(ALTER, 1):
            tag = '# M%02d' % k
            keys = [i for i, s in enumerate(src) if s.endswith(tag)]
            if len(keys) != 1:
                raise ValueError(tag)
            idx = keys[0]
            lines = src[:]
            line = lines[idx]
            lines[idx] = line[:len(line) - len(line.lstrip())] + replacement
            p.write_bytes(('\n'.join(lines) + '\n').encode('ascii'))
            cmd = [sys.executable] + flags + [str(p), '--challenge']
            child = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=30)
            if child.returncode != FAIL or child.stderr or not child.stdout.startswith(b'MATH_REJECT '):
                raise ValueError((tag, child.returncode, child.stdout, child.stderr))


def main():
    challenges()
    if '--challenge' in sys.argv:
        return
    for n in range(1, 5):
        counts = enumerate_n(n)
        print('n=%d relations=%d valid=%d transitive=%d both=%d' % ((n,) + tuple(counts)))
    mutations()
    print('odd-walk and full assignment masks agree at every root; fences and bridges pass')
    print('physical mathematics mutations rejected: %d/%d' % (len(ALTER), len(ALTER)))


if __name__ == '__main__':
    try:
        main()
    except MathMismatch as exc:
        print('MATH_REJECT', exc)
        sys.exit(FAIL)
