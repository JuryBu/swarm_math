import ast
import hashlib
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))


def check(flag, name):
    if not flag:
        raise ValueError(name)


def inv(p):
    a = [0] * len(p)
    for i, x in enumerate(p):
        a[x] = i
    return tuple(a)


def turn(p):
    cut = p.index(len(p) - 1) + 1
    return p[:cut] + p[-1:] + p[cut:-1]


def lower(p):
    h = p[-1]
    n = len(p) - 1
    return tuple(x if x <= h else h + 1 if x == n else x + 1 for x in p)


def types(p):
    unseen = set(range(len(p)))
    ans = []
    while unseen:
        x = next(iter(unseen))
        n = 0
        while x in unseen:
            unseen.remove(x)
            x = p[x]
            n += 1
        ans.append(n)
    return tuple(sorted(ans))


def primitive(p):
    high = -1
    for j, x in enumerate(p[:-1]):
        high = max(high, x)
        if high == j:
            return False
    return True


def rows(a, b, symbol):
    if symbol == 'B':
        u, v = rows(b, a, 'T')
        return v, u
    c = b.index(a[-1]) + 1
    return a, b[:c] + b[-1:] + b[c:-1]


def run_type(d, w):
    runs = [len(list(v)) for _, v in itertools.groupby(w)]
    rest = [r - 1 for r in runs] + [d - 2 - len(w)]
    pieces = [len(runs) + 2]
    for n in rest:
        pieces.extend([1] * (n % 2))
        pieces.extend([2] * (n // 2))
    return tuple(sorted(pieces))


def reverse_checks(last):
    events = 0
    for d in range(2, last + 1):
        a = tuple(range(d))
        s = [(a, a[::-1], '')]
        maps = set()
        ncyc = 0
        for a, b, w in s:
            order = inv(a)
            p = tuple(order[x] for x in b)
            check(p not in maps, 'word injectivity')
            maps.add(p)
            check(types(p) == run_type(d, w), 'folded run type')
            low = w.count('T')
            high = d - 1 - w.count('B')
            k = len(w)
            check(a[k + 1:] == tuple(range(low + 1, high + 1)), 'live top suffix')
            check(b[k + 1:] == tuple(range(high - 1, low - 1, -1)), 'live bottom suffix')
            ncyc += types(p) == (d,)
            if len(w) < d - 2:
                for c in 'TB':
                    x, y = rows(a, b, c)
                    s.append((x, y, w + c))
        check(len(maps) == (1 << (d - 1)) - 1, 'reverse class size')
        check(ncyc == (1 if d == 2 else 2), 'number cyclic')
        check(all(turn(x) in maps and lower(x) in maps for x in maps), 'bounded family closure')
        events += len(maps)
    return events


def blocks(d, a, c):
    b = d - a - c
    return tuple(range(a + b, d)) + tuple(range(a, a + b)) + tuple(range(a))


def genus_one(last):
    tests = 0
    for d in range(2, last + 1):
        maps = set()
        hit = 0
        for a in range(1, d):
            for c in range(1, d - a + 1):
                p = blocks(d, a, c)
                maps.add(p)
                count = math.gcd(d - c, d - a)
                check(len(types(p)) == count, 'three-block gcd')
                check(turn(p) == blocks(d, a - 1 if a > 1 else d - c, c), 'top block action')
                check(lower(p) == blocks(d, a, c - 1 if c > 1 else d - a), 'bottom block action')
                hit += count == 1
        tot = sum(math.gcd(x, h) == 1 for h in range(1, d) for x in range(1, h + 1))
        check(len(maps) == d * (d - 1) // 2 and hit == tot, 'totient sum')
        tests += len(maps)
    return tests


def inflate(p, i, k):
    j = p[i]
    targets = tuple(x + (k if x > j else 0) for x in p)
    return targets[:i] + tuple(range(j, j + k + 1)) + targets[i + 1:]


def induced(q, i, k):
    n = len(q) - k
    ans = []
    for t in range(n):
        y = q[t if t <= i else t + k]
        count = 0
        while i < y <= i + k:
            y = q[y]
            count += 1
            check(count <= k, 'orbit trapped in deleted points')
        ans.append(y if y <= i else y - k)
    return tuple(ans)


def twisted(p, i, k):
    h = p[i] - i
    return tuple(i + 1 + (y - i - 1 - k) % h if i < y <= i + h else y for y in p)


def mark_checks(last):
    cases = 0
    for d in range(2, last + 1):
        for p in itertools.permutations(range(d)):
            for i, j in enumerate(p):
                if i >= j:
                    continue
                for k in range(2 * (j - i) + 1):
                    q = inflate(p, i, k)
                    r = twisted(p, i, k)
                    check(induced(q, i, k) == r, 'first-return permutation')
                    check(len(types(q)) == len(types(r)), 'no lost cycle')
                    if k % (j - i) == 0:
                        check(r == p, 'periodic first return')
                    cases += 1
    return cases


EXPECTED = (
    (1, 1, 1, 1), (3, 1, 2, 2), (13, 2, 2, 4), (71, 4, 2, 12),
    (461, 7, 2, 36), (3447, 13, 2, 212), (29093, 21, 2, 886), (273343, 34, 2, 8184),
    (2829325, 50, 2, 47822)
)


def census(last):
    lines = []
    for d in range(2, last + 1):
        seen = set()
        nums = []
        for p in itertools.permutations(range(d)):
            if p in seen or not primitive(p):
                continue
            q = [p]
            seen.add(p)
            hit = 0
            for x in q:
                hit += types(x) == (d,)
                for y in (turn(x), lower(x)):
                    if y not in seen:
                        seen.add(y)
                        q.append(y)
            nums.append(hit)
        result = (len(seen), len(nums), min(nums), max(nums))
        check(result == EXPECTED[d - 2], 'orbit census')
        check(sum(nums) == math.factorial(d - 1), 'total cycles')
        lines.append((d,) + result + (sum(nums),))
    return lines


UNIT_TOTAL = (1, 2, 6, 22, 110, 654, 4550, 36214, 324606)


def unit_census(last):
    out = []
    for d in range(2, last + 1):
        seen = set()
        hits = []
        units = []
        tabs = [bytes(x if x <= h or x >= d else h + 1 if x == d - 1 else x + 1 for x in range(256))
                for h in range(d)]
        for perm in itertools.permutations(range(d)):
            p = bytes(perm)
            if p in seen or not primitive(p):
                continue
            q = [p]
            seen.add(p)
            hit = 0
            gap = 0
            for x in q:
                loc = x[0]
                k = 1
                while loc:
                    loc = x[loc]
                    k += 1
                if k == d:
                    hit += 1
                    gap += any(abs(v - j) == 1 for j, v in enumerate(x))
                c = x.index(d - 1) + 1
                for y in (x[:c] + x[-1:] + x[c:-1], x.translate(tabs[x[-1]])):
                    if y not in seen:
                        seen.add(y)
                        q.append(y)
            hits.append(hit)
            units.append(gap)
        check((len(seen), len(hits), min(hits), max(hits)) == EXPECTED[d - 2], 'bytes census')
        check(sum(hits) == math.factorial(d - 1), 'cycle count by tracing')
        check(min(units) == (1 if d == 2 else 2), 'unit-gap witness in every class')
        check(sum(units) == UNIT_TOTAL[d - 2], 'unit-gap count')
        out.append((d, len(seen), len(hits), min(hits), max(hits), sum(hits), min(units), sum(units)))
    return out


def positions(a, b):
    ranks = {z: i for i, z in enumerate(b)}
    return tuple(ranks[z] for z in a)


def vertices(p):
    d = len(p)
    ext = (0,) + tuple(1 + y for y in p) + (d + 1,)
    back = inv(ext)
    corners = tuple(back[ext[i] + 1] - 1 for i in range(d + 1))
    seen = set()
    degrees = []
    for x in range(d + 1):
        if x in seen:
            continue
        loop = []
        while x not in seen:
            seen.add(x)
            loop.append(x)
            x = corners[x]
        degrees.append(len(loop) - 1 - (0 in loop) - (d in loop))
    return degrees[0], tuple(sorted(degrees))


def bridge_checks(limit):
    tested = 0
    for n in range(2, limit + 1):
        a = tuple(range(n))
        for b in itertools.permutations(a):
            c0 = types(positions(a, b))
            for s in range(n):
                u, v = a[s:] + a[:s], b[s:] + b[:s]
                c = (n,) + u
                e = v + (n,)
                old = vertices(positions(c, e))
                for _ in range(n - 1):
                    c, e = rows(c, e, 'B')
                check(c == (n,) + u[1:] + u[:1], 'tail rotation')
                p = positions(c, e)
                check(len(types(p)) == len(c0), 'cylinder bridge')
                check(vertices(p) == old, 'Rauzy preserves root')
                tested += 1
    return tested


def hyper_root_checks(limit):
    for n in range(4, limit + 1):
        a = tuple(range(1, n + 1))
        b = a[::-1]
        for j in range(n - 2):
            a, b = rows(a, b, 'B' if j % 2 == 0 else 'T')
        c = (0,) + a
        e = b[:3] + (0,) + b[3:]
        p = positions(c, e)
        check(types(p) == (n + 1,) and p[1] == 2, 'regular root cycle and unit edge')
        expect = tuple(sorted((0,) + vertices(positions(a, b))[1]))
        check(vertices(p) == (0, expect), 'new distinguished regular root')
        r, t = rows(e[::-1], c[::-1], 'T')
        check((0, 1) in tuple(zip(r, r[1:])) and (0, 1) in tuple(zip(t, t[1:])), 'regular split pair')
        check(tuple(x for x in r if x) == b[::-1] and tuple(x for x in t if x) == a[::-1], 'mirror reduction')
    return limit - 3


def mini():
    check(inv((1, 2, 0)) == (2, 0, 1), 'inverse')
    check(primitive((1, 2, 0)) and not primitive((0, 2, 1)), 'irreducibility')
    check(run_type(7, 'TTTB') == (1, 2, 4), 'mixed word')
    check(types((1, 0, 3, 4, 2)) == (2, 3), 'cycle type')
    check(rotate_fixture(), 'marking fixture')
    check(bridge_checks(3) == 22 and hyper_root_checks(8) == 5, 'bridge fixtures')
    check(reverse_checks(6) == 57, 'reverse window')
    check(genus_one(8) == 84, 'genus one window')
    check(mark_checks(4) == 181, 'marking window')
    check(len(census(5)) == 4, 'census window')
    check(len(unit_census(5)) == 4, 'byte census window')


def rotate_fixture():
    p = (3, 0, 1, 2)
    return twisted(p, 0, 1) == (2, 0, 3, 1) and inflate(p, 0, 2) == (3, 4, 5, 0, 1, 2)


# Mutation specifications.
EDITS = [
    ("for _ in range(n - 1):", "for _ in range(n - 2):"),
    ("b[:3] + (0,) + b[3:]", "b[:2] + (0,) + b[2:]"),
    ("'B' if j % 2 == 0 else 'T'", "'T' if j % 2 == 0 else 'B'"),
    ("- (0 in loop) - (d in loop)", "- (0 in loop) - (d not in loop)"),
    ("a[x] = i", "a[x] = x"),
    ("p.index(len(p) - 1) + 1", "p.index(len(p) - 1)"),
    ("p[:cut] + p[-1:] + p[cut:-1]", "p"),
    ("h = p[-1]", "h = p[0]"),
    ("x <= h else h + 1", "x < h else h + 1"),
    ("x == n else x + 1", "x == n else x"),
    ("ans.append(n)", "ans.append(n + 1)"),
    ("if high == j:", "if high < j:"),
    ("c = b.index(a[-1]) + 1", "c = b.index(a[-1])"),
    ("return v, u", "return u, v"),
    ("r - 1 for r in runs", "r for r in runs"),
    ("d - 2 - len(w)", "d - 1 - len(w)"),
    ("pieces = [len(runs) + 2]", "pieces = [len(runs) + 1]"),
    ("(n % 2)", "((n + 1) % 2)"),
    ("(n // 2)", "((n + 1) // 2)"),
    ("s = [(a, a[::-1], '')]", "s = [(a, a, '')]"),
    ("low = w.count('T')", "low = w.count('B')"),
    ("high = d - 1 - w.count('B')", "high = d - 1 - w.count('T')"),
    ("if len(w) < d - 2:", "if len(w) < d - 3:"),
    ("range(a, a + b)", "reversed(range(a, a + b))"),
    ("math.gcd(d - c, d - a)", "math.gcd(d, d - a)"),
    ("hit += count == 1", "hit += count != 1"),
    ("if x > j else 0", "if x < j else 0"),
    ("range(j, j + k + 1)", "range(j + k, j - 1, -1)"),
    ("i + 1 + (y - i - 1 - k)", "i + 1 + (y - i - 1 + k)"),
    ("if i < y <= i + h", "if i < y < i + h"),
    ("abs(v - j) == 1", "abs(v - j) == 2"),
    ("if k == d:", "if k + 1 == d:"),
    ("x.translate(tabs[x[-1]])", "x.translate(tabs[x[0]])"),
    ("hit += types(x) == (d,)", "hit += types(x) != (d,)"),
    ("for y in (turn(x), lower(x)):", "for y in (turn(x), turn(x)):"),
]


def mutate(src, optimize):
    sep = '# Mutation specifications.'
    head, tail = src.split(sep, 1)
    digests = set()
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(EDITS):
            check(head.count(old) == 1, 'nonunique mutation anchor ' + str(i))
            changed = head.replace(old, new, 1) + sep + tail
            digest = hashlib.sha256(changed.encode('ascii')).digest()
            check(changed != src and digest not in digests, 'duplicate mutant')
            digests.add(digest)
            loc = pathlib.Path(tmp).joinpath('variant_' + str(i) + '.py')
            loc.write_bytes(changed.encode('ascii'))
            cmd = [sys.executable, '-B', '-S'] + (['-O'] if optimize else []) + [str(loc), '--mini']
            proc = subprocess.run(cmd, capture_output=True, timeout=20)
            check(proc.returncode == 3 and proc.stdout.startswith(b'REJECT:') and not proc.stderr,
                  'mutant failure ' + str(i) + ' ' + str(proc.stdout[:80]) + str(proc.stderr[:80]))
    return len(digests)


def main():
    if sys.argv[1:] == ['--mini']:
        try:
            mini()
        except (ValueError, IndexError) as e:
            print('REJECT:', e)
            return 3
        print('PASS')
        return 0
    check(not sys.argv[1:], 'unknown arguments')
    raw = pathlib.Path(__file__).read_bytes()
    src = raw.decode('ascii')
    check(b'\r' not in raw and raw.endswith(b'\n') and not raw.startswith(b'#!'), 'file format')
    check(max(map(len, src.splitlines())) <= 115, 'line length')
    for node in ast.walk(ast.parse(src, feature_version=(3, 9))):
        check(not isinstance(node, (ast.Div, ast.Assert)), 'forbidden AST')
        check(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), 'floating literal')
    mini()
    small = census(9)
    full = unit_census(10)
    check(small == [v[:6] for v in full[:-1]], 'integer and byte census agreement')
    for values in full:
        print('d=%d irreducible=%d classes=%d min=%d max=%d cyclic=%d min_unit=%d unit=%d' % values)
    print('cylinder_bridge_cases=%d through_n=7' % bridge_checks(7))
    print('hyper_regular_roots=%d through_n=100' % hyper_root_checks(100))
    print('reverse_nodes=%d through_d=14' % reverse_checks(14))
    print('genus_one_nodes=%d through_d=50' % genus_one(50))
    print('marked_cases=%d through_d=6' % mark_checks(6))
    print('physical_source_mutants_killed=%d' % mutate(src, sys.flags.optimize))
    return 0


if __name__ == '__main__':
    sys.exit(main())
