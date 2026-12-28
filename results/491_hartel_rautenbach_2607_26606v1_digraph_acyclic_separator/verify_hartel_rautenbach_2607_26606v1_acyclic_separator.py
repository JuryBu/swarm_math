"""Exact finite checks accompanying the arc bound. Standard library only."""
import ast
import itertools
import pathlib
import random
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding='utf-8', newline='\n')
sys.stderr.reconfigure(encoding='utf-8', newline='\n')


def ck(value, name):
    if not value:
        raise ValueError("CHECK:" + name)


def bits(s):
    while s:
        b = s & -s
        yield b.bit_length() - 1
        s ^= b


def pop(s):
    return bin(s).count('1')


def full(r):
    return (1 << len(r)) - 1


def size(r):
    return sum(map(pop, r))


def reverse(r):
    return tuple(
        sum(1 << v for v in range(len(r)) if r[v] & (1 << u)) for u in range(len(r))
    )


def reach(r, s, root):
    seen = root
    front = root
    while front:
        nbor = 0
        for u in bits(front):
            nbor |= r[u]
        front = nbor & s & ~seen
        seen |= front
    return seen


def strong(r, t, s):
    if not s:
        return True
    root = s & -s
    return reach(r, s, root) == s and reach(t, s, root) == s


def dag(r, s):
    while s:
        previous = s
        for u in bits(previous):
            if not (r[u] & s):
                s &= ~(1 << u)
        if s == previous:
            return False
    return True


def robust(r):
    f = full(r)
    t = reverse(r)
    return all(not dag(r, s) or strong(r, t, f ^ s) for s in range(f + 1))


def compact(r, v):
    lo = (1 << v) - 1
    return tuple((b & lo) | ((b >> (v + 1)) << v) for i, b in enumerate(r) if i != v)


def identify(r, u, v):
    a = list(r)
    a[u] |= a[v]
    for i, b in enumerate(a):
        if b & (1 << v):
            a[i] |= 1 << u
    a[u] &= ~(1 << u)
    return compact(a, v)


def bypass(r, v):
    a = list(r)
    for i, b in enumerate(r):
        if b & (1 << v):
            a[i] |= r[v] & ~(1 << i)
    return compact(a, v)


def pair_loss(r, t, u, v):
    return 1 + pop(r[u] & r[v]) + pop(t[u] & t[v])


def vertex_loss(r, t, v):
    new = sum(pop(r[v] & ~r[u] & ~(1 << u)) for u in bits(t[v]))
    return pop(r[v]) + pop(t[v]) - new


def indeg_sets(r, t):
    low = {v for v, b in enumerate(t) if pop(b) == 2}
    x = {v for v in low if not (r[v] & t[v])}
    tri = {v for v in low if r[v] & t[v] == t[v]}
    return low, x, tri


def classify(r):
    t = reverse(r)
    reduced = True
    for v in range(len(r)):
        if vertex_loss(r, t, v) >= 3:
            reduced = False
        for u in bits(t[v] & ~r[v]):
            if pair_loss(r, t, u, v) >= 3:
                reduced = False
    return reduced


def wheel(n):
    last = n - 1
    a = [(1 << ((i + 1) % last)) | (1 << last) for i in range(last)]
    return tuple(a + [(1 << last) - 1])


def ref_edges(r):
    return {(i, j) for i in range(len(r)) for j in range(len(r)) if r[i] >> j & 1}


def ref_closure(e, live):
    paths = {(i, j) for i, j in e if i in live and j in live}
    for k in sorted(live):
        paths.update((i, j) for i in live if (i, k) in paths for j in live if (k, j) in paths)
    return paths


def ref_data(r):
    e = ref_edges(r)
    n = len(r)
    sets = []
    for mask in range(1 << n):
        live = {i for i in range(n) if mask >> i & 1}
        p = ref_closure(e, live)
        sets.append((not any((i, i) in p for i in live),
                     all((i, j) in p for i in live for j in live if i != j)))
    robust_ref = all(not a or sets[(1 << n) - 1 - s][1] for s, (a, _) in enumerate(sets))
    return e, sets, robust_ref


def ref_relabel(e, v):
    return {(i - int(i > v), j - int(j > v)) for i, j in e if i != v and j != v}


def audit(r):
    n = len(r)
    t = reverse(r)
    e, vals, good = ref_data(r)
    ck(list(bits(full(r))) == list(range(n)), 'masks')
    ck(size(r) == len(e), 'size')
    ck(ref_edges(t) == {(j, i) for i, j in e}, 'reverse')
    ck(robust(r) == good, 'robust')
    for s, (d, c) in enumerate(vals):
        ck(d == dag(r, s) and c == strong(r, t, s), 'subset')
        live = set(bits(s))
        paths = ref_closure(e, live)
        for u in live:
            want = (1 << u) | sum(1 << j for i, j in paths if i == u)
            ck(reach(r, s, 1 << u) == want, 'reach-root')
    losses = []
    for v in range(n):
        out = {j for i, j in e if i == v}
        ins = {i for i, j in e if j == v}
        aug = e | {(i, j) for i in ins for j in out if i != j}
        rr = bypass(r, v)
        ck(ref_edges(rr) == ref_relabel(aug, v), 'bypass')
        losses.append(len(e) - len(ref_edges(rr)))
        ck(losses[-1] == vertex_loss(r, t, v), 'vertex-loss')
        if good:
            ck(robust(rr), 'bypass-preservation')
        for u in ins - out:
            q = {(u if i == v else i, u if j == v else j) for i, j in e}
            q = {(i, j) for i, j in q if i != j}
            rr = identify(r, u, v)
            ck(ref_edges(rr) == ref_relabel(q, v), 'identification')
            losses.append(len(e) - len(q))
            ck(losses[-1] == pair_loss(r, t, u, v), 'pair-loss')
            if good:
                ck(robust(rr), 'identify-preservation')
    ck(classify(r) == (max(losses) < 3), 'reduced')
    al, ax, at = indeg_sets(r, t)
    el = {v for v in range(n) if sum(j == v for i, j in e) == 2}
    ed = lambda v: {u for u in range(n) if (u, v) in e and (v, u) in e}
    ck(al == el and ax == {v for v in el if not ed(v)} and at == {v for v in el if len(ed(v)) == 2}, 'types')


def graph(n, mask):
    a = [0] * n
    for i, j in itertools.permutations(range(n), 2):
        if mask & 1:
            a[i] |= 1 << j
        mask >>= 1
    return tuple(a)


def probe():
    for n in (3, 4):
        ck(size(wheel(n)) == 3 * n - 3 and robust(wheel(n)), 'wheel')
    for k in range(64):
        audit(graph(3, k))
    rng = random.Random(4144)
    for _ in range(80):
        audit(graph(4, rng.randrange(4096)))
    for n in (4, 5):
        audit(wheel(n))
    audit((6, 5, 3, 7))


def local_tables():
    templates = paid = 0
    # Each symbol counts already present shortcuts to an external successor;
    # mark=1 is allowed for an X-target only if at least one was present.
    for p in range(7):
        for config in itertools.product(((0, 0), (1, 0), (1, 1), (2, 0), (2, 1)), repeat=p):
            duplicates = sum(i for i, j in config)
            marked = sum(j for i, j in config)
            actual_loss = 4 + p - (2 * p - duplicates)
            if actual_loss <= 2:
                ck(2 + p - marked >= 4, 'triangle-reserve')
            templates += 1
    for deg in range(2, 17):
        for into in range(deg + 1):
            core = deg - into
            for owner in (0, 1):
                if owner and core < 4:
                    continue
                max_assigned = into if core >= 3 else 0
                ck(max(deg - 3, 0) >= owner + max_assigned, 'capacity')
                paid += 1
    return templates, paid


def account(r):
    t = reverse(r)
    for a, b in ((r, t), (t, r)):
        low, x, tri = indeg_sets(a, b)
        ck(x | tri == low, 'low-partition')
        mask = sum(1 << i for i in x)
        core = full(r) ^ mask
        ck(all(not (a[i] & mask) for i in x), 'independent')
        ck(all(not dag(a, a[i] & core) for i in bits(core)), 'retained-cycle')
        ck(strong(a, b, core) and all(strong(a, b, core ^ (1 << i)) for i in bits(core)), 'core-strong')
        assigned = [0] * len(r)
        for z in x:
            ins = list(bits(b[z]))
            ck(len(ins) == 2 and all(not (a[u] & a[z]) for u in ins), 'sink')
            choices = [u for u in ins if pop(a[u] & core) >= 3]
            ck(bool(choices), 'owner')
            assigned[choices[0]] += 1
        for v, c in enumerate(assigned):
            ck(v not in tri or pop(a[v] & core) >= 4, 'reserve')
            ck(max(pop(a[v]) - 3, 0) >= c + (v in tri), 'paid')
        ck(sum(max(pop(s) - 3, 0) for s in a) >= len(low), 'excess')


def small():
    stats = []
    for n in range(3, 6):
        opts = [tuple(b for b in range(1 << n) if not (b >> i & 1) and pop(b) >= 2) for i in range(n)]
        totals = [0, 0, 0, 0]
        for r in itertools.product(*opts):
            totals[0] += 1
            t = reverse(r)
            if any(pop(b) < 2 for b in t):
                continue
            if any(dag(r, b) for b in r + t):
                continue
            if not robust(r):
                continue
            m = size(r)
            ck(m >= 3 * n - 3, 'small-bound')
            totals[1] += 1
            totals[2] += int(m == 3 * n - 3)
            red = classify(r)
            if n >= 4 and red:
                account(r)
                ck(m >= 3 * n, 'irreducible-bound')
                totals[3] += 1
        stats.append(tuple(totals))
    return stats


def normalized(n):
    # At precisely 3n-4 there is a degree-two row. Fix its two heads and their digon.
    allowed = [tuple((s, pop(s)) for s in range(1 << n)
                     if not s >> i & 1 and pop(s) >= 2 and (i not in (1, 2) or s >> (3 - i) & 1))
               for i in range(1, n)]
    count = [0] * 4

    def visit(rows, budget):
        i = len(rows)
        if i == n:
            if budget:
                return
            count[0] += 1
            t = reverse(rows)
            if min(map(pop, t)) < 2:
                return
            count[1] += 1
            if any(dag(rows, a) for a in rows + t):
                return
            count[2] += 1
            count[3] += int(robust(rows))
            return
        for s, cost in allowed[i - 1]:
            if budget - cost >= 2 * (n - i - 1):
                visit(rows + (s,), budget - cost)

    visit((6,), 3 * n - 6)
    return tuple(count)


def paired_twelve():
    p = [(0, 1), (2, 3), (4, 5), (6, 7)]
    result = []
    for same in (True, False):
        q = p if same else [(1, 2), (3, 4), (5, 6), (7, 0)]
        for match in itertools.permutations(range(4)):
            if any(set(p[i]) & set(q[j]) for i, j in enumerate(match)):
                continue
            if same and match not in ((1, 0, 3, 2), (1, 2, 3, 0)):
                continue
            base = [(1 << (i ^ 1)) | (1 << (8 + (i >> 1))) for i in range(8)]
            base += [sum(1 << j for j in q[k]) for k in match]
            if not same:
                for x, y in q:
                    base[x] |= 1 << y
                    base[y] |= 1 << x
            counts = [0, 0, 0]
            for sig in (itertools.permutations(range(8)) if same else [()]):
                if any(i >> 1 == j >> 1 for i, j in enumerate(sig)):
                    continue
                r = list(base)
                for i, j in enumerate(sig):
                    r[i] |= 1 << j
                t = reverse(r)
                counts[0] += 1
                if not all(strong(r, t, 255 ^ (1 << i)) for i in range(8)):
                    continue
                counts[1] += 1
                ck(size(r) == 32, 'paired-size')
                witness = False
                for i, (x, y) in enumerate(p):
                    for left, right in ((x, y), (y, x)):
                        d = r[right] & 255 & ~(1 << left)
                        ck(pop(d) == 1, 'unique-cross-arc')
                        s = (1 << (8 + i)) | (1 << left) | d
                        if dag(r, s) and not strong(r, t, 4095 ^ s):
                            witness = True
                            break
                    if witness:
                        break
                counts[2] += int(witness)
            result.append(tuple(counts))
    return result


def branch_checks():
    sinks = triples = pairs = 0
    for value in range(4096):
        r = graph(4, value)
        t = reverse(r)
        for v, pred in enumerate(t):
            if pop(pred) != 2:
                continue
            a, b = tuple(bits(pred))
            if not (r[a] >> b & r[b] >> a & 1):
                continue
            overlap = pop(r[v] & pred)
            if overlap == 1:
                u = next(bits(pred & ~r[v]))
                ck(pair_loss(r, t, u, v) >= 3, 'mixed-type')
                triples += 1
            if not overlap:
                for u in (a, b):
                    if pair_loss(r, t, u, v) < 3:
                        ck(not r[u] & r[v], 'local-sink')
                        sinks += 1
        if all(not dag(r, b) for b in r) and all(strong(r, t, 15 ^ (1 << i)) for i in range(4)):
            for u, v in itertools.combinations(range(4), 2):
                if r[u] >> v & r[v] >> u & 1:
                    ck(max(pop(r[u]), pop(r[v])) >= 3, 'core-pair')
                    pairs += 1
    return triples, sinks, pairs


def invariants():
    probe()
    ck(local_tables() == EXPECT_TABLES, 'local-number')
    ck(branch_checks() == EXPECT_BRANCH, 'branch-number')


def main_base():
    invariants()
    label = small()
    ck(label == EXPECT_SMALL, 'labeled-count')
    fixed = [normalized(n) for n in range(3, 7)]
    ck(fixed == [(0, 0, 0, 0), (12, 0, 0, 0), (1080, 50, 0, 0), (284000, 13690, 105, 0)], 'fixed-count')
    tw = paired_twelve()
    ck(tw == [(4752, 3936, 3936)] * 2 + [(1, 1, 1)] * 2, 'twelve-count')
    for n in range(3, 13):
        r = wheel(n)
        ck(robust(r) and size(r) == 3 * n - 3, 'sharp-family')
        a = tuple((b & ~(1 << 1)) if i == 0 else b for i, b in enumerate(r))
        ck(not robust(a), 'rim-arc-missing')
    print('Labeled n=3..5 (rows, robust, equality, reduced n>=4):', label)
    print('Normalized n=3..6 (rows, min-in, cyclic neighborhoods, robust):', fixed)
    print('Two matching models n=12 (generated, core-2-strong, separating triple):', tw)
    print('Local (triangle patterns, charge budgets):', EXPECT_TABLES)
    print('Local (mixed-type, sink, core-pair) witnesses:', EXPECT_BRANCH)
    print('Sharp wheels and rim-arc deletions n=3..12: PASS')
    print('Independent reachability, loss and reduction checks: PASS')


def branch_fixture():
    # Four bidirected triangles in cyclic succession, joined by directed matchings.
    # Vertex zero is the triangle type, vertex thirteen the digon-free type.
    a = [0] * 14
    for j in range(4):
        for k in range(3):
            i = 1 + 3 * j + k
            a[i] = sum(1 << (1 + 3 * j + h) for h in range(3) if h != k)
            a[i] |= 1 << (1 + 3 * ((j + 1) % 4) + k)
    a[0] = sum(1 << h for h in (1, 2, 4, 5, 13))
    a[1] |= (1 << 0) | (1 << 13)
    a[2] |= 1
    a[13] = (1 << 7) | (1 << 8)
    return tuple(a)


EXPECT_TABLES = (19531, 241)
EXPECT_BRANCH = (768, 576, 216)
EXPECT_SMALL = [(1, 1, 1, 0), (256, 51, 8, 0), (161051, 11380, 30, 0)]


def special():
    r = branch_fixture()
    ck(robust(r), 'fixture-robust')
    ck(indeg_sets(r, reverse(r)) == ({0, 13}, {13}, {0}), 'fixture-types')
    account(r)


CHANGES = (
    ('b.bit_length() - 1', 'b.bit_length() - 2'),
    ("bin(s).count('1')", "bin(s).count('0')"),
    ('(1 << len(r)) - 1', '(1 << len(r)) - 2'),
    ('sum(map(pop, r))', 'sum(map(pop, r)) + 1'),
    ('if r[v] & (1 << u)', 'if r[u] & (1 << v)'),
    ('seen = root', 'seen = 0'),
    ('front = root', 'front = 0'),
    ('nbor |= r[u]', 'nbor |= 1 << u'),
    ('front = nbor & s & ~seen', 'front = nbor & s & ~seen & ~1'),
    ('seen |= front', 'seen |= front | root | 1'),
    ('return seen', 'return seen | 1'),
    ('root = s & -s', 'root = 1'),
    ('reach(t, s, root) == s', 'reach(r, s, root) == s'),
    ('if not (r[u] & s):', 'if r[u] & s:'),
    ('s &= ~(1 << u)', 's &= ~(1 << u) & ~1'),
    ('if s == previous:', 'if s == previous or previous & 1:'),
    ('not dag(r, s) or strong', 'dag(r, s) or strong'),
    ('strong(r, t, f ^ s)', 'strong(r, t, s)'),
    ('lo = (1 << v) - 1', 'lo = (1 << v) - 2'),
    ('(b >> (v + 1)) << v', '(b >> (v + 2)) << v'),
    ('a[u] |= a[v]', 'a[u] &= a[v]'),
    ('if b & (1 << v):', 'if not b & (1 << v):'),
    ('a[i] |= 1 << u', 'a[i] &= ~(1 << u)'),
    ('a[u] &= ~(1 << u)', 'a[u] |= 1 << u'),
    ('a[i] |= r[v] & ~(1 << i)', 'a[i] |= r[v]'),
    ('1 + pop(r[u] & r[v])', 'pop(r[u] & r[v])'),
    ('+ pop(t[u] & t[v])', '+ pop(r[u] & r[v])'),
    ('r[v] & ~r[u] & ~(1 << u)', 'r[v] & r[u] & ~(1 << u)'),
    ('+ pop(t[v]) - new', '+ pop(t[v]) + new'),
    ('if pop(b) == 2}', 'if pop(b) == 1}'),
    ('if not (r[v] & t[v])}', 'if r[v] & t[v]}'),
    ('r[v] & t[v] == t[v]}', 'r[v] & t[v] != t[v]}'),
    ('if vertex_loss(r, t, v) >= 3:', 'if vertex_loss(r, t, v) >= 4:'),
    ('if pair_loss(r, t, u, v) >= 3:', 'if pair_loss(r, t, u, v) >= 1:'),
    ('(i + 1) % last', 'i % last'),
    ('(1 << last) - 1]', '(1 << last) - 2]'),
    ('4 + p - (2 * p - duplicates)', '3 + p - (2 * p - duplicates)'),
    ('if actual_loss <= 2:', 'if actual_loss <= 3:'),
    ('max_assigned = into if core >= 3', 'max_assigned = into if core >= 2'),
    ('if owner and core < 4:', 'if owner and core < 3:'),
    ('for p in range(7):', 'for p in range(6):'),
    ('for deg in range(2, 17):', 'for deg in range(2, 16):'),
    ('if overlap == 1:', 'if overlap != 2:'),
    ('if pair_loss(r, t, u, v) < 3:', 'if pair_loss(r, t, u, v) < 4:'),
    ('if not (r[a] >> b & r[b] >> a & 1):', 'if not (r[a] >> b & 1):'),
    ('ck(v not in tri or pop(a[v] & core) >= 4', 'ck(v not in tri or pop(a[v] & core) >= 5'),
    ('assigned[choices[0]] += 1', 'assigned[choices[0]] += 3'),
    ('mask = sum(1 << i for i in x)', 'mask = sum(1 << i for i in tri)'),
)


def edits():
    source = pathlib.Path(__file__).read_text(encoding='ascii')
    code, trailer = source.split('\nCHANGES = (', 1)
    with tempfile.TemporaryDirectory() as directory:
        for k, (old, new) in enumerate(CHANGES):
            lines = code.splitlines()
            ids = [i for i, line in enumerate(lines) if old in line]
            ck(ids, 'missing-site-' + str(k))
            # Apply only the first matching source line, never the mutation catalogue.
            i = ids[0]
            lines[i] = lines[i].replace(old, new, 1)
            changed = '\n'.join(lines) + '\n'
            modified = changed + '\nCHANGES = (' + trailer
            ck(sum(a != b for a, b in zip(source.splitlines(), modified.splitlines())) == 1, 'one-line')
            ast.parse(modified)
            path = pathlib.Path(directory).joinpath('case_' + str(k) + '.py')
            path.write_bytes(modified.encode('ascii'))
            flags = ['-B', '-S']
            if sys.flags.optimize:
                flags.append('-O')
            argv = [sys.executable] + flags + [str(path), '--probe']
            out = subprocess.run(argv, capture_output=True, timeout=20)
            ck(out.returncode != 0 and b'ValueError: CHECK:' in out.stderr, 'not-killed-' + str(k))
    print('Physical one-line implementation mutants rejected:', len(CHANGES))


def entry():
    if sys.argv[1:] == ['--probe']:
        invariants()
        special()
    elif sys.argv[1:] == ['--mutations']:
        invariants()
        special()
        edits()
    elif not sys.argv[1:]:
        special()
        main_base()
    else:
        raise ValueError('unexpected arguments')


if __name__ == '__main__':
    entry()
