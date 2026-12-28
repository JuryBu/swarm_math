"""Independent finite audit. Run normally, or with --smoke for the short mathematical controls."""
import functools
import itertools
import pathlib
import subprocess
import sys
import tempfile


class Mismatch(Exception):
    pass


def check(ok, where):
    if not ok:
        raise Mismatch(where)


def positions(m):
    while m:
        b = m & -m
        yield b.bit_length() - 1
        m ^= b


def bit(n, x, y):
    return 1 << (n * x + y)  # M01


def identity(n):
    return sum(bit(n, i, i) for i in range(n))  # M02


def rows(n, m):
    return tuple((m >> (n * i)) & ((1 << n) - 1) for i in range(n))  # M03


def pack(n, seq):
    return sum(a << (i * n) for i, a in enumerate(seq))  # M04


def edgemask(n, edges, undirected):
    m = 0
    for x, y in edges:
        m |= bit(n, x, y)  # M05
        if undirected:
            m |= bit(n, y, x)  # M06
    return m


def connected(adj, x, subset):
    start = 1 << x
    if not (start & subset):  # M07
        return False
    seen = start
    while True:
        more = seen
        for i in positions(seen):
            more |= adj[i] & subset  # M08
        if more == seen:
            break
        seen = more
    return seen == subset  # M09


def availability(n, adj):
    options = tuple({s for s in range(1 << n) if connected(adj, i, s)} for i in range(n))
    universe = 0
    for i, opts in enumerate(options):
        for item in opts:
            universe |= item << (i * n)  # M10
    return options, universe & ~identity(n)  # M11


def vector(n, x, y):
    return tuple(int(i == y) - int(i == x) for i in range(n))  # M12


def decompositions(n, ambient):
    vectors = {vector(n, p // n, p % n): p for p in positions(ambient)}
    equations = []
    for u, v in itertools.combinations_with_replacement(vectors, 2):
        w = tuple(a + b for a, b in zip(u, v))  # M13
        if w in vectors:
            equations.append((1 << vectors[u], 1 << vectors[v], 1 << vectors[w]))  # M14
    return tuple(equations)


def raw_ok(p, triples):
    for a, b, c in triples:
        if p & a and p & b and not p & c:  # M15
            return False
        if not p & a and not p & b and p & c:  # M16
            return False
    return True


@functools.lru_cache(None)
def candidates(n, ambient):
    eq = decompositions(n, ambient)
    # Every triple excludes precisely assignments 001 and 110. Encode as two CNF clauses.
    clauses = [(c, a | b) for a, b, c in eq] + [(a | b, c) for a, b, c in eq]  # M17
    result = []

    def search(yes, no):
        while True:
            old = yes | no
            for plus, minus in clauses:
                if (plus & yes) or (minus & no):
                    continue
                rem = (plus | minus) & ~(yes | no)  # M18
                if not rem:
                    return
                if not rem & (rem - 1):
                    yes |= rem & plus
                    no |= rem & minus
            if old == yes | no:
                break
        undecided = ambient & ~(yes | no)
        if not undecided:
            check(raw_ok(yes, eq), "root-sum leaf")
            result.append(yes | identity(n))
        else:
            b = undecided & -undecided
            search(yes | b, no)
            search(yes, no | b)

    search(0, 0)
    return tuple(sorted(result))


def elements(n, adjacency):
    opts, ambient = availability(n, rows(n, adjacency))
    return [a for a in candidates(n, ambient)
            if all(row in opts[i] for i, row in enumerate(rows(n, a)))]  # M19


def rtc(n, relation):
    # Warshall with a bit in the low column of each qualifying row.
    width = (1 << n) - 1
    lanes = sum(1 << (i * n) for i in range(n))
    z = relation | identity(n)  # M20
    for k in range(n):
        sources = (z >> k) & lanes  # M21
        dest = (z >> (k * n)) & width  # M22
        z |= sources * dest  # M23
    return z


def cones(family):
    # Incidence columns of each individual coordinate in a sorted family of packed relations.
    everything = (1 << len(family)) - 1
    universe = functools.reduce(int.__or__, family, 0)
    cols = {i: 0 for i in positions(universe)}
    for j, m in enumerate(family):
        for i in positions(m):
            cols[i] |= 1 << j  # M24
    above, below = [], []
    for m in family:
        hi = everything
        for i in positions(m):
            hi &= cols[i]  # M25
        lo = everything
        for i in positions(universe ^ m):
            lo &= ~cols[i]  # M26
        above.append(hi)
        below.append(lo)
    return above, below


def table(n, family):
    above, below = cones(family)
    # Test all unordered pairs including the diagonal; integer order refines inclusion.
    closure = functools.lru_cache(32768)(lambda z: rtc(n, z))
    pairs = 0
    for j, right in enumerate(family):
        for i in range(j + 1):
            upper = above[i] & above[j]  # M27
            lower = below[i] & below[j]  # M28
            check(upper and lower, "bounds")
            high = (upper & -upper).bit_length() - 1  # M29
            low = lower.bit_length() - 1  # M30
            check(upper == above[high] and lower == below[low], "principal cones")
            joined = closure(family[i] | right)  # M31
            check(family[high] == joined, "reachability join")
            pairs += 1
    return pairs


def reps(n):
    # Literal partition of ALL labeled graph masks by vertex permutations. Return orbit sizes too.
    pairs = list(itertools.combinations(range(n), 2))
    pindex = {ab: i for i, ab in enumerate(pairs)}
    todo = set(range(1 << len(pairs)))
    while todo:
        rep = min(todo)
        edges = [pairs[i] for i in positions(rep)]
        orbit = set()
        for pi in itertools.permutations(range(n)):
            m = sum(1 << pindex[tuple(sorted((pi[x], pi[y])))] for x, y in edges)
            orbit.add(m)
        check(orbit <= todo, "orbits overlap")
        todo -= orbit
        yield edges, len(orbit)


def p4():
    n = 4
    full = list(itertools.combinations(range(n), 2))
    path = [(0, 1), (0, 3), (1, 2)]
    a, b = pack(n, (1, 3, 7, 11)), pack(n, (1, 3, 15, 9))
    answers = []
    for edges in (path, full):
        fam = elements(n, edgemask(n, edges, True))
        check(a in fam and b in fam, "P4 inputs")
        common = [v for v in fam if (v | (a & b)) == (a & b)]
        meet = [v for v in common if all(t | v == v for t in common)]
        check(len(meet) == 1, "P4 uniqueness")
        answers.append(rows(n, meet[0]))
    check(answers == [(1, 2, 4, 8), (1, 3, 5, 9)], "P4 meet contrast")
    return answers


def directed():
    # Sack figure 8 uses labels 1,2,3,4. Here subtract one from all labels.
    n = 4
    edges = [(0, 1), (0, 2), (1, 3), (2, 3)]
    m = edgemask(n, edges, False)
    fam = elements(n, m)
    a = identity(n) | bit(n, 0, 1)
    b = identity(n) | bit(n, 1, 3)
    check(a in fam and b in fam, "diamond inputs")
    upper = [f for f in fam if f | (a | b) == f]
    mins = [f for f in upper if not any(h != f and (h | f) == f for h in upper)]
    expect = [(11, 10, 12, 8), (15, 10, 4, 8)]
    check(sorted(rows(n, f) for f in mins) == expect, "diamond minimal upper bounds")
    check(rows(n, rtc(n, a | b)) == (11, 10, 4, 8), "diamond rejected join")
    return len(fam), expect


def smoke():
    check(bit(3, 1, 2) == 32 and identity(2) == 9, "coordinates")
    check(rows(3, 305) == (1, 6, 4) and pack(3, (1, 6, 4)) == 305, "packing")
    check(edgemask(3, [(1, 2)], False) == 32, "forward")
    check(edgemask(3, [(1, 2)], True) == 160, "symmetric")
    adj = (2, 4, 0)
    check([s for s in range(8) if connected(adj, 0, s)] == [1, 3, 7], "induced row")
    check(availability(3, adj)[1] == 38, "ambient")
    check(vector(3, 2, 0) == (1, 0, -1), "root sign")
    eq = decompositions(3, 38)
    check(eq in (((2, 32, 4),), ((32, 2, 4),)), "vector split")
    check([s for s in range(64) if s & ~38 == 0 and raw_ok(s, eq)] == [0, 2, 6, 32, 36, 38], "closure")
    for n in range(4):
        for edges, size in reps(n):
            m = edgemask(n, edges, True)
            adj = rows(n, m)
            opt, ambient = availability(n, adj)
            eq = decompositions(n, ambient)
            brute = set()
            s = ambient
            while True:
                if raw_ok(s, eq):
                    z = s | identity(n)
                    if all(r in opt[i] for i, r in enumerate(rows(n, z))):
                        brute.add(z)
                if not s:
                    break
                s = (s - 1) & ambient
            fam = elements(n, m)
            check(fam == sorted(brute), "unpruned enumeration")
            above, below = cones(fam)
            for i, val in enumerate(fam):
                check(above[i] == sum(1 << j for j, v in enumerate(fam) if v | val == v), "up-set")
                check(below[i] == sum(1 << j for j, v in enumerate(fam) if v | val == val), "down-set")
            check(table(n, fam) == len(fam) * (len(fam) + 1) // 2, "pair domain")
    check(rtc(3, 34) == 311, "two-step closure")
    p4()
    directed()


def labeled_families(n):
    domain = list(itertools.combinations(range(n), 2))
    families = 0
    for g in range(1 << len(domain)):
        edges = [domain[k] for k in positions(g)]
        families += len(elements(n, edgemask(n, edges, True)))
    return families


def pointed():
    n = 3
    universe = range(1, 1 << n)
    optional = [(i, s) for i in range(n) for s in universe if s & (1 << i) and s != 1 << i]
    systems = symmetric = pairs = 0
    for code in range(1 << len(optional)):
        members = {(i, 1 << i) for i in range(n)} | {optional[j] for j in positions(code)}
        if any((i, s | t) not in members for i, s in members for j, t in members if s & (1 << j)):
            continue
        systems += 1
        opts = [{s for j, s in members if j == i} for i in range(n)]
        ambient = pack(n, [functools.reduce(int.__or__, o) for o in opts]) & ~identity(n)
        if any(bool(ambient & bit(n, x, y)) != bool(ambient & bit(n, y, x)) for x, y in optional_pairs(n)):
            continue
        symmetric += 1
        fam = [v for v in candidates(n, ambient) if all(s in opts[i] for i, s in enumerate(rows(n, v)))]
        pairs += table(n, fam)
    return systems, symmetric, pairs


def optional_pairs(n):
    return itertools.combinations(range(n), 2)


def interval(n, components, opts, lo, hi):
    total = 1
    for comp in components:
        @functools.lru_cache(None)
        def visit(pre):
            if pre == comp:
                return 1
            left = comp ^ pre
            block = left
            answer = 0
            while block:
                block_rows = [tuple(pre | (1 << i) for i in positions(block))]
                if block & (block - 1):
                    block_rows.append(tuple(pre | block for i in positions(block)))
                for new in block_rows:
                    if all(s in opts[i] and (s | lo[i]) == s and (s | hi[i]) == hi[i]
                           for i, s in zip(positions(block), new)):
                        answer += visit(pre | block)
                block = (block - 1) & left
            return answer

        total *= visit(0)
    return total


def interval_tests():
    tests = 0
    for n in range(5):
        for edges, mult in reps(n):
            m = edgemask(n, edges, True)
            opts, amb = availability(n, rows(n, m))
            comps = sorted(set(rows(n, amb | identity(n))))
            fam = elements(n, m)
            above, below = cones(fam)
            row = [rows(n, m) for m in fam]
            for i, supers in enumerate(above):
                for j in positions(supers):
                    given = interval(n, comps, opts, row[i], row[j])
                    check(given == bin(supers & below[j]).count('1'), "interval count")
                    tests += 1
    return tests


def sizes():
    expected = (1, 1, 2, 4, 11, 34)
    for n in range(6):
        label = orbits = tot = pairs = 0
        for edges, mult in reps(n):
            fam = elements(n, edgemask(n, edges, True))
            count = table(n, fam)
            orbits += 1
            label += mult
            tot += mult * len(fam)
            pairs += mult * count
        check(orbits == expected[n] and label == 1 << (n * (n - 1) // 2), "graph domain")
        check(labeled_families(n) == tot, "all labeled family sizes")
        print("n=%d labeled=%d orbits=%d labeled-elements=%d labeled-pairs=%d" % (n, label, orbits, tot, pairs))
    cycle = [(i, (i + 1) % 6) for i in range(6)]
    cross = [(i, j) for i in range(3) for j in range(3, 6)]
    prism = [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]
    tests = [("C6", cycle), ("K23", [(i, j) for i in range(2) for j in range(2, 5)]),
             ("K23+K1", [(i, j) for i in range(2) for j in range(2, 5)]), ("K33", cross),
             ("prism", prism), ("fork", [(0, 1), (0, 2), (0, 3), (1, 4), (2, 5)]),
             ("P3+P3", [(0, 1), (1, 2), (3, 4), (4, 5)])]
    for name, edges in tests:
        n = 5 if name == "K23" else 6
        fam = elements(n, edgemask(n, edges, True))
        print("%s n=%d elements=%d unordered-pairs=%d" % (name, n, len(fam), table(n, fam)))


# Only mutate computational statements. Each entry gives a token replacement on the numbered source line.
CHANGES = [
    ('n * x + y', 'n * y + x'), ('range(n)', 'range(1, n)'), ('(1 << n) - 1', '(1 << n) - 2'),
    ('i * n', 'i + n'), ('bit(n, x, y)', 'bit(n, y, x)'), ('bit(n, y, x)', 'bit(n, x, y)'),
    ('not (start & subset)', '(start & subset)'), ('adj[i] & subset', 'adj[i] | subset'),
    ('seen == subset', 'seen != subset'), ('i * n', 'i + n'), ('& ~identity(n)', '| identity(n)'),
    ('int(i == y) - int(i == x)', 'int(i == x) - int(i == y)'), ('a + b', 'a - b'),
    ('1 << vectors[w]', '1 << vectors[u]'), ('and not p & c', 'and p & c'), ('and p & c', 'and not p & c'),
    ('(a | b, c)', '(a & b, c)'), ('(plus | minus)', '(plus & minus)'), ('all(row', 'any(row'),
    ('relation | identity(n)', 'relation & ~identity(n)'), ('(z >> k)', '(z << k)'),
    ('k * n', 'k + n'), ('sources * dest', 'sources & dest'), ('1 << j', '1 << (j + 1)'),
    ('hi &= cols[i]', 'hi &= ~cols[i]'), ('lo &= ~cols[i]', 'lo &= cols[i]'),
    ('above[i] & above[j]', 'above[i] | above[j]'), ('below[i] & below[j]', 'below[i] | below[j]'),
    ('(upper & -upper).bit_length()', 'upper.bit_length()'),
    ('lower.bit_length()', '(lower & -lower).bit_length()'),
    ('family[i] | right', 'family[i] & right')]


def dispatch_mutants():
    src = pathlib.Path(__file__).read_bytes()
    lines = src.decode('ascii').splitlines()
    check(b'\r' not in src and max(map(len, lines)) <= 115, "source transport")
    switches = (['-B'] if sys.dont_write_bytecode else []) + (['-S'] if sys.flags.no_site else [])
    if sys.flags.optimize:
        switches.append('-' + 'O' * sys.flags.optimize)
    with tempfile.TemporaryDirectory() as folder:
        for idx, (old, new) in enumerate(CHANGES, 1):
            tag = '# M%02d' % idx
            selected = [i for i, line in enumerate(lines) if line.endswith(tag)]
            check(len(selected) == 1, "mutation site")
            i = selected[0]
            check(lines[i].count(old) == 1, "physical replacement")
            edit = lines[:]
            edit[i] = edit[i].replace(old, new)
            check(sum(x != y for x, y in zip(edit, lines)) == 1, "physical delta")
            file = pathlib.Path(folder).joinpath('mutant_%02d.py' % idx)
            file.write_bytes(('\n'.join(edit) + '\n').encode('ascii'))
            cmd = [sys.executable] + switches + [str(file), '--smoke']
            p = subprocess.run(cmd, capture_output=True, timeout=90)
            check(p.returncode == 7 and p.stdout.startswith(b'REJECT ') and not p.stderr, 'mutant %02d' % idx)
    print("physical mathematical single-line mutants killed: %d/%d" % (len(CHANGES), len(CHANGES)))


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    try:
        smoke()
        if sys.argv[1:] != ['--smoke']:
            sizes()
            print("Pointed n=3 (all, symmetric, tested pairs):", pointed())
            print("Interval recurrence tests n<=4 (orbits):", interval_tests())
            print("P4 meets, path then complete:", p4())
            print("directed diamond count and minimal uppers:", directed())
            dispatch_mutants()
        print("PASS")
    except Mismatch as e:
        print("REJECT", str(e))
        return 7
    return 0


if __name__ == '__main__':
    sys.exit(main())
