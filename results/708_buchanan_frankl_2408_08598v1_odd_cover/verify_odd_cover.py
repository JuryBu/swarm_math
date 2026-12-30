"""Exact certificate for a grid graph and a triangle. No external modules."""
import itertools
import pathlib
import subprocess
import sys
import tempfile


class Gate(Exception):
    pass


def check(actual, expected, name):
    if actual != expected:
        raise Gate(name)


def weight(x):
    return bin(x).count("1")  # M01


def rank(rows):
    pivots = {}
    for x in rows:  # M02
        while x:
            p = x.bit_length() - 1
            if p not in pivots:
                pivots[p] = x
                break
            x ^= pivots[p]  # M03
    return len(pivots)  # M04


def matrix(n, edge):
    return [sum(int(edge(i, j)) << j for j in range(n)) for i in range(n)]  # M05


def grid_edge(i, j):
    return i // 3 != j // 3 and i % 3 != j % 3  # M06


def union_edge(i, j):
    if max(i, j) < 9:
        return grid_edge(i, j)
    return min(i, j) >= 9 and i != j  # M07


def cycle_edge(i, j, n):
    return (i - j) % n in (1, n - 1)  # M08


def legal_words(k):
    return list(itertools.product(range(3), repeat=k))  # M09


def pair(a, b):
    return sum(x != y and x != 0 and y != 0 for x, y in zip(a, b)) % 2  # M10


def grid_words():
    words = []
    for r in range(3):
        for i in range(3):
            words.append(tuple(1 if j == i and r != 1 else 2 if j != i and r != 0 else 0 for j in range(3)))
    return words


def gram(words):
    return matrix(len(words), lambda i, j: pair(words[i], words[j]))  # M11


def bitset(indices):
    return sum(1 << i for i in indices)  # M12


def lines():
    row = [bitset(3 * i + j for j in range(3)) for i in range(3)]  # M13
    col = [bitset(3 * j + i for j in range(3)) for i in range(3)]  # M14
    return row + col


def parity_checks(a, mask):
    return [weight(r & mask) % 2 for r in a]  # M15


def internal_parity(a, mask):
    return sum(weight(row & mask) for i, row in enumerate(a) if mask >> i & 1) // 2 % 2  # M16


def quad(z):
    return weight(z[0] & z[1]) % 2  # M17


def polar(x, y):
    return (weight(x[0] & y[1]) + weight(x[1] & y[0])) % 2  # M18


def split(word):
    return tuple(bitset(i for i, s in enumerate(word) if s == j) for j in (1, 2))  # M19


def add(x, y):
    return x[0] ^ y[0], x[1] ^ y[1]  # M20


def residue_words(words, mask):
    z = (0, 0)
    for i, w in enumerate(words):
        if mask >> i & 1:
            z = add(z, split(w))
    return z


def bits(v):
    while v:
        bit = v & -v
        yield bit.bit_length() - 1
        v -= bit


def grid_search(adj, allowed):
    order = (0, 4, 8, 5, 7, 1, 3, 2, 6)
    depth = [0] * 10

    def descend(s, pools):
        depth[s] += 1
        if s == 9:
            return True
        v = order[s]
        for i in bits(pools[s]):
            rem = pools[:]
            for j, u in enumerate(order[s + 1:], s + 1):
                edge = grid_edge(v, u)
                rem[j] &= adj[i] if edge else ~(adj[i] | (1 << i))  # M21
                if rem[j] == 0:
                    break
            else:
                if descend(s + 1, rem):
                    return True
        return False
    found = descend(0, [allowed] * 9)
    return found, depth


def certify():
    g = matrix(9, grid_edge)
    h = matrix(3, lambda i, j: i != j)
    gh = matrix(12, union_edge)
    check(weight(4080), 8, "weight")
    check(rank([6, 5]), 2, "distinct directions")
    check(rank([2]), 1, "single direction")
    check(rank([1, 2, 3, 0, 4, 7]), 3, "elimination")
    check(matrix(2, lambda i, j: i == j), [1, 2], "row order")
    check(tuple(map(rank, (g, h, gh))), (4, 2, 6), "three ranks")
    check(tuple(sum(map(weight, a)) // 2 for a in (g, h, gh)), (18, 3, 21), "edge totals")
    check(len(set(gh)), 12, "no repeated open neighborhoods")
    check(rank(matrix(5, lambda i, j: cycle_edge(i, j, 5))), 4, "cycle rank")
    check(cycle_edge(0, 0, 5), False, "cycle diagonal")
    for n in range(3, 24, 2):
        c = matrix(n, lambda i, j: cycle_edge(i, j, n))
        check((rank(c), list(map(weight, c))), (n - 1, [2] * n), "odd cycle")
    gw = grid_words()
    hw = [(1, 0), (2, 1), (2, 2)]
    both = [w + (0, 0) for w in gw] + [(0, 0, 0) + w for w in hw]
    check((gram(gw), gram(hw), gram(both)), (g, h, gh), "three covers")
    check((len(set(gw)), len(legal_words(4))), (9, 81), "word counts")
    check(pair((1, 1), (2, 2)), 0, "cross cancellation")
    check(bitset([0, 3, 5]), 41, "bit coordinates")
    masks = lines()
    check(masks, [7, 56, 448, 73, 146, 292], "grid line masks")
    check(parity_checks([3, 4, 7], 5), [1, 1, 0], "binary checks")
    code = [i for i in range(1, 512) if not any(parity_checks(masks, i))]  # M22
    check(sorted(map(weight, code)), [4] * 9 + [6] * 6, "cycle code")
    check(sum(not (a & b) for a in code for b in code), 0, "intersecting supports")
    r = bitset([9, 10, 11])
    for mask in masks + [r]:
        check(parity_checks(gh, mask), [0] * 12, "adjacency kernel")
        check(internal_parity(gh, mask), int(mask == r), "opposite types")
        z = residue_words(both, mask)
        check(quad(z), int(mask == r), "quadratic value")
        check([polar(z, split(w)) for w in both], [0] * 12, "radical membership")
    check(quad((7, 6)), 0, "quadratic parity")
    check(polar((3, 4), (4, 2)), 0, "polar cancellation")
    check(split((0, 1, 2, 1)), (10, 4), "two shores")
    check(add((3, 4), (5, 1)), (6, 5), "row addition")
    for x in itertools.product(range(4), repeat=2):
        for y in itertools.product(range(4), repeat=2):
            check(quad(add(x, y)), quad(x) ^ quad(y) ^ polar(x, y), "polarization")
    # Independent checks on the two-triangle comparison example.
    double = []
    for r in range(2):
        for i in range(3):
            double.append(tuple(1 if i == j else 2 if (j < i if r == 0 else j > i) else 0 for j in range(3)))
    dh = matrix(6, lambda i, j: i != j and i // 3 == j // 3)
    check((gram(double), rank(dh)), (dh, 4), "three blocks for two triangles")
    univ = gram(legal_words(2))
    tri = [t for t in itertools.combinations(range(9), 3) if all(univ[a] >> b & 1
                                                                 for a, b in itertools.combinations(t, 2))]
    count = sum(not set(t).intersection(h) and all(not (univ[a] >> b & 1) for a in t for b in h)
                for t, h in itertools.combinations(tri, 2))
    check((bool(tri), count), (True, 0), "two-block triangle union exclusion")
    # Maximum radical dimensions for rank six in dimension eight.
    possible = [d for d in range(7) if 6 + d <= 8 - d]  # M23
    check(possible, [0, 1], "radical codimension")
    check(grid_search(g, 511)[0], True, "positive embedding")
    small = gram(legal_words(2))
    check(grid_search(small, 511)[0], False, "two coordinates insufficient")
    adj = gram(legal_words(4))
    n = len(adj)
    universe = (1 << n) - 1
    totals = [0] * 10
    triples = 0
    for a, b in itertools.combinations(range(n), 2):
        if not (adj[a] >> b) & 1:
            continue
        higher = (adj[a] & adj[b]) & (-2 << b)  # M24
        for c in bits(higher):
            triples += 1
            allowed = universe & ~(adj[a] | adj[b] | adj[c] | bitset((a, b, c)))  # M25
            found, depth = grid_search(adj, allowed)
            check(found, False, "four-coordinate exclusion")
            totals = list(map(sum, zip(totals, depth)))
    check(triples, 7768, "all unordered triangles")
    check(totals, [7768, 67648, 263616, 354624, 0, 0, 0, 0, 0, 0], "exhaustive search tree")
    return sum(totals)


def changes():
    return [
        ('"1"', '"0"'), ('in rows:', 'in rows[1:]:'), ('x ^= pivots[p]', 'x = 0'),
        ('len(pivots)', 'len(pivots)+1'),
        ('<< j', '<< i'), (' and ', ' or '), ('>= 9', '> 9'), ('(1, n - 1)', '(0, n - 1)'),
        ('range(3)', 'range(2)'), ('% 2', '% 3'), ('words[j]', 'words[i]'), ('1 << i', '2 << i'),
        ('3 * i + j', '3 * j + i'), ('3 * j + i', '3 * i + j'), ('r & mask', 'r | mask'), ('// 2', '// 3'),
        ('z[0] & z[1]', 'z[0] | z[1]'), ('x[0] & y[1]', 'x[0] & y[0]'), ('(1, 2)', '(2, 1)'),
        ('x[1] ^ y[1]', 'x[1] | y[1]'), ('if edge else', 'if not edge else'), ('range(1, 512)', 'range(1, 100)'),
        ('8 - d', '8 + d'), ('adj[a] & adj[b]', 'adj[a] ^ adj[b]'), ('adj[a] | adj[b]', 'adj[a] & adj[b]'),
    ]


def mutate():
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    flags = []
    if sys.flags.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    flags.extend(["-O"] * sys.flags.optimize)
    sig = "%d,%d,%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    with tempfile.TemporaryDirectory(prefix="odd-grid-check-") as wd:
        for i, (old, new) in enumerate(changes(), 1):
            marker = "# M%02d" % i
            line, = [s for s in src.splitlines() if s.endswith(marker)]
            check(line.count(old), 1, "single edit target")
            changed = src.replace(line, line.replace(old, new))
            check(len([1 for a, b in zip(src.splitlines(), changed.splitlines()) if a != b]), 1, "one line")
            file = pathlib.Path(wd).joinpath("case%02d.py" % i)
            file.write_bytes(changed.encode("ascii"))
            result = subprocess.run([sys.executable, *flags, str(file), "--child", sig], capture_output=True)
            check((result.returncode, result.stderr), (42, b""), "mathematical rejection " + str(i))
            check(result.stdout.startswith(b"REJECT: "), True, "rejection channel")
    print("physical single-line mathematical mutations rejected: %d" % len(changes()))


def main():
    for s in (sys.stdout, sys.stderr):
        s.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:2] == ["--child"]:
        actual = "%d,%d,%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if sys.argv[2:] != [actual]:
            return 43
    try:
        nodes = certify()
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        print("ranks 4 2 6; exact odd cover numbers 3 2 5")
        print("7768 triangle images; %d grid search nodes; zero four-coordinate covers" % nodes)
    except Gate as exc:
        print("REJECT: " + str(exc))
        return 42
    return 0


if __name__ == "__main__":
    sys.exit(main())
