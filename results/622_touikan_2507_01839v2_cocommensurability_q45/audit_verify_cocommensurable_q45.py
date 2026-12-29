"""Independent finite checks for the dihedral extension referee report. No network."""
import itertools as it
import subprocess
import sys
import tempfile
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


def need(ok, label):
    if not ok:
        raise ArithmeticError(label)


def compose(a, b):
    return tuple(a[i] for i in b)


def order(p):
    eye = tuple(range(len(p)))
    t = eye
    for k in range(1, 25):
        t = compose(p, t)  # M01
        if t == eye:
            return k
    raise ArithmeticError("permutation order")


def models():
    rose = ((0, 0), (0, 0))  # M02
    bar = ((0, 0), (0, 1), (1, 1))  # M03
    theta = ((0, 1), (0, 1), (0, 1))  # M04
    return (rose, bar, theta)


def census():
    # For a single vertex all edges are loops, for two count loops at each and cross edges.
    roots = {((0, 0),) * t for t in range(5) if 2 * t >= 3 and t - 1 + 1 == 2}
    for a, b, c in it.product(range(5), repeat=3):
        if c and a + b + c == 3 and min(2 * a + c, 2 * b + c) >= 3:
            roots.add(((0, 0),) * a + ((0, 1),) * c + ((1, 1),) * b)
    need(len(roots) == 3 and roots == set(models()), "rank-two core census")


def automorphisms(edges):
    tail = tuple(v for e in edges for v in e)
    n = len(tail)
    vertices = tuple(sorted(set(tail)))
    result = {}
    for p in it.permutations(range(n)):
        if not all(p[d ^ 1] == (p[d] ^ 1) for d in range(n)):  # M05
            continue
        vmap = tuple(tail[p[tail.index(v)]] for v in vertices)
        if len(set(vmap)) == len(vertices) and all(tail[p[d]] == vmap[tail[d]] for d in range(n)):
            result[p] = vmap
    return result


def chains(i):
    if i == 0:
        return ((1, 0), (0, 1)), (0, 1)  # M06
    if i == 1:
        return ((1, 0, 0), (0, 0, 1)), (0, 2)  # M07
    return ((1, 0, -1), (0, 1, -1)), (0, 1)  # M08


def boundaries(edges, v):
    return tuple(sum(k * (int(b == w) - int(a == w)) for (a, b), k in zip(edges, v))
                 for w in sorted({x for e in edges for x in e}))


def matrix(p, cs, piv):
    columns = []
    for v in cs:
        w = [0] * len(v)
        for j, k in enumerate(v):
            f = p[2 * j]  # M09
            w[f // 2] += k * (1 - 2 * (f % 2))  # M10
        a, b = (w[t] for t in piv)
        need(all(w[t] == a * cs[0][t] + b * cs[1][t] for t in range(len(w))), "integral coordinates")
        columns.append((a, b))
    return (columns[0][0], columns[1][0], columns[0][1], columns[1][1])  # M11


def mm(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h  # M12


def graph_checks():
    census()
    matgroups = []
    groups = []
    for i, edges in enumerate(models()):
        g = automorphisms(edges)
        need(len(g) == (8, 8, 12)[i], "dart automorphism order")
        cs, piv = chains(i)
        for j, v in enumerate(cs):
            need(not any(boundaries(edges, v)) and v[piv[j]] == 1 and v[piv[1 - j]] == 0, "primitive basis")
        matrices = {k: matrix(k, cs, piv) for k in g}
        mats = set(matrices.values())
        need(len(mats) == len(g), "H1 faithful")
        for p in g:
            a, b, c, d = matrices[p]
            need(abs(a * d - b * c) == 1, "unimodular")
            for q in g:
                need(matrices[compose(p, q)] == mm(matrices[p], matrices[q]), "H1 functor")
        matgroups.append(mats)
        groups.append(g)
    need(matgroups[0] == matgroups[1] and len(matgroups[0] & matgroups[2]) == 4, "marked factors")
    g = groups[2]
    sixes = [p for p in g if order(p) == 6]  # M13
    need(len(sixes) == 2, "theta 6-torsion")
    for p in sixes:
        need(all(t != v for v, t in enumerate(g[p])), "no fixed vertex")
        need(all(p[2 * j] // 2 != j for j in range(3)), "no fixed edge including interior")
    vstab = [p for p in g if g[p][0] == 0]  # M14
    estab = [p for p in g if p[0] // 2 == 0]  # M15
    need(sorted(map(order, vstab)) == [1, 2, 2, 2, 3, 3], "S3 at vertex")
    need(sorted(map(order, estab)) == [1, 2, 2, 2], "four at midpoint")
    return groups


def red(w):
    out = []
    for t in w:
        if out and out[-1] == -t:  # M16
            out.pop()
        else:
            out.append(t)
    return tuple(out)


def inv(w):
    return tuple(-t for t in reversed(w))  # M17


def apply(mapping, w):
    return red(y for t in w for y in (mapping[t - 1] if t > 0 else inv(mapping[-t - 1])))


def conj(z, w):
    return red(z + w + inv(z))  # M18


def word_checks(g):
    edges = models()[1]
    # Based at vertex 0, cross the bridge to loop b and return along the opposite dart.
    a = (0,)
    b = (2, 4, 3)  # M19
    tail = tuple(v for e in edges for v in e)

    def to_word(ds):
        w = []
        v = 0
        for d in ds:
            need(tail[d] == v, "continuous based walk")
            v = tail[d ^ 1]
            if d // 2 != 1:
                letter = 1 if d // 2 == 0 else 2
                w.append(letter if d % 2 == 0 else -letter)
        need(v == 0, "closed walk")
        return red(w)

    flip = (0, 1, 2, 3, 5, 4)  # M20
    need(flip in g and order(flip) == 2, "barbell u is an involution")
    mapping = tuple(to_word(tuple(flip[d] for d in ds)) for ds in (a, b))
    need(mapping == ((1,), (-2,)), "u on free generators")
    need(inv((1, 2)) == (-2, -1) and red((1, 2, -2, -1)) == (), "word algebra")
    for w in it.product((1, -1, 2, -2), repeat=4):
        need(apply(mapping, apply(mapping, w)) == red(w), "u squared")
        for z in ((1,), (2,)):
            ux = z if z == (1,) else (-2,)
            need(apply(mapping, conj(z, w)) == conj(ux, apply(mapping, w)), "inner conjugacy")
    need(conj((1,), (2,)) == (1, 2, -1) and red((2, 2)) != (), "inner action and b squared")


def dn(n):
    return tuple(it.product(range(n), range(2)))  # M21


def dm(n, x, y):
    a, t = x
    b, u = y
    return ((a + (1 - 2 * t) * b) % n, t ^ u)  # M22


def square_swap(x):
    # r rotates the square by a quarter-turn; s interchanges the two coordinates.
    return (0, x[1])  # M23


def finite_checks(theta):
    d4, d6 = dn(4), dn(6)
    one = (0, 0)
    for n, d in ((4, d4), (6, d6)):
        need(len(d) == 2 * n, "dihedral size")
        r, s = (1, 0), (0, 1)
        need(dm(n, dm(n, s, r), s) == (n - 1, 0), "reflection conjugates rotation")
        need(all(dm(n, dm(n, x, y), z) == dm(n, x, dm(n, y, z)) for x, y, z in it.product(d, repeat=3)),
             "dihedral group law")
    g = set(it.product(d4, d6))
    graph = {(square_swap(x), x) for x in d6}  # M24
    flat = {(x, one) for x in d4}  # M25

    def prod(x, y):
        return dm(4, x[0], y[0]), dm(6, x[1], y[1])  # M26

    need(len(g) == 96 and len(graph) == 12 and len(flat) == 8, "finite quotient sizes")
    need({x for x, y in graph} == {one, (0, 1)}, "rotation trivial, reflection swap")
    for sub, idx in ((graph, 8), (flat, 12)):
        cosets = {frozenset(prod(x, y) for y in sub) for x in g}  # M27
        need(all(prod(x, y) in sub for x, y in it.product(sub, repeat=2)), "subgroup closure")
        need(set.union(set(), *cosets) == g and len(cosets) == idx, "coset partition")
    # Test every graph subgroup arising from a D6-to-D4 homomorphism, not just the sample.
    def power(x, k):
        y = one
        for _ in range(k):
            y = dm(4, y, x)
        return y

    count = 0
    for rot, ref in it.product(d4, repeat=2):
        if power(rot, 6) != one or power(ref, 2) != one or dm(4, dm(4, ref, rot), ref) != power(rot, 5):
            continue
        alpha = {x: dm(4, power(rot, x[0]), power(ref, x[1])) for x in d6}
        need(all(alpha[dm(6, x, y)] == dm(4, alpha[x], alpha[y]) for x, y in it.product(d6, repeat=2)),
             "presentation extends to homomorphism")
        sub = {(v, x) for x, v in alpha.items()}
        need(len({frozenset(prod(t, z) for z in sub) for t in g}) == 8, "index for every homomorphism")
        count += 1
    need(count == 28, "D6 to D4 homomorphisms")
    # r=(012), s=(12) on labels 0,1,2; sign-zero darts always start at vertex 0.
    def action(x):
        k, flip = x
        return tuple(2 * ((k + (1 - 2 * flip) * (d // 2)) % 3) + d % 2 for d in range(6))  # M28

    images = {x: action(x) for x in d6}
    need(all(p in theta and theta[p] == (0, 1) for p in images.values()), "based theta lift")
    need(len(set(images.values())) == 6, "image S3")
    need({x for x in d6 if order(images[x]) == 1} == {one, (3, 0)}, "kernel C2")
    need(all(images[dm(6, x, y)] == compose(images[x], images[y]) for x, y in it.product(d6, repeat=2)),
         "theta homomorphism")
    rmat = matrix(images[(1, 0)], *chains(2))
    need(rmat == (-1, -1, 1, 0), "theta rotate H1")
    need(mm(rmat, mm(rmat, rmat)) == (1, 0, 0, 1), "order 3 on H1")


def nbr(w, x):
    return w[:-1] if w and w[-1] == x else w + (x,)  # M29


def labels(k):
    return [x for x in it.product(range(3), repeat=k) if all(a != b for a, b in zip(x, x[1:]))]  # M30


def relabel(p, path):
    return tuple(p[c] for c in path)  # M31


def tree_checks():
    # Vertices of the Cayley tree of C2*C2*C2 are reduced words on three involutions.
    # Translations move the initial vertex to the root; its stabilizer permutes colors.
    sizes = []
    for s in (1, 2):
        perms = ((0, 1, 2), (1, 2, 0), (2, 0, 1)) if s == 1 else tuple(it.permutations(range(3)))
        paths, longer = labels(s), labels(s + 1)
        need(len(longer) == 3 * 2 ** s and len(paths) * 2 == len(longer), "path counts")
        need({relabel(p, paths[0]) for p in perms} == set(paths), "maximal s reached")
        need({relabel(p, longer[0]) for p in perms} != set(longer), "not s+1 transitive")
        # Add C2 acting trivially: nontrivial stabilizer elements must not be read as faithful.
        for path in paths:
            ineffective = [(p, k) for p in perms for k in (0, 1) if relabel(p, path) == path]
            need(len(ineffective) == 2 and {k for p, k in ineffective} == {0, 1}, "ineffective kernel")
            extensions = [path + (c,) for c in range(3) if c != path[-1]]  # M32
            stab = [p for p in perms if relabel(p, path) == path]
            need(len(extensions) == 2 and all(relabel(p, y) == y for p in stab for y in extensions),
                 "forward continuations separately fixed")
        depth = 5
        arms = [[tuple((j + i) % 2 for i in range(k)) for k in range(1, depth + s + 1)] for j in (0, 1)]
        line = list(reversed(arms[0])) + [()] + arms[1]  # M33
        need(all(any(nbr(v, c) == w for c in range(3)) for v, w in zip(line, line[1:])), "sample axis")
        ball = {w for k in range(depth + 1) for w in labels(k)}
        # Left multiplication by the involution '0' inverts the edge ()--(0).
        def left0(w):
            return w[1:] if w and w[0] == 0 else (0,) + w

        need(left0(()) == (0,) and left0((0,)) == (), "edge inversion is allowed")
        need(all(left0(nbr(w, c)) == nbr(left0(w), c) for w in ball for c in range(3)), "left action")
        # Outside the discrete setting, interchange two subbranches off the axis.
        def twist(w):
            return (2,) + relabel((1, 0, 2), w[1:]) if w[:1] == (2,) else w

        need(all(twist(w) == w for w in line) and twist((2, 0)) != (2, 0), "nontrivial line fixer")
        need(set(map(twist, ball)) == ball, "branch flip bijection")
        need(all(twist(w) in {nbr(twist(v), c) for c in range(3)} for w in ball for v in [w[:-1]] if w),
             "branch flip adjacency")
        off = 0
        steps = 0
        for w in ball:
            if w in line:
                continue
            off += 1
            anchor = w
            while anchor not in line:
                anchor = anchor[:-1]
            i = line.index(anchor)
            fixed = line[i - s:i + 1]  # M34
            for k in range(len(anchor) + 1, len(w) + 1):
                dest = w[:k]  # M35
                need(len(fixed) == s + 1, "terminal path has s edges")
                nexts = {nbr(fixed[-1], c) for c in range(3)} - {fixed[-2]}  # M36
                need(len(fixed) == s + 1 and len(nexts) == 2 and dest in nexts, "sliding path and branch")
                fixed = fixed[1:] + [dest]  # M37
                steps += 1
            need(fixed[-1] == w, "propagation reaches target")
        need(len(ball) == 94 and off == 83 and steps == 273, "ball census")
        sizes.append((s, off, steps))
    return sizes


def core():
    groups = graph_checks()
    word_checks(groups[1])
    finite_checks(groups[2])
    vals = tree_checks()
    return "PASS graphs=8,8,12 H1=faithful theta_order6=2 fixed=0 indices=8,12 tree=" + repr(vals)


# Replace one mathematical source expression on each differently labeled line.
CHANGES = [
    ("p, t", "t, t"), ("(0, 0), (0, 0)", "(0, 0), (0, 1)"),
    ("(0, 1), (1, 1)", "(0, 0), (1, 1)"), ("(0, 1), (0, 1), (0, 1)", "(0, 1), (0, 1), (0, 0)"),
    ("(p[d] ^ 1)", "p[d]"), ("(0, 1)),", "(1, 1)),"),
    ("(0, 0, 1)", "(0, 1, 1)"), ("(1, 0, -1)", "(1, 0, 1)"), ("p[2 * j]", "p[2 * j + 1]"),
    ("1 - 2", "1 + 2"), ("columns[1][0]", "columns[0][1]"), ("b * g", "b * h"),
    ("== 6", "== 3"), ("== 0", "== 1"), ("// 2 == 0", "== 0"),
    ("== -t", "== t"), ("reversed(w)", "w"), ("inv(z)", "z"), ("2, 4, 3", "2, 5, 3"),
    ("5, 4", "4, 5"), ("range(2)", "range(1)"), ("1 - 2", "1 + 2"), ("0, x[1]", "0, 0"),
    ("square_swap(x)", "one"), ("x, one", "one, one"), ("x[1], y[1]", "y[1], y[1]"),
    ("prod(x, y)", "prod(x, x)"), ("1 - 2", "1 + 2"), ("== x", "!= x"), ("a != b", "a == b"),
    ("p[c]", "c"), ("c != path[-1]", "c == path[-1]"), ("reversed(arms[0])", "arms[0]"),
    ("i - s:i + 1", "i - s:i"), ("w[:k]", "w[:k - 1]"), ("fixed[-2]", "fixed[-1]"),
    ("fixed[1:]", "fixed[:-1]"),
]


def mutate():
    src = Path(__file__).read_bytes().decode("ascii").splitlines(keepends=True)
    seen = set()
    with tempfile.TemporaryDirectory() as root:
        for j, (old, new) in enumerate(CHANGES, 1):
            tag = "# M%02d\n" % j
            which = [i for i, row in enumerate(src) if row.endswith(tag)]
            need(len(which) == 1 and which[0] not in seen, "distinct marker")
            i = which[0]
            seen.add(i)
            need(src[i].count(old) == 1 and old != new, "unique single-line edit")
            edited = src.copy()
            edited[i] = src[i].replace(old, new)
            dest = Path(root, "mutated_%02d.py" % j)
            dest.write_bytes("".join(edited).encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            p = subprocess.run([sys.executable] + flags + [str(dest)], capture_output=True, timeout=15)
            if p.returncode != 17 or not p.stdout.startswith(b"FAIL math: ") or p.stderr:
                raise RuntimeError("undetected or invalid mutant %02d: %r %r" % (j, p.stdout, p.stderr))
    return "MUTATIONS killed=%d distinct_lines=%d" % (len(CHANGES), len(seen))


if __name__ == "__main__":
    try:
        print(core())
        if sys.argv[1:] == ["--mutate"]:
            print(mutate())
        elif sys.argv[1:]:
            raise ValueError("unknown arguments")
    except ArithmeticError as err:
        print("FAIL math:", err)
        sys.exit(17)
