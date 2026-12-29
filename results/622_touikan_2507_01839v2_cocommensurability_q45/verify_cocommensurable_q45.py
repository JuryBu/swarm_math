"""Finite certificates for rank-two cores, dihedral actions, and the two split examples."""
import itertools as it
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Rejected(Exception):
    pass


def need(ok, label):
    if not ok:
        raise Rejected(label)


def autos(n, es):
    # A dart 2*i follows the given orientation; its reverse is obtained by xor with 1.
    for p in it.permutations(range(n)):
        for q in it.permutations(range(len(es))):
            for flip in it.product(range(2), repeat=len(es)):
                dart = tuple(2 * q[i] + (d ^ flip[i]) for i in range(len(es)) for d in range(2))
                if all(p[v] == es[q[i]][j ^ flip[i]] for i, edge in enumerate(es) for j, v in enumerate(edge)):
                    yield p, dart


def compose(a, b):
    return tuple(a[i] for i in b)


def order(p):
    z = tuple(range(len(p)))
    need(set(z) == set(p), "not-permutation")
    v = p
    t = 1
    while v != z:
        v = compose(v, p)
        t += 1
    return t


def act(h, v):
    z = [0] * len(v)
    for i, x in enumerate(v):
        d = h[2 * i]
        z[d // 2] += (1 - 2 * (d % 2)) * x
    return tuple(z)


def profile(n, edges, b):
    need(all(0 <= i < n for e in edges for i in e), "bad-endpoint")
    basis = tuple(b)
    aa = list(autos(n, edges))
    need(aa, "no-automorphism")
    # Check the chosen integral cycles: each has zero incidence boundary.
    for v in basis:
        net = [0] * n
        for k, (x, y) in enumerate(edges):
            net[x] -= v[k]
            net[y] += v[k]
        need(not any(net), "cycle")
    # A unimodular coordinate minor and the cycle rank give an integral basis.
    minors = [basis[0][i] * basis[1][j] - basis[0][j] * basis[1][i]
              for i, j in it.combinations(range(len(edges)), 2)]
    need(1 in map(abs, minors), "primitive")
    need(len(edges) - n + 1 == len(basis), "rank")
    mats = {tuple(act(h, v) for v in basis) for _, h in aa}
    d = next(iter(aa))[1]
    darts = list(range(len(d)))
    def stabilizes_edge(h, a):
        return h[2 * a] // 2 == a
    flags = {h[0] for _, h in aa}
    vo = tuple(sum(p[i] == i for p, _ in aa) for i in range(n))
    mo = tuple(sum(stabilizes_edge(h, i) for _, h in aa) for i in range(len(edges)))
    orders = [order(h) for _, h in aa]
    globally_fixed = any(k == len(aa) for k in vo + mo)
    fixed6 = [h for p, h in aa if order(h) == 6 and
              (any(p[i] == i for i in range(n)) or any(stabilizes_edge(h, i) for i in range(len(edges))))]
    # The stat for fixed6 includes every possible fixed point on an edge.
    return aa, (len(aa), len(mats), vo, mo, sorted(set(orders)), globally_fixed, len(fixed6), len(flags))


def dihedral(n):
    return tuple((a, b) for a in range(n) for b in range(2))


def mul(n, x, y):
    a, b = x
    c, d = y
    return (a + (1 - 2 * b) * c) % n, b ^ d


def cycle_orders(n, g):
    return sorted(order(tuple(g.index(mul(n, x, y)) for y in g)) for x in g)


def run():
    rose = ((0, 0), (0, 0))
    theta = ((0, 1), (0, 1), (0, 1))
    bar = ((0, 0), (0, 1), (1, 1))
    candidates = []
    for n in (1, 2):
        possible = list(it.combinations_with_replacement(range(n), 2))
        for es in it.combinations_with_replacement(possible, n + 1):
            ds = [sum(e.count(i) for e in es) for i in range(n)]
            if min(ds) >= 3 and (n == 1 or (0, 1) in es):
                candidates.append(es)
    need(set(candidates) == {rose, theta, bar}, "core-list")
    gr, r = profile(1, rose, ((1, 0), (0, 1)))
    gt, t = profile(2, theta, ((1, -1, 0), (0, 1, -1)))
    gb, b = profile(2, bar, ((1, 0, 0), (0, 0, 1)))
    need(r[0] == 8, "rose-order")
    need(r[1] == 8, "rose-homology")
    need(r[2] == (8,), "rose-vertices")
    need(r[3] == (4, 4), "rose-midpoints")
    need(r[4] == [1, 2, 4], "rose-orders")
    need(r[5] is True, "rose-split")
    need(r[6] == 0, "rose-order6")
    need(r[7] == 4, "rose-arcs")
    need(t[0] == 12, "theta-order")
    need(t[1] == 12, "theta-homology")
    need(t[2] == (6, 6), "theta-vertices")
    need(t[3] == (4, 4, 4), "theta-midpoints")
    need(t[4] == [1, 2, 3, 6], "theta-orders")
    need(t[5] is False, "theta-nonsplit")
    need(t[6] == 0, "theta-order6")
    need(t[7] == 6, "theta-arcs")
    need(b[0] == 8, "bar-order")
    need(b[1] == 8, "bar-homology")
    need(b[2] == (4, 4), "bar-vertices")
    need(b[3] == (4, 8, 4), "bar-midpoints")
    need(b[4] == [1, 2, 4], "bar-orders")
    need(b[5] is True, "bar-split")
    need(b[6] == 0, "bar-order6")
    need(b[7] == 4, "bar-loop-arcs")
    fixed_edges = {h[2] // 2 for _, h in gb}
    need(fixed_edges == {1}, "bar-bridge")
    edge_flips = {h[2] for _, h in gb}
    need(edge_flips == {2, 3}, "bar-swap")
    signed_flip = [h for _, h in gr if h[0] == 0 and h[2] == 3]
    need(len(signed_flip) == 1, "commuting-witness")
    need(act(signed_flip[0], (0, 1)) == (0, -1), "invert-free-generator")
    need(order(signed_flip[0]) == 2, "witness-order")
    gt3 = [(p, h) for p, h in gt if order(h) == 3]
    need(len(gt3) == 2, "theta-rotations")
    need(all(p == (0, 1) for p, _ in gt3), "rotation-fixes-vertices")
    need(all(len({h[i], h[h[i]], i}) == 3 for _, h in gt3 for i in range(6)), "rotation-cycles")
    ff = [h for p, h in gt if p == (0, 1)]
    need(len(ff) == 6, "based-theta")
    d4, d6 = dihedral(4), dihedral(6)
    need(cycle_orders(4, d4) == [1] + [2] * 5 + [4] * 2, "dihedral4-orders")
    need(cycle_orders(6, d6) == [1] + [2] * 7 + [3] * 2 + [6] * 2, "dihedral6-orders")
    # Identify graph symmetries by their two signed coordinate images on homology.
    bar_mats = {tuple((act(h, v)[0], act(h, v)[2]) for v in [(1, 0, 0), (0, 0, 1)]) for _, h in gb}
    rose_mats = {tuple(act(h, v) for v in [(1, 0), (0, 1)]) for _, h in gr}
    need(bar_mats == rose_mats, "same-square-image")
    # Compare the concrete dihedral products with the full dart permutations.
    def square(k):
        a, b = k
        perm = (2, 3, 0, 1) if b else (0, 1, 2, 3)
        for _ in range(a):
            perm = compose((2, 3, 1, 0), perm)
        return perm
    def hexagon(k):
        a, b = k
        return tuple(2 * (((1 - 2 * b) * (d // 2) + a) % 3) + ((d % 2) ^ (a % 2)) for d in range(6))
    for n, gg, action, graph in [(4, d4, square, gr), (6, d6, hexagon, gt)]:
        need({action(k) for k in gg} == {h for _, h in graph}, "full-action")
        need(all(action(mul(n, x, y)) == compose(action(x), action(y)) for x in gg for y in gg), "law")
    # For the theta basis (e0-e1,e1-e2), coordinates of cycle c are (c0,-c2).
    hex_mats = {tuple((act(h, v)[0], -act(h, v)[2]) for v in [(1, -1, 0), (0, 1, -1)]) for _, h in gt}
    shared = rose_mats & hex_mats
    need(len(shared) == 4, "amalgam-order")
    need(all(compose(p, p) == (0, 1, 2, 3) for p in [square((2, 0)), square((0, 1))]), "klein")
    def in_symmetric(k):
        a, b = k
        return tuple(((1 - 2 * b) * x + a) % 3 for x in range(3))
    perms = {in_symmetric(k) for k in d6}
    need(len(perms) == 6, "theta-quotient")
    need(sum(in_symmetric(k) == (0, 1, 2) for k in d6) == 2, "theta-kernel")
    need(all(in_symmetric(mul(6, k, j)) == compose(in_symmetric(k), in_symmetric(j))
             for k in d6 for j in d6), "S3-action")
    # Finite cosets modulo the common free kernel, giving exact indices upstairs.
    pos = lambda k: (0, k[1])
    ambient = set(it.product(d4, d6))
    left = {(g, (0, 0)) for g in d4}
    right = {(pos(k), k) for k in d6}
    def mult(v, w):
        return mul(4, v[0], w[0]), mul(6, v[1], w[1])
    for cols, index in [(left, 12), (right, 8)]:
        need(all(mult(x, y) in cols for x in cols for y in cols), "subgroup")
        cosets = {frozenset(mult(x, a) for a in cols) for x in ambient}
        need(len(cosets) == index and set.union(*(set(c) for c in cosets)) == ambient, "cosets")
    need(len(ambient) == 96, "ambient")
    need(len(left & right) == 1, "diagonal-intersection")
    need(len({pos(k) for k in d6}) == 2, "positive-image")
    # Model directed arcs at a root of a cubic tree, as words with no adjacent repeats.
    paths = [(i,) for i in range(3)]
    totals = []
    for _ in range(8):
        totals.append(len(paths))
        paths = [p + (a,) for p in paths for a in range(3) if a != p[-1]]
    need(totals == [3, 6, 12, 24, 48, 96, 192, 384], "cubic-growth")
    return "cores=3 automorphisms=8,12,8 faithful-square=8 theta-stabilizers=6,4 split-indices=12,8"


# Each edit below changes a different actual mathematical input, operation, or conclusion.
EDITS = [
    ('rose = ((0, 0), (0, 0))', 'rose = ((0, 0), (0, 1))'),
    ('theta = ((0, 1), (0, 1), (0, 1))', 'theta = ((0, 1), (0, 0), (0, 1))'),
    ('bar = ((0, 0), (0, 1), (1, 1))', 'bar = ((0, 0), (1, 0), (1, 1))'),
    ('min(ds) >= 3', 'min(ds) >= 4'),
    ('+ (d ^ flip[i])', '+ d'),
    ('p[v] == es[q[i]][j ^ flip[i]]', 'p[v] != es[q[i]][j ^ flip[i]]'),
    ('1 - 2 * (d % 2)', '1 + 2 * (d % 2)'),
    ('net[y] += v[k]', 'net[y] -= v[k]'),
    ('len(edges) - n + 1', 'len(edges) - n - 1'),
    ('h[2 * a] // 2 == a','h[2 * a] == a'),
    ('ff = [h for p, h in gt if p == (0, 1)]','ff = [h for p, h in gt if p[0] <= 1]'),
    ('(1 - 2 * b) * c','(1 + 2 * b) * c'),
    ('(1 - 2 * b) * x','(1 + 2 * b) * x'),
    ('pos = lambda k: (0, k[1])','pos = lambda k: (0, 0)'),
    ('if a != p[-1]', 'if a == p[-1]'),
    ('[(left, 12), (right, 8)]','[(left, 8), (right, 12)]'),
    ('need(1 in map(abs, minors)', 'need(2 in map(abs, minors)'),
    ('r[0] == 8', 'r[0] == 4'),
    ('r[1] == 8', 'r[1] == 4'),
    ('r[2] == (8,)', 'r[2] == (4,)'),
    ('r[3] == (4, 4)', 'r[3] == (8, 8)'),
    ('r[4] == [1, 2, 4]', 'r[4] == [1, 2, 3]'),
    ('r[5] is True', 'r[5] is False'),
    ('r[6] == 0', 'r[6] == 1'),
    ('r[7] == 4', 'r[7] == 2'),
    ('t[0] == 12', 't[0] == 6'),
    ('t[1] == 12', 't[1] == 6'),
    ('t[2] == (6, 6)', 't[2] == (12, 12)'),
    ('t[3] == (4, 4, 4)', 't[3] == (2, 2, 2)'),
    ('t[4] == [1, 2, 3, 6]', 't[4] == [1, 2, 3, 4]'),
    ('t[5] is False', 't[5] is True'),
    ('t[6] == 0', 't[6] == 2'),
    ('t[7] == 6', 't[7] == 3'),
    ('b[0] == 8', 'b[0] == 4'),
    ('b[1] == 8', 'b[1] == 4'),
    ('b[2] == (4, 4)', 'b[2] == (2, 2)'),
    ('b[3] == (4, 8, 4)', 'b[3] == (4, 4, 4)'),
    ('b[4] == [1, 2, 4]', 'b[4] == [1, 2]'),
    ('b[5] is True', 'b[5] is False'),
    ('fixed_edges == {1}', 'fixed_edges == {0}'),
    ('edge_flips == {2, 3}', 'edge_flips == {2}'),
    ('len(gt3) == 2', 'len(gt3) == 4'),
    ('len(ambient) == 96', 'len(ambient) == 48'),
    ('len(left & right) == 1', 'len(left & right) == 2'),
]


def mutate():
    run()
    source = Path(__file__).read_bytes().decode("ascii")
    front, tail = source.split("\nEDITS = [", 1)
    used = set()
    checks = []
    with tempfile.TemporaryDirectory() as td:
        for number, (old, new) in enumerate(EDITS):
            lines = front.splitlines()
            ids = [i for i, x in enumerate(lines) if old in x]
            need(len(ids) == 1 and ids[0] not in used and old != new, "bad-mutant-definition")
            used.add(ids[0])
            lines[ids[0]] = lines[ids[0]].replace(old, new)
            mutant = ("\n".join(lines) + "\n\nEDITS = [" + tail).encode("ascii")
            path = Path(td, "variant_%02d.py" % number)
            path.write_bytes(mutant)
            for mode in ([], ["-O"]):
                out = subprocess.run([sys.executable, "-B", "-S"] + mode + [os.fspath(path)],
                                     capture_output=True, check=False)
                need(out.returncode == 1 and out.stdout.startswith(b"REJECT ") and not out.stderr,
                     "escaped-mutant-%02d" % number)
                checks.append(out.stdout)
            need(checks[-1] == checks[-2], "different-mode-failure")
    return "distinct-lines=%d math-rejections=%d modes=2 escapes=0" % (len(used), len(checks))


if __name__ == "__main__":
    try:
        print(mutate() if sys.argv[1:] == ["--mutate"] else run())
    except Rejected as e:
        print("REJECT " + str(e))
        sys.exit(1)
