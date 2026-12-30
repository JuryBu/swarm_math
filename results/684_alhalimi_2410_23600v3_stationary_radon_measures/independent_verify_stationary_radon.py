"""Offline finite witnesses; not a proof of an infinite compactness or measure theorem."""
import ast
import itertools as it
from pathlib import Path
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from functools import reduce

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


def ck(ok, tag):
    if not ok:
        print("FAIL:" + tag, file=sys.stderr)
        raise SystemExit(7)


perms = tuple(it.permutations(range(3)))
tab = [[perms.index(tuple(p[q[k]] for k in range(3))) for q in perms] for p in perms]
inv = [row.index(0) for row in tab]
I = (0, 1, 0)
T = (1, 1, 0)
R = (0, -1, 0)
CYC = 3


# S3 times affine isometries of Z (or use residue classes separately).
def m(x, y):
    p, e, j = x
    r, s, k = y
    return (tab[p][r], e * s, j + e * k)


def vi(x):
    p, e, j = x
    return (inv[p], e, -e * j)


def conj(a, d):
    return m(m(vi(a), d), a)


def prod(x, y):
    return {m(a, b) for a in x for b in y}


def fiber(U, a, V):
    return prod(prod(U, {a}), V)


def dset(U):
    return {m(vi(u), w) for u in U for w in U} - {I}


def cset(V):
    return {m(v, vi(w)) for v in V for w in V} - {I}


def clean(D, C, a):
    return not any(conj(a, d) in C for d in D)


def nbr(U, V, a):
    return {m(m(l, a), r) for l in dset(U) | {I} for r in cset(V) | {I}} - {a}


def subsets(s, high):
    return [z for n in range(1, high + 1) for z in it.combinations(s, n)]


def algebra():
    G = [(p, 1, 0) for p in range(6)]
    ck(tab[CYC][CYC] not in (0, CYC), "order")
    universe = subsets(G, 3)
    count = 0
    for U in universe:
        for V in universe:
            D, C = dset(U), cset(V)
            fs = {a: fiber(U, a, V) for a in G}
            for a in G:
                ck(clean(D, C, a) == (len(fs[a]) == len(U) * len(V)), "fiber")
                others = {b for b in G if b != a and fs[a] & fs[b]}
                ck(others == nbr(U, V, a), "edge")
                degree = len(U) ** 2 * len(V) ** 2
                ck(len(others) <= degree, "degree")
                count += 1
    ck(count == 10086, "fiber-census")


def conjugates():
    U, V = [I, T, R], [I, (0, -1, 4)]
    D, C = dset(U), cset(V)
    D0 = {T}
    H = {p for p in range(6) if tab[p][1] == tab[1][p]}
    ck(H == {0, 1} and tab[CYC][1] not in {tab[h][CYC] for h in H}, "nonnormal")
    ck(not (D & C) and {d[1] for d in D - D0} == {-1}, "classes")
    L = 8 * len(U) ** 2 * len(V) ** 2
    ts = [(0, 1, k) for k in range(1, L + len(D) * len(C) + 1)]
    for d in D - D0:
        images = [conj(t, d) for t in ts]
        ck([k for _, _, k in images] == [d[2] - 2 * t[2] for t in ts], "action")
        ck(len(set(images)) == len(ts), "distinct")
    # The single acting element is h = inverse(t), also in the regular coordinate.
    old = ts[:9]
    prev = {d: {conj(t, d) for t in old} for d in D - D0}
    for t in ts[:23]:
        h = vi(t)
        hits = int(h in {vi(w) for w in old})
        ck(hits == int(t in old), "regular")
        for d in D - D0:
            hits += int(m(m(h, d), vi(h)) in prev[d])
        ck((hits == 0) == (t not in old), "simultaneous")
    bad_total = 0
    for p, e, j in it.product(H, (1, -1), range(-12, 13)):
        x = (p, e, j)
        bad = 0
        for t in ts:
            a = m(t, x)
            ck(all(conj(a, d) == d for d in D0), "centralizer")
            fails = any(conj(t, d) in {conj(vi(x), c) for c in C} for d in D - D0)
            ck(fails == (len(fiber(U, a, V)) != len(U) * len(V)), "block-filter")
            bad += int(fails)
        bad_total += bad
        ck(len(ts) - bad >= L, "reserve")
    ck(bad_total > 0, "active-filter")


def wrap(x):
    return (x[0], x[1], x[2] % 96)


def finite_prod(A, B):
    return {wrap(m(x, y)) for x in A for y in B}


def cover():
    G = {(p, 1, k) for p in range(6) for k in range(96)}
    H = {g for g in G if m(T, g) == m(g, T)}
    U, V = {I, T}, {I}
    P = {(0, 1, k) for k in range(32)}
    centers = {(p, 1, j) for p in (0, 1) for j in (0, 32, 64)}
    blocks = [finite_prod(P, {x}) for x in sorted(centers)]
    ck(set.union(*blocks) == H and sum(map(len, blocks)) == len(H), "disjoint-blocks")
    chosen, used = set(), set()
    collisions = 0
    for block in blocks:
        for a in sorted(block):
            f = finite_prod(finite_prod(U, {a}), V)
            if f & used:
                collisions += 1
                continue
            chosen.add(a)
            used.update(f)
            break
    ck(len(chosen) == len(blocks) and len(used) == 2 * len(blocks) and collisions == 3, "transversal")
    Pi = {wrap(vi(p)) for p in P}
    ck(all(x in finite_prod(Pi, chosen & blk) for x, blk in zip(sorted(centers), blocks)), "centers")
    HP = finite_prod(finite_prod(Pi, P), Pi)
    reps, seen = set(), set()
    for a in sorted(G):
        if a not in seen:
            reps.add(a)
            seen.update(finite_prod({a}, H))
    F = finite_prod(reps, HP)
    ck(len(reps) == 3 and finite_prod(F, chosen) == G, "left-cover")
    Z = chosen - {min(chosen)}
    missing = G - finite_prod(F, Z)
    t = min(Z)
    extra = {wrap(m(g, vi(t))) for g in missing}
    ck(finite_prod(F | extra, Z) == G, "finite-delete")
    ck(finite_prod(reps, H) != finite_prod(H, reps), "side-distinct")


def patch():
    # A noncommuting missing point and anchor discriminate the side of the one-point repair.
    G = {(p, 1, 0) for p in range(6)}
    missing = T
    anchor = (CYC, 1, 0)
    left = m(missing, vi(anchor))
    Z = G - {missing}
    ck(anchor in Z and m(left, anchor) == missing, "repair-side")
    ck(Z | prod({left}, Z) == G, "repair-cover")


def family():
    # Biased laws on Z: two positive harmonic functions serve as explicit test points per law.
    for denominator in range(2, 18):
        for k in range(1, denominator):
            p = Q(k, denominator)
            ratio = Q(k, denominator - k)
            for r in {Q(1), ratio}:
                for j in range(-8, 9):
                    ck(p * r ** (j - 1) + (1 - p) * r ** (j + 1) == r ** j, "joint-law")
                ck(sum(r ** j for j in (-2, 2)) > 1, "one-block")
    # Infinite support on the nonzero integers, symmetric dyadic tails; partial masses rise to one.
    const = Q(1)
    partial = Q(0)
    for j in range(1, 41):
        partial += 2 * Q(1, 2 ** (j + 1)) * const
        ck(partial == 1 - Q(1, 2 ** j) and partial < const, "finite-sums")


def constants(delta):
    L = 8 * delta
    degree = 2 * L * delta
    z = Q(1, 4 * L * delta)
    p = Q(1, L ** 2)
    linear = z * (1 - degree * z)
    ck(degree == 2 * L * delta, "dependency")
    ck(z > 0 and linear == p and degree * z == Q(1, 2), "bernoulli")
    ck(z * (1 - z) ** degree >= linear, "exact-power")


def conditional():
    # Four actual inter-block conflict edges forming a cycle on the blocks; max vertex degree one.
    edges = (((0, 0), (1, 0)), ((1, 1), (2, 1)), ((2, 2), (3, 2)), ((3, 3), (0, 3)))
    freq = [0] * 16
    for choice in it.product(range(8), repeat=4):
        bits = sum(1 << i for i, ((j, a), (k, b)) in enumerate(edges) if choice[j] == a and choice[k] == b)
        freq[bits] += 1
    for i in range(4):
        hit = 1 << i
        disjoint = 1 << ((i + 2) % 4)
        for mask in range(16):
            if hit & mask:
                continue
            base = sum(n for bits, n in enumerate(freq) if not bits & mask)
            event = sum(n for bits, n in enumerate(freq) if bits & hit and not bits & mask)
            ck(base > 0 and Q(event, base) <= Q(1, 32), "conditional")
            if mask & ~disjoint == 0:
                ck(Q(event, base) == Q(1, 64), "joint-independent")
    ck(freq[0] == 3842, "avoidance")
    # Non-neighbors can be dependent on each other: disjoint events on the very same pair of blocks.
    alln = hitn = spared = both = common = 0
    for a, b, c, d in it.product(range(8), repeat=4):
        hit = (a, b) == (0, 0)
        n1, n2 = (c, d) == (1, 1), (c, d) == (2, 2)
        avoid = not (n1 or n2)
        alln += 1
        hitn += hit
        spared += avoid
        both += hit and avoid
        common += n1 and n2
    ck((alln, hitn, spared, both, common) == (4096, 64, 3968, 62, 0), "joint-pattern")
    ck(both * alln == hitn * spared, "joint-conditioning")


def walks():
    law = {1: Q(2, 3), -1: Q(1, 3)}
    f = lambda k: Q(2) ** k
    for j in range(-16, 17):
        val = sum(z * f(j - s) for s, z in law.items())
        ck(val == f(j), "convolution")
        for a in (-1, 1):
            p = law[-a]
            ck(p * f(a + j) <= f(j), "harnack")
    sums = [sum(f(j) for j in range(-n, n + 1) if j % 2 == 0) for n in range(2, 31, 2)]
    ck(all(y > 3 * x for x, y in zip(sums, sums[1:])), "syndetic-growth")
    # Truncation is not a global certificate: positive mass flows outside the boundary.
    ff = lambda j: f(j) if abs(j) <= 9 else Q(0)
    vals = {j: sum(z * ff(j - s) for s, z in law.items()) for j in range(-10, 11)}
    ck(sum(vals.values()) == sum(map(ff, vals)) and vals[10] > ff(10), "tonelli-finite")
    # Genuine noncommutative left-vs-right test; the input on S3 is NOT claimed harmonic.
    weights = {1: Q(2, 5), CYC: Q(3, 5)}
    metric = [2, 5, 1, 11, 3, 7]
    out = [sum(z * metric[tab[inv[t]][j]] for t, z in weights.items()) for j in range(6)]
    forward = [Q(0)] * 6
    for g in range(6):
        for s, w in weights.items():
            forward[tab[s][g]] += w * metric[g]
    ck(out == forward and sum(out) == sum(metric), "pushforward")
    reached = {0}
    for _ in range(6):
        reached |= {tab[inv[t]][x] for t in weights for x in reached}
    ck(reached == set(range(6)), "semigroup")


def layer(A):
    return reduce(lambda last, coord: prod(coord, last), A, {I})


def obstructions(U, V, fset, b):
    cs = {m(vi(f), b) for f in fset}
    return {m(m(vi(u), c), vi(v)) for u in U for v in V for c in cs}


def stages():
    coords = [[I, (1, 1, 1)], [I, (CYC, 1, 2)], [I, (4, 1, 4)], [I]]
    b = (2, 1, 160)
    F = {(CYC, 1, 80), T}
    B = layer(coords[:3])
    ck(b not in prod(F, B), "initial-witness")
    coords[3].append(b)
    ck(b in layer(coords) and layer(coords[:3]) == B, "register")
    blocked = 0
    for i in (1, 0, 2, 1, 0):
        U, V = layer(coords[i + 1:3]), layer(coords[:i])
        forb = obstructions(U, V, F, b)
        for a in {(p, 1, k) for p in range(6) for k in range(65, 165)}:
            direct = b in prod(F, fiber(U, a, V))
            ck((a in forb) == direct, "protect")
            blocked += int(direct)
        for a in [(3, 1, k) for k in range(8, 140)]:
            if a in forb or a in coords[i]:
                continue
            cand = [list(t) for t in coords]
            cand[i].append(a)
            prodsize = reduce(lambda v, t: v * len(t), cand, 1)
            if len(layer(cand)) != prodsize:
                continue
            coords = cand
            break
        else:
            ck(False, "new-slot")
        ck(b not in prod(F, layer(coords[:3])) and b in layer(coords), "forever")
    ck(blocked > 0 and len(layer(coords)) == 96, "payments")
    for n in range(1, 4):
        Bn, Bplus = layer(coords[:n]), layer(coords[:n + 1])
        pieces = [prod({a}, Bn) for a in coords[n]]
        ck(set.union(*pieces) == Bplus and sum(map(len, pieces)) == len(Bplus), "left-layers")
    ck(prod({coords[1][1]}, {coords[0][1]}) <= layer(coords[:2]), "order-sensitive")


def stone():
    # Use S3 acting on three two-element left cosets of a nonnormal subgroup.
    G = set(range(6))
    H = {0, 1}
    tr = lambda a, B: frozenset(tab[a][x] for x in B)
    gens = {tr(a, H) for a in G}
    atoms = {tuple(sorted(y for y in G if all((x in B) == (y in B) for B in gens))) for x in G}
    lift = lambda B: {u for u in atoms if u[0] in B}
    act = lambda a, u: tuple(sorted(tab[a][x] for x in u))
    ck(len(atoms) == 3 and all(len(u) == 2 for u in atoms), "atom-partition")
    clopens = [set().union(*ss) for n in range(4) for ss in it.combinations(gens, n)]
    for B in clopens:
        for D in clopens:
            ck(lift(B & D) == lift(B) & lift(D) and lift(G - B) == atoms - lift(B), "boolean")
        for a in G:
            ck({act(a, u) for u in lift(B)} == lift(tr(a, B)), "stone-action")
    Bplus = set(H) | tr(CYC, H)
    ck(len(lift(Bplus)) == 2 and not lift(H) & lift(tr(CYC, H)), "stone-pieces")
    mass = {u: u[0] + 1 for u in atoms}
    value = lambda B: sum(mass[u] for u in lift(B))
    ck(value(Bplus) == value(H) + value(tr(CYC, H)), "clopen-mass")


def checks():
    for delta in (1, 2, 3, 4):
        constants(delta)
    conditional()
    walks()
    patch()
    family()
    stone()
    stages()
    cover()
    conjugates()
    algebra()
    for delta in list(range(5, 65)) + [80, 96]:
        constants(delta)


# Each entry substitutes one expression in precisely one executable line.
MUT = [
    ("L = 8 * delta", "L = 7 * delta", "bernoulli"),
    ("degree = 2 * L * delta", "degree = L * delta", "dependency"),
    ("z = Q(1, 4 * L * delta)", "z = Q(1, 2 * L * delta)", "bernoulli"),
    ("p = Q(1, L ** 2)", "p = Q(1, L)", "bernoulli"),
    ("linear = z * (1 - degree * z)", "linear = z * (1 + degree * z)", "bernoulli"),
    ("if choice[j] == a and choice[k] == b", "if choice[j] == a or choice[k] == b", "conditional"),
    ("if not bits & mask)", "if bits & mask)", "conditional"),
    ("sum(z * f(j - s) for", "sum(z * f(j + s) for", "convolution"),
    ("left = m(missing, vi(anchor))", "left = m(vi(anchor), missing)", "repair-side"),
    ("ratio = Q(k, denominator - k)", "ratio = Q(denominator - k, k)", "joint-law"),
    ("partial += 2 * Q(1, 2 ** (j + 1))", "partial += Q(1, 2 ** (j + 1))", "finite-sums"),
    ("p = law[-a]", "p = law[a]", "harnack"),
    ("if j % 2 == 0)", "if j < 0 and j % 2 == 0)", "syndetic-growth"),
    ("sum(z * ff(j - s)", "sum(z * ff(j + 2 * s)", "tonelli-finite"),
    ("metric[tab[inv[t]][j]]", "metric[tab[j][inv[t]]]", "pushforward"),
    ("reached |= {tab[inv[t]][x]", "reached |= {tab[inv[1]][x]", "semigroup"),
    ("tr = lambda a, B: frozenset(tab[a][x]", "tr = lambda a, B: frozenset(tab[x][a]", "stone-action"),
    ("u for u in atoms if u[0] in B", "u for u in atoms if u[0] not in B", "boolean"),
    ("act = lambda a, u: tuple(sorted(tab[a][x]", "act = lambda a, u: tuple(sorted(tab[x][a]", "stone-action"),
    ("Bplus = set(H) | tr(CYC, H)", "Bplus = set(H) | tr(0, H)", "stone-pieces"),
    ("lambda last, coord: prod(coord, last)", "lambda last, coord: prod(last, coord)", "left-layers"),
    ("cs = {m(vi(f), b)", "cs = {m(b, vi(f))", "protect"),
    ("m(m(vi(u), c), vi(v)) for u in U", "m(m(vi(v), c), vi(u)) for u in U", "protect"),
    ("Pi = {wrap(vi(p)) for p in P}", "Pi = {wrap(p) for p in P}", "centers"),
    ("if f & used:", "if f == used:", "transversal"),
    ("if m(T, g) == m(g, T)", "if m(T, g) != m(g, T)", "disjoint-blocks"),
    ("return m(m(vi(a), d), a)", "return m(m(a, d), vi(a))", "action"),
    ("h = vi(t)", "h = t", "regular"),
    ("conj(vi(x), c) for c in C", "conj(x, c) for c in C", "block-filter"),
    ("return {m(vi(u), w) for u", "return {m(u, vi(w)) for u", "edge"),
    ("return {m(v, vi(w)) for v", "return {m(vi(v), w) for v", "edge"),
    ("return not any(conj(a, d) in C", "return not any(d in C", "fiber"),
    ("{m(m(l, a), r) for l in dset", "{m(m(r, a), l) for l in dset", "edge"),
    ("degree = len(U) ** 2 * len(V) ** 2", "degree = len(U) ** 2 - len(V) ** 2", "degree"),
]


def flags():
    s = sys.flags
    return (s.dont_write_bytecode, s.no_site, s.optimize)


def mutate(source):
    prefix, manifest = source.split("\n# Each entry substitutes", 1)
    lines = prefix.splitlines()
    with tempfile.TemporaryDirectory() as directory:
        for old, new, label in MUT:
            places = [k for k, line in enumerate(lines) if old in line]
            ck(len(places) == 1 and label and new, "site:" + old)
            k = places[0]
            edited = lines.copy()
            edited[k] = edited[k].replace(old, new)
            ck(edited[k] != lines[k], "physical")
            payload = "\n".join(edited) + "\n\n# Each entry substitutes" + manifest
            path = Path(directory, "altered.py")
            path.write_bytes(payload.encode("ascii"))
            b, s, opt = flags()
            opts = (["-B"] if b else []) + (["-S"] if s else []) + (["-" + "O" * opt] if opt else [])
            argv = [sys.executable] + opts + [str(path), "--child", str(flags())]
            child = subprocess.run(argv, capture_output=True)
            expected = ("FAIL:" + label + "\n").encode()
            ok = child.returncode == 7 and child.stdout == b"" and child.stderr == expected
            if not ok:
                print(repr((old, label, child.returncode, child.stdout, child.stderr)), file=sys.stderr)
                ck(False, "mutation")


def main():
    source = Path(__file__).read_bytes()
    struct = ast.parse(source)
    ck(source.isascii() and b"\r" not in source and source.endswith(b"\n"), "ascii-lf")
    ck(max(map(len, source.splitlines())) <= 115 and not source.startswith(b"#!"), "layout")
    ck(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(struct)), "syntax")
    ck(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(struct)), "numeric")
    if len(sys.argv) == 3 and sys.argv[1] == "--child":
        ck(sys.argv[2] == str(flags()), "child-flags")
        checks()
        return
    ck(sys.argv[1:] in ([], ["--mutate"]), "arguments")
    checks()
    if sys.argv[1:]:
        mutate(source.decode("ascii"))
    print("PASS: exact checks; S3 fibers=10086; LLL deltas=66; finite models only.")


if __name__ == "__main__":
    main()
