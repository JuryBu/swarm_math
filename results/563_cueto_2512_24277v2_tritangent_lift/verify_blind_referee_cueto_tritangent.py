"""Independent finite and initial-ideal certificates. Run without arguments, or with --mutate."""
import itertools as it
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import prod

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Refuted(Exception):
    pass


def check(condition, msg):
    if not condition:
        raise Refuted(msg)


def pop(x):
    return bin(x).count("1")


def dot(x, y):
    return pop(x & y) % 2


def dual(v):
    return ((v & 15) << 4) | (v >> 4)


def q(c, v):
    return dot(v & 15, v >> 4) ^ dot(c, v)


def odd(c):
    return dot(c & 15, c >> 4)


def lin(cols, v):
    a = 0
    for i, w in enumerate(cols):
        if v & (1 << i):
            a ^= w
    return a


def orbit(rep):
    reached = {rep}
    stack = [rep]
    while stack:
        c = stack.pop()
        for v in range(1, 256):
            # Pullback by the transvection of v.
            h = c if q(c, v) else c ^ dual(v)
            if h not in reached:
                stack.append(h)
                reached.add(h)
    return reached


def forms():
    domain = set(range(256))
    o = {c for c in domain if odd(c)}
    check(len(o) == 120 and orbit(17) == o and orbit(0) == domain - o, "full Sp orbits")
    check({dual(c ^ d) for c in o for d in o} == domain, "difference set")
    for v in range(1, 256):
        check(sum(q(c, v) for c in o) == 64, "fixed-refinement bound")
    for v in domain:
        for w in domain:
            check(q(0, v ^ w) ^ q(0, v) ^ q(0, w) == dot(dual(v), w), "polar form")
    for c in domain:
        check(sum(q(c, v) for v in domain) == (136 if c in o else 120), "Gauss sum")


def lagrangians():
    # Enumerate RREF row spaces directly (pivot is the least significant nonzero bit).
    n = 0
    perp = [{v for v in range(256) if not dot(dual(u), v)} for u in range(256)]
    for piv in it.combinations(range(8), 4):
        cols = [[j for j in range(i + 1, 8) if j not in piv] for i in piv]
        rows = [[(1 << i) + lin([1 << j for j in js], b) for b in range(1 << len(js))]
                for i, js in zip(piv, cols)]
        for a, b, c, d in it.product(*rows):
            if b in perp[a] and c in perp[a] & perp[b] and d in perp[a] & perp[b] & perp[c]:
                w = {lin((a, b, c, d), i) for i in range(16)}
                check(len(w) == 16 and w == perp[a] & perp[b] & perp[c] & perp[d], "self-duality")
                n += 1
    check(n == 2295, "Lagrangian space count")
    partial = [dual(lin((1, 2, 4), v)) for v in range(8)]
    check(sum(odd(17 ^ u) for u in partial) == 4, "partial rank counterexample")
    bad = [dual(lin((1, 16, 2, 32), v)) for v in range(16)]
    check(sum(odd(u) for u in bad) == 6, "nonisotropic counterexample")
    # For the same nonisotropic W, T_1 has differences in W but sends 16 to 17.
    check(all((v ^ (1 if dot(dual(v), 1) else 0)) ^ v in (0, 1) for v in range(256)), "bad-W quotient")
    check(dot(dual(16), 1) == 1, "bad-W point moves")


def parabolic():
    # Levi blocks A on W and inverse transpose on quotient are forced by the basis pairing.
    allw = list(range(16))
    invertibles = identity_quotients = 0
    for cols in it.permutations(range(1, 16), 4):
        mat = [lin(cols, v) for v in allw]
        if len(set(mat)) != 16:
            continue
        invertibles += 1
        inv = [mat.index(1 << i) for i in range(4)]
        quot = [sum(((v >> j) & 1) << i for i, v in enumerate(inv)) for j in range(4)]
        check(all(dot(x, y) == int(i == j) for i, x in enumerate(cols) for j, y in enumerate(quot)), "dual Levi")
        if quot == [1, 2, 4, 8]:
            identity_quotients += 1
            check(mat == allw, "pointwise on W")
    check((invertibles, identity_quotients) == (20160, 1), "all Levi blocks")
    pairs = list(it.combinations_with_replacement(range(4), 2))
    hist = Counter()
    shifts = [set() for a in range(16)]
    basis = [1 << i for i in range(8)]
    for bits in range(1 << len(pairs)):
        rows = [0] * 4
        for i, (j, k) in enumerate(pairs):
            if bits & (1 << i):
                rows[j] |= 1 << k
                rows[k] |= 1 << j
        table = [lin(rows, a) for a in range(16)]
        diag = sum(rows[j] & (1 << j) for j in range(4))
        maps = [(v ^ table[v >> 4]) for v in basis]
        check(maps[:4] == basis[:4] and [v >> 4 for v in maps] == [v >> 4 for v in basis], "dual blocks")
        for j, u in enumerate(maps):
            check(all(dot(dual(u), v) == dot(dual(basis[j]), w) for v, w in zip(maps, basis)), "isometry")
        count = 0
        for a in range(16):
            step = table[a] ^ diag
            shifts[a].add(step)
            fiber = [a | (b << 4) for b in range(16) if dot(a, b)]
            check(len(fiber) == (8 if a else 0), "odd fiber")
            for h in fiber:
                d = h ^ (step << 4)
                check(odd(d) and all(q(d, u) == q(h, v) for u, v in zip(maps, basis)), "pullback")
            fixed = sum(h == h ^ (step << 4) for h in fiber)
            check(fixed in (0, 8), "uniform translations")
            count += fixed
        r = len(set(table)).bit_length() - 1
        hist[(r, count)] += 1
        check(r < 2 or count <= 32, "rank threshold")
        check(r != 1 or count == 64, "rank one fixed count")
    check(hist[0, 120] == 1 and hist[1, 64] == 15, "rank census")
    for a in range(1, 16):
        ds = shifts[a]
        check(ds == {v for v in range(16) if not dot(a, v)}, "full translation image")
        subs = {frozenset([0])}
        for g in sorted(ds):
            subs |= {u | {v ^ g for v in u} for u in subs}
        check(len(subs) == 16, "all possible subgroup images")
        for u in subs:
            fixed = sum(all(b ^ v == b for v in u) for b in range(16) if dot(a, b))
            check(fixed == (8 if len(u) == 1 else 0), "all subgroup fixed sets")
    # A general setwise stabilizer may also act on the quotient: induced affine maps
    # on an invariant odd fiber are bounded by AGL(3,2). Exhaust all such maps and
    # all intersections of their fixed sets; any subgroup fixing the fiber is covered.
    masks = set()
    perms = set()
    for cols in it.permutations(range(1, 8), 3):
        im = [lin(cols, v) for v in range(8)]
        if len(set(im)) != 8:
            continue
        for t in range(8):
            p = tuple(v ^ t for v in im)
            perms.add(p)
            masks.add(sum(1 << x for x, y in enumerate(p) if x == y))
    sets = {255}
    for m in sorted(masks):
        sets |= {s & m for s in sets}
    check(len(perms) == 1344 and {pop(s) for s in sets} == {0, 1, 2, 4, 8}, "setwise not pointwise")
    # Actual parabolic witness: interchange coordinate pairs 2,3; a=1 is fixed.
    def swap23(v):
        return (v & 9) | ((v & 2) << 1) | ((v & 4) >> 1)
    check(sum(swap23(b) == b for b in range(16) if b & 1) == 4, "parabolic 4-fixed example")
    return sorted(hist.items())

# Original public data of the anonymous test problem, not author software.
P = list(it.product(range(4), repeat=2))
B = list(it.product(range(2), repeat=2))
HE = [4, 98, 322, 728, 83, 255, 574, 1055, 332, 566, 963, 1535, 720, 1052, 1533, 2160]
DATA = [
    ((481, 486, 1051), ((0,1,6,-716,-962,62), (0,2,9,-972,-729,65), (1,3,10,-1140,-1137,7))),
    ((172, 326, 561), ((0,1,4,-406,-344,92), (1,2,9,-777,-469,1), (1,3,6,-778,-878,84))),
    ((172, 326, 742), ((0,1,4,-406,-344,92), (1,2,9,-874,-566,98), (1,3,10,-1140,-1053,91))),
    ((319, 473, 889), ((0,1,5,-563,-638,59), (1,2,9,-959,-651,13), (1,3,10,-1140,-1053,91))),
    ((172, 164, 736), ((0,1,4,-321,-344,7), (1,2,6,-700,-716,78), (2,3,10,-1134,-1144,6))),
    ((172, 190, 424), ((0,1,4,-347,-344,33), (1,3,2,-504,-725,87), (2,3,8,-699,-468,77))),
    ((311, 157, 729), ((0,2,1,-314,-396,52), (1,2,3,-579,-887,75), (2,3,10,-1050,-1144,90))),
    ((465, 311, 883), ((0,2,5,-622,-553,85), (1,2,3,-638,-946,16), (2,3,10,-1050,-1144,90))),
    ((302, 157, 554), ((0,2,1,-314,-396,52), (1,3,2,-504,-803,9), (2,3,9,-875,-794,97))),
]
RAD = [(2,1,F(1,2)), (1,1,F(1,2)), (1,1,1), (1,1,1), (1,1,1), (1,1,1),
       (1,F(1,2),F(1,2)), (1,F(1,2),F(1,2)), (1,1,1)]


def hull():
    facets = []
    for i, j, k in it.combinations(range(16), 3):
        x, y = P[i]
        dx, dy = P[j][0] - x, P[j][1] - y
        ex, ey = P[k][0] - x, P[k][1] - y
        area = dx * ey - dy * ex
        if not area:
            continue
        h = HE[j] - HE[i]
        z = HE[k] - HE[i]
        hx, hy = ey * h - dy * z, dx * z - ex * h
        diffs = [area * (area * (n - HE[i]) - hx * (a - x) - hy * (b - y)) for (a, b), n in zip(P, HE)]
        if min(diffs) >= 0:
            check(diffs.count(0) == 3 and abs(area) == 1, "lower face")
            facets.append((i, j, k))
    target = []
    for v in [4 * i + j for i in range(3) for j in range(3)]:
        target.extend(((v, v + 1, v + 4), (v + 1, v + 4, v + 5)))
    check(sorted(target) == facets, "facet incidence")
    edges = Counter(e for f in facets for e in it.combinations(f, 2))
    check(Counter(edges.values()) == {1: 12, 2: 21} and 21 - len(facets) + 1 == 4, "dual graph")


def lifted(heights, contact, delta):
    b, g, k, wx, wy, cut = contact
    dx, dy = B[g][0] - B[b][0], B[g][1] - B[b][1]
    nx, ny = (1, 0) if dx == 1 else (0, 1)
    check(nx * dx + ny * dy == 1, "unimodular coordinates")
    coeff = [F(1 if i % 2 == j % 2 == 0 else -1) * (delta if (i, j) == (1, 3) else 1) for i, j in P]

    def terms(points, heights, anchor):
        out = []
        for m, (x, y) in enumerate(points):
            x, y = x - points[anchor][0], y - points[anchor][1]
            s = 2 * (heights[m] - heights[anchor]) + wx * x + wy * y
            out.append((s, nx * x + ny * y, dx * y - dy * x, m))
        check(min(v[0] for v in out) == 0, "base not minimal")
        return out

    f = terms(P, HE, k)
    l = terms(B, (0,) + tuple(heights), b)
    fi = sorted((r, z, m) for s, r, z, m in f if not s)
    li = sorted((r, z, m) for s, r, z, m in l if not s)
    t = P.index((P[k][0] + dx, P[k][1] + dy))
    check(fi == [(0, 0, k), (1, 0, t)] and li == [(0, 0, b), (1, 0, g)], "initial binomials")
    wr = defaultdict(F)
    for sz, r, j, m in f:
        for h, v, y, n in l:
            wr[sz + h, r + v - 1, j + y, n] += coeff[m] * (r * y - v * j)
    nz = {key: val for key, val in wr.items() if val}
    check(min(s for s, r, z, n in nz) == cut, "primitive valuation of Wronskian")
    initial = [(r, z, n, val) for (s, r, z, n), val in nz.items() if s == cut]
    return (b, g, coeff[k], coeff[t], initial)


def det(matrix):
    # Bare elementary elimination, performed over the exact rational field.
    data = [list(map(F, v)) for v in matrix]
    ans = F(1)
    for j in range(len(data)):
        k = next((i for i in range(j, len(data)) if data[i][j]), None)
        if k is None:
            return F(0)
        if k != j:
            data[j], data[k] = data[k], data[j]
            ans = -ans
        piv = data[j][j]
        ans *= piv
        for i in range(j + 1, len(data)):
            v = F(data[i][j], piv)
            data[i] = [a - v * b for a, b in zip(data[i], data[j])]
    return ans


def row(index, record, delta):
    heights, points = record
    check(len(set((v[3], v[4]) for v in points)) == 3, "distinct contact valuations")
    charts = [lifted(heights, p, delta) for p in points]
    units = {0: F(1)}
    for _ in range(3):
        for b, g, c0, c1, _ in charts:
            if b in units:
                units[g] = units[b] * F(c1, c0)
            if g in units:
                units[b] = units[g] * F(c0, c1)
    check(len(units) == 4 and units[0] == 1, "tree and projective normalization")
    top = []
    derivs = []
    rads = []
    for j, (b, g, c0, c1, init) in enumerate(charts):
        u = F(-c0, c1)
        check(c0 + c1 * u == units[b] + units[g] * u == 0, "initial equations")
        f = [0] * 6
        f[j] = c1
        l = [0] * 6
        l[j] = units[g]
        if b:
            l[2 + b] = 1
        if g:
            l[2 + g] = u
        top.extend([f, l])
        eq = defaultdict(F)
        for r, z, n, c in init:
            eq[z] += c * u ** r * units[n]
        eq = {z: c for z, c in eq.items() if c}
        check(set(eq) == {-1, 1}, "two remaining slopes")
        a, c = eq[1], eq[-1]
        rad = F(-c, a)
        rads.append(rad)
        if index == j == 0 and delta == 1:
            check((u, a, c) == (-1, -1, 1), "hand chart")
        # At a root z^2=rad, a-c*z^(-2) is the diagonal derivative.
        derivs.append(a - F(c, rad))
    expected = RAD[index] if delta == 2 else (1, 1, 1)
    check(tuple(rads) == expected, "reconstructed radicands")
    D = det(top) * prod(derivs)
    if delta == 1:
        check(abs(D) == 8, "untwisted 9 by 9 determinant")
    check(pop(abs(D.numerator)) == pop(D.denominator) == 1, "only dyadic pivots in full determinant")
    # Represent a root in Q[sqrt(2)] by (r, i) = r * sqrt(2)^i, i=0 or 1.
    roots = {F(1): (F(1), 0), F(2): (F(1), 1), F(1, 2): (F(1, 2), 1)}
    signed = set()
    fixed = 0
    for signs in it.product((-1, 1), repeat=3):
        zs = tuple((roots[d][0] * z, roots[d][1]) for d, z in zip(rads, signs))
        check(all(r * r * 2**i == d for (r, i), d in zip(zs, rads)), "signed residual solution")
        signed.add(zs)
        fixed += all(not i for r, i in zs)
    check(len(signed) == 8, "eight distinct residues")
    for p in (5, 7):
        residues = [(x.numerator * pow(x.denominator, -1, p)) % p for x in rads]
        counts = [sum(y*y % p == z for y in range(p)) for z in residues]
        check(prod(counts) == (fixed if p == 5 else 8), "residue-field root count")
        check(D.numerator % p and D.denominator % p, "finite-field Jacobian")
    return (fixed, str(abs(D)), tuple(map(str, rads)))


def examples():
    hull()
    check(len({h for h, _ in DATA}) == len(DATA) == 9, "plane separation")
    out = []
    for d in (1, 2):
        out.append([row(i, x, d) for i, x in enumerate(DATA)])
    check([sum(x[0] for x in rs) for rs in out] == [72, 40], "local rational witnesses")
    return out

# Mutation definitions. Apply changes to the live certificate, not reference outputs.
def mutations():
    from copy import deepcopy
    from pathlib import Path
    killed = []

    def challenge(name, fn):
        try:
            fn()
        except (Refuted, ValueError, ZeroDivisionError):
            killed.append(name)
        else:
            raise Refuted("survived: " + name)

    # One changed input per contact; rotate which item of geometric evidence is broken.
    for i, (heights, cs) in enumerate(DATA):
        for j in range(3):
            new = [list(v) for v in deepcopy(cs)]
            idx = (3, 4, 5)[(i + j) % 3]
            new[j][idx] += 1
            challenge("chart-%d-%d-field-%d" % (i + 1, j + 1, idx), lambda: row(i, (heights, new), 2))
    src = Path(__file__).read_bytes().decode("ascii").split("# Mutation definitions.")[0]
    edits = [
        ("wrong twist", "(i, j) == (1, 3)", "(i, j) == (3, 1)", "examples()"),
        ("colour parity", "i % 2 == j % 2 == 0", "i % 2 == j % 2", "examples()"),
        ("wrong corner height", "322, 728", "322, -728", "hull()"),
        ("transposed valuation direction", "wx * x + wy * y", "wx * y + wy * x", "examples()"),
        ("wrong parameter ramification", "2 * (heights", "3 * (heights", "examples()"),
        ("wrong transverse derivative", "dx * y - dy * x", "dx * y + dy * x", "examples()"),
        ("Wronskian sign", "(r * y - v * j)", "(r * y + v * j)", "examples()"),
        ("Euler derivative lost", "r + v - 1", "r + v", "examples()"),
        ("root sign", "rad = F(-c, a)", "rad = F(c, a)", "examples()"),
        ("tree propagation", "units[g] = units[b] * F(c1, c0)", "units[g] = units[b] * F(c0, c1)", "examples()"),
        ("wrong Arf", "return dot(c & 15, c >> 4)", "return dot(c & 7, c >> 4)", "forms()"),
        ("missing quadratic term", "return dot(v & 15, v >> 4) ^ dot(c, v)", "return dot(c, v)", "forms()"),
        ("transvection condition", "if q(c, v) else", "if not q(c, v) else", "forms()"),
        ("break alternating form", "return ((v & 15) << 4) | (v >> 4)", "return v", "forms()"),
        ("discard diagonal", "step = table[a] ^ diag", "step = table[a]", "parabolic()"),
        ("asymmetric shear", "rows[k] |= 1 << j", "rows[k] |= 0", "parabolic()"),
        ("wrong theta coordinate", "d = h ^ (step << 4)", "d = h ^ step", "parabolic()"),
    ]
    for name, before, after, run in edits:
        check(src.count(before) == 1, "ambiguous mutation site: " + name)
        env = {}
        exec(compile(src.replace(before, after), "<variant>", "exec"), env)
        env["Refuted"] = Refuted
        challenge(name, lambda: exec(run, env))
    print("MUTATIONS killed=%d survived=0" % len(killed))
    for name in killed:
        print("KILL", name)


def main():
    check(sys.argv[1:] in ([], ["--mutate"]), "unsupported option")
    forms()
    lagrangians()
    hist = parabolic()
    ex = examples()
    print("Sp orbits 120 136; differences 256; Lagrangians 2295")
    print("Levi blocks 20160, pointwise quotient admits only the identity Levi block")
    print("shears by (rank,fixed),multiplicity:", hist)
    print("translations: all 16 subgroup images on each of 15 odd fibers")
    print("unrestricted invariant-fiber affine fixed counts 0 1 2 4 8; swap witness 4")
    print("lower hull: 18 unimodular facets, 21 internal and 12 boundary edges")
    for d, rows in enumerate(ex, 1):
        for i, (fixed, determinant, roots) in enumerate(rows, 1):
            print("delta", d, "row", i, "Q-rational", fixed, "absdet", determinant, "radicands", ",".join(roots))
    # Determine global counts from the witness constraints and exhaustive shears.
    for k, signs in (("Q", False), ("F5", False), ("F7", True)):
        for d, rows in enumerate(ex, 1):
            count = 72 if signs else sum(z[0] for z in rows)
            moves = 72 - count
            possible = {f for (r, f), n in hist if f >= count and 120 - f >= moves}
            wanted = 120 if count == 72 else 64
            check(possible == {wanted}, "global fixed-count inference")
            print(k, "delta", d, "global planes", wanted, "swapped pairs", (120 - wanted) // 2)
    if sys.argv[1:]:
        mutations()


if __name__ == "__main__":
    main()
