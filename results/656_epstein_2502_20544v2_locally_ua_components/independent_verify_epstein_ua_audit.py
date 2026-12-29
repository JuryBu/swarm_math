"""Finite certificates for an independent audit. No external dependencies or network.
A fixed jet at the origin CANNOT certify that -t is not nilpotent. See star().
"""
import sys
from collections import Counter, defaultdict
from itertools import combinations, product

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def require(b, message):
    if not b:
        raise ValueError(message)


def dot(a, b):
    return sum(i * j for i, j in zip(a, b))


def cross(a, b):
    return tuple(a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3] for i in range(3))


def det(a, b, c):
    return dot(cross(a, b), c)


def toric():
    rays = {i: v for i, v in enumerate(((1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1),
                                        (-1, -1, 0), (0, -1, -1), (-1, 0, -1)), 1)}
    cones = [tuple(map(int, s)) for s in "123 127 136 167 235 257 356 456 457 467".split()]
    require(set(rays) == set().union(*map(set, cones)) and len(set(cones)) == 10, "cone inventory")
    signs = [det(*(rays[i] for i in c)) for c in cones]
    require(all(abs(d) == 1 for d in signs), "not unimodular")
    walls = defaultdict(list)
    for c in cones:
        for w in combinations(c, 2):
            walls[w].append(next(iter(set(c) - set(w))))
    require(len(walls) == 15 and all(len(a) == 2 for a in walls.values()), "unpaired facet")
    # A separator vanishes on the common face and has opposite strict signs elsewhere.
    # This checks proper geometric intersection even for NON-adjacent cones.
    ns = list(product(range(-4, 5), repeat=3))
    pairs = 0
    for c, d in combinations(map(set, cones), 2):
        def separates(n):
            return (all(dot(n, rays[i]) == 0 for i in c & d)
                    and all(dot(n, rays[i]) > 0 for i in c - d)
                    and all(dot(n, rays[i]) < 0 for i in d - c))
        require(any(map(separates, ns)), "improper intersection")
        pairs += 1
    relations = {}
    for (i, j), (a, b) in sorted(walls.items()):
        x, y, z, v = (rays[t] for t in (i, j, a, b))
        h = det(x, y, z)
        require(det(x, y, v) == -h, "cones on same side")
        row = [0] * 7
        row[i - 1], row[j - 1] = -det(v, y, z) * h, -det(x, v, z) * h
        row[a - 1] = row[b - 1] = 1
        require(all(sum(row[t-1] * r[k] for t, r in rays.items()) == 0 for k in range(3)), "wall relation")
        relations[i, j] = tuple(row)
    critical = [(1, 7), (2, 5), (3, 6)]
    expected = [(-1, 1, 0, 0, 0, 1, -1), (0, -1, 1, 0, -1, 0, 1), (1, 0, -1, 0, 1, -1, 0)]
    require([relations[w] for w in critical] == expected, "incorrect signs or indexing")
    require(all(sum(a) == 0 for a in zip(*expected)), "positive dual certificate")
    print("fan: 7 rays; signs", *signs, "; proper pairs", pairs, "; two-sided walls", len(walls))
    for wall, rel in relations.items():
        print("wall %s%s:" % wall, *rel)
    print("strict wall sum: 17 + 25 + 36 = 0; multiplier vector (1,1,1)")


def weight(d):
    return sum(d[:2]) - sum(d[2:])


def symbolic():
    f = {(1, 0, 0, 2): 1, (0, 1, 2, 0): -1}
    require({weight(d) for d in f} == {-1}, "wrong torus weight")
    require(all(sum(d[:2]) == 1 and sum(d[2:]) > 0 for d in f), "vertex vanishing")
    # Primitive linear form over k[z0,z1]: its coefficient monomials have gcd 1.
    require(list(f.values()) == [1, -1] and len({d[:2] for d in f}) == 2, "primitive form")
    require(tuple(min(d[i] for d in f) for i in (2, 3)) == (0, 0), "nontrivial content")
    n = Counter()
    for d in product(range(6), repeat=4):
        w = weight(d)
        if w:
            require(sum(d) > 0 and sum(d[:2] if w > 0 else d[2:]) > 0, "vertex test")
            n["nonzero"] += 1
        else:
            # Construct a 2x2 matrix of exponents with the prescribed row and column sums.
            a, b, c, h = d
            x = min(a, c)
            y, z, t = a - x, c - x, b - c + x
            require(min(x, y, z, t) >= 0 and (x + y, z + t, x + z, y + t) == d, "balanced monomial")
            n["balanced"] += 1
    print("F: weight -1; primitive linear form; exponent cube 0..5:", dict(sorted(n.items())))


def field(q):
    if q != 4:
        return lambda a, b: (a + b) % q, lambda a, b: (a * b) % q, lambda a: (-a) % q

    def gf4(a, b):
        v = (a if b & 1 else 0) ^ ((a << 1) if b & 2 else 0)
        return v ^ 7 if v & 4 else v
    return lambda a, b: a ^ b, gf4, lambda a: a


def field_tests(q):
    add, mul, neg = field(q)

    def sub(a, b):
        return add(a, neg(b))

    def power(a, n):
        v = 1
        for _ in range(n):
            v = mul(v, a)
        return v

    def inv(a):
        require(a != 0, "division by zero")
        v = power(a, q - 2)
        require(mul(v, a) == 1, "bad inverse")
        return v

    def value(a, b, c, d):
        return sub(mul(a, mul(d, d)), mul(b, mul(c, c)))

    def outer(a, b, c, d):
        return (mul(a, c), mul(a, d), mul(b, c), mul(b, d))

    def scale(v, k):
        a, b, c, d = v
        return (mul(a, k), mul(b, k), mul(c, inv(k)), mul(d, inv(k)))

    orbits = Counter()
    sections = {}
    pts = list(product(range(q), repeat=4))
    for v in pts:
        m, f = outer(*v), value(*v)
        if any(m):
            orbits[m] += 1
        else:
            require(f == 0, "vertex test")
        require(mul(m[0], m[3]) == mul(m[1], m[2]), "determinantal relation")
        for k in range(1, q):
            b = scale(v, k)
            require(outer(*b) == m and value(*b) == mul(inv(k), f), "torsor action")
        if f:
            normal = scale(v, f)
            require(outer(*normal) == m and value(*normal) == 1, "gauge")
            require(sections.setdefault(m, normal) == normal, "two normal forms")
    target = {m for m in pts if any(m) and mul(m[0], m[3]) == mul(m[1], m[2])}
    require(target == set(orbits) and set(orbits.values()) == {q-1} and sections, "orbit coverage")
    glue = 0
    for a, b in product(range(1, q), repeat=2):
        # Laurent-unit model (X^(q-1),1), where the two boundary evaluations X=a,b may coincide.
        # Its inverse is (X^(-(q-1)),1). The exponents remain formal, not polynomial functions on F_q.
        m = q - 1
        require(m > 0 and power(a, m) == power(b, m) == power(inv(a), m) == power(inv(b), m) == 1,
                "two-point gluing or inverse")
        glue += 1
    for c in (0, 1):
        other = sub(1, c)
        scale_factor = inv(sub(other, c))
        require(mul(scale_factor, sub(other, c)) == 1 and mul(scale_factor, sub(c, c)) == 0, "missed point")
    print("F_%d: rank-one matrices %d, gauge representatives %d, boundary pairs %d"
          % (q, len(orbits), len(sections), glue))


def jetmul(a, b, p):
    return tuple(sum(a[i] * b[k-i] for i in range(k+1)) % p for k in range(len(a)))


def star():
    sizes = (2, 3, 5, 11)
    for n in sizes:
        p = 3
        one = (1,) + (0,) * (n-1)
        zero = (0,) * n
        t = (0, 1) + (0,) * (n-2)
        u0 = (1, p-1) + (0,) * (n-2)
        require(jetmul(u0, (1,) * n, p) == one, "wrong geometric-series inverse")
        power = one
        for i in range(1, n + 1):
            power = jetmul(power, t, p)
            require((power == zero) == (i == n), "incorrect origin nilpotency index")
        # Keep a SECOND support point as well as the length-n jet at zero.
        # F3[t]/(t^n*(t-2)) = F3[t]/(t^n) x F3 via evaluation at 2.
        # Star-glue ten copies by the constant term of the first factor.
        a = [(u0, (1-2) % p)] + [(one, 1)] * 9
        b = [((1,) * n, 2)] + [(one, 1)] * 9
        require({j[0] for j, residue in a + b} == {1}, "origin mismatch")
        require(all(jetmul(j, k, p) == one and r*s % p == 1 for (j, r), (k, s) in zip(a, b)), "not units")
        diff = [((j[0]-1) % p, (r-1) % p) for j, r in a]
        require(all(o == 0 for o, r in diff) and diff[0][1] != 0, "no residue-field witness")
    print("star: one-point jet nilpotency indices", *sizes, "; two-point truncations: nonunit/nonnilpotent")


def main():
    toric()
    symbolic()
    for q in (2, 3, 4, 5, 7):
        field_tests(q)
    star()
    print("PASS")


if __name__ == "__main__":
    main()
