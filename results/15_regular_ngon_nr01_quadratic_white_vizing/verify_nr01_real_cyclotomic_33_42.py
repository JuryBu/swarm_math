"""Exact facet-capacity and field-stratum certificates. Python 3.9+, standard library."""
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import comb, factorial, gcd, isqrt


# n, a, prime, primitive nth root, counts of closures with split cap 2,3,4,5
TABLE = (
    (33, 10, 1000033, 594238, (704, 2112, 497, 0)),
    (34, 13, 1030439, 339829, (0, 120, 4480, 0)),
    (35, 6, 1060781, 625377, (276, 2888, 1647, 0)),
    (36, 17, 1090909, 145535, (1764, 514, 36, 0)),
    (37, 6, 1121249, 176107, (0, 0, 7140, 0)),
    (39, 14, 1182403, 499259, (1300, 3640, 691, 0)),
    (40, 9, 1212121, 1020074, (588, 3096, 952, 0)),
    (40, 11, 1212121, 1020074, (380, 2986, 1987, 0)),
    (40, 19, 1212121, 1020074, (2560, 651, 40, 0)),
    (41, 9, 1242629, 667737, (0, 0, 9880, 0)),
    (42, 13, 1272811, 133972, (1124, 2622, 421, 24)),
)
# Dihedral orbit -> (independent quadruple; strict positive and negative sidedness labels).
SIDES = {
    (0, 1, 3, 5, 40): ((0, 1, 3, 5), 41, 39),
    (0, 2, 5, 7, 10): ((0, 2, 5, 10), 9, 41),
    (0, 3, 7, 23, 26): ((0, 3, 7, 23), 16, 41),
    (0, 3, 10, 26, 29): ((0, 3, 10, 26), 16, 41),
}


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def isprime(p):
    return p >= 2 and all(p % j for j in range(2, isqrt(p) + 1))


def involutions(n):
    return tuple(a for a in range(2, (n + 1) // 2) if gcd(a, n) == 1 and a * a % n in (1, n - 1))


def dft(n, a, p, w):
    require(isprime(p), "composite modulus")
    require(pow(w, n, p) == 1 and all(pow(w, k, p) != 1 for k in range(1, n)), "root order")
    require(a in involutions(n), "wrong involution")
    return tuple((1,) + tuple(pow(w, (j * k) % n, p) for k in (1, -1, a, -a)) for j in range(n))


def reduced(rows, p):
    a = [list(x) for x in rows]
    piv = []
    for j in range(len(a[0])):
        m = len(piv)
        h = next((i for i in range(m, len(a)) if a[i][j]), None)
        if h is None:
            continue
        a[m], a[h] = a[h], a[m]
        u = pow(a[m][j], p - 2, p)
        a[m] = [(c * u) % p for c in a[m]]
        for i in range(len(a)):
            if i != m and a[i][j]:
                u = a[i][j]
                a[i] = [(c - u * b) % p for c, b in zip(a[i], a[m])]
        piv.append(j)
    return a, piv


def normal(rows, p):
    a, piv = reduced(rows, p)
    if len(piv) != 4:
        return None
    free = next(j for j in range(5) if j not in piv)
    v = [0] * 5
    v[free] = 1
    for i, j in enumerate(piv):
        v[j] = -a[i][free] % p
    return tuple(v)


def periods(n, a):
    return sorted({gcd(n, a - 1), gcd(n, a + 1)} | ({2} if n % 2 == 0 else set()))


def cap(I, n, ps):
    out = len(I)
    for h in ps:
        if h < 2:
            continue
        d = n // h
        cost = 0
        for j in range(d):
            v = {i for i in I if i % d == j}
            if v:
                cost += 1
                if h > 2 and any((i + d) % n in v for i in v):
                    cost += 1
        out = min(cost, out)
    return out


def splitcap(I, n, ps):
    out = cap(I, n, ps)
    if out > 4:
        for h in ps:
            d = n // h
            for j in range(d):
                v = {i for i in I if i % d == j}
                if len(v) >= 3:
                    out = min(out, cap(v, n, ps) + cap(I - v, n, ps))
    return out


def dihedral(S, n):
    return min(tuple(sorted((s * (i - b)) % n for i in S)) for s in (1, -1) for b in S)


def sweep(n, a, p, w):
    X = dft(n, a, p, w)
    require(len(reduced(X[:5], p)[1]) == 5, "global rank not certified")
    planes = set()
    for c in combinations(X[1:], 3):
        v = normal((X[0],) + c, p)
        if v is not None:
            planes.add(v)
    ps = periods(n, a)
    H = Counter()
    bad = set()
    for v in planes:
        I = {i for i, x in enumerate(X) if sum(a0 * b0 for a0, b0 in zip(x, v)) % p == 0}
        u = splitcap(I, n, ps)
        H[u] += 1
        if u >= 5:
            for S in combinations(sorted(I), 5):
                if 0 in S and cap(S, n, ps) >= 5:
                    bad.add(dihedral(S, n))
    return H, bad


def atan_partial(q, k):
    return sum(Fraction((-1) ** j, (2 * j + 1) * q ** (2 * j + 1)) for j in range(k))


def near(x, M):
    return x.numerator * M // x.denominator


def arc(n):
    M = 10 ** 24
    plo = 16 * atan_partial(5, 28) - 4 * atan_partial(239, 29)
    phi = 16 * atan_partial(5, 29) - 4 * atan_partial(239, 28)
    t, u = 2 * plo / n, 2 * phi / n
    require(0 < t <= u < 1, "seed domain")
    def series(x, k, f):
        return sum((-1) ** j * x ** (2 * j + f) / factorial(2 * j + f) for j in range(k))
    c = near(series(u, 12, 0), M), near(series(t, 13, 0), M) + 1
    s = near(series(t, 12, 1), M), near(series(u, 13, 1), M) + 1
    def mul(a, b):
        q = [i * j for i in a for j in b]
        return min(q) // M, -((-max(q)) // M)
    def add(a, b):
        return a[0] + b[0], a[1] + b[1]
    def minus(a):
        return -a[1], -a[0]
    cs = [((M, M), (0, 0))]
    for dummy in range(1, n):
        x, y = cs[-1]
        cs.append((add(mul(x, c), minus(mul(y, s))), add(mul(x, s), mul(y, c))))
    return M, cs


def det_interval(R, ids):
    bounds = [0, 0]
    for perm in permutations(range(5)):
        odd = sum(perm[q] > perm[r] for q in range(5) for r in range(q + 1, 5)) % 2
        lo = hi = 1
        for j, y in enumerate(perm):
            l0, u0 = R[ids[j]][y]
            x = lo * l0, lo * u0, hi * l0, hi * u0
            lo, hi = min(x), max(x)
        bounds[0] += -hi if odd else lo
        bounds[1] += -lo if odd else hi
    return tuple(bounds)


def certify_sides(n, a, S, witness, R):
    b, i, j = witness
    require(len(set(b)) == 4 and set(b) <= set(S), "witness base")
    require(all(0 <= k < n for k in b + (i, j)), "witness labels")
    require(det_interval(R, b + (i,))[0] > 0 and det_interval(R, b + (j,))[1] < 0, "orientation certificate")


def fmax(m, d):
    if d == 0:
        return 1
    k = d // 2
    if d % 2:
        return 2 * comb(m - k - 1, k)
    return comb(m - k, k) + comb(m - k - 1, k - 1)


def test_controls(R):
    pos = neg = 0
    def positive(v):
        nonlocal pos
        require(v, "positive control")
        pos += 1
    def negative(v):
        nonlocal neg
        require(not v, "negative control")
        neg += 1
    def rejects(fun):
        try:
            fun()
        except ValueError:
            return True
        return False
    positive(tuple(fmax(10, d) for d in range(2, 10)) == (10, 16, 35, 42, 50, 40, 25, 10))
    positive(tuple(fmax(10, 9 - h) for h in (0, 1, 2, 3)) == (10, 25, 40, 50))
    positive(involutions(38) == () and involutions(40) == (9, 11, 19))
    positive(dihedral((2, 5, 7), 33) == dihedral((3, 0, 31), 33))
    positive(cap({0, 3}, 33, (11,)) == 2)
    positive(cap({0, 6}, 33, (11,)) == 1)
    positive(cap(set(range(0, 33, 3)), 33, (11,)) == 2)
    positive(cap({0, 17}, 34, (2,)) == 1)
    positive(cap({0, 1, 2}, 7, ()) == 3)
    positive(splitcap({0, 3, 7, 8, 13, 14, 18, 21, 23, 28, 33}, 35, (5, 7)) <= 4)
    positive(all(gcd(n, k) == 1 for n, a, p, w, tab in TABLE for k in (1, a)))
    positive(len({p for n, a, p, w, tab in TABLE}) == 9)
    positive(len({(n, a) for n, a, p, w, tab in TABLE}) == 11)
    positive(tuple(sum(gcd(n, i) == 1 for i in range(n)) // 2 for n in range(33, 43)) == (10, 8, 12, 6, 18, 9, 12, 8, 20, 6))
    positive(all(fmax(10, d) < 41 for d in (7, 8, 9)))
    positive(sum(comb(10, j) for j in (1, 2, 3)) == 175)
    positive(sum(comb(10, j) for j in (1, 2, 3, 4)) == 385)
    # Farkas elimination with +, -, and a zero row: y >= x, y <= 1, x >= -1.
    wtest = (1, -1, 0)
    ext = ((1, 1, 0), (0, 0, 1))
    positive(all(sum(a * b for a, b in zip(z, wtest)) == 0 for z in ext))
    def cut(z, x):
        return sum(a * b for a, b in zip(z, (-x, 1, x + 1)))
    positive(all(cut(z, x) >= 0 for z in ext for x in (-1, 0, 1)))
    negative(all(cut(z, -2) >= 0 for z in ext))
    negative(all(cut(z, 2) >= 0 for z in ext))
    for n, a, p, w, hist in TABLE:
        positive(len({pow(w, j, p) for j in range(n)}) == n)
        positive(not rejects(lambda: dft(n, a, p, w)))
        negative(not rejects(lambda: dft(n, a, p, 1)))
    for S, (B, i, j) in SIDES.items():
        positive(dihedral(S, 42) == S)
        negative(not rejects(lambda: certify_sides(42, 13, S, (B, j, i), R)))
        negative(not rejects(lambda: certify_sides(42, 13, S, (B, B[0], j), R)))
    for m in (6, 8, 9, 21, 25, 121, 341, 561):
        negative(isprime(m))
    X = dft(33, 10, 1000033, 594238)
    negative(normal((X[0],) * 4, 1000033) is not None)
    negative(not rejects(lambda: dft(33, 2, 1000033, 594238)))
    negative(not rejects(lambda: dft(33, 10, 1000035, 594238)))
    negative(cap({0, 3, 6}, 33, (11,)) == 3)
    negative(splitcap({0, 6}, 33, (11,)) == 2)
    negative(13 in involutions(33))
    negative(6 * 42 <= 10 * 21)
    # Exact rank-drop example: first four real rows of integral example span rank 4;
    # after reduction rank 3, but an extended ground flat still contains them all.
    rows = ((1, 0, 0, 0, 0), (1, 1, 0, 0, 0), (1, 0, 1, 0, 0), (1, 0, 0, 3, 0),
            (1, 0, 0, 0, 1), (1, 0, 0, 1, 0))
    positive(len(reduced(rows[:4], 7)[1]) == 4)
    positive(len(reduced(rows[:4], 3)[1]) == 3)
    v = normal(rows[:3] + (rows[4],), 3)
    positive(v is not None and all(sum(a * b for a, b in zip(r, v)) % 3 == 0 for r in rows[:4]))
    return pos, neg


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    actual = tuple((n, a) for n in range(33, 43) for a in involutions(n))
    require(actual == tuple((x[0], x[1]) for x in TABLE), "missing involution")
    M, cs = arc(42)
    R = [((M, M),) + cs[i] + cs[13 * i % 42] for i in range(42)]
    totals = 0
    for n, a, p, w, hist in TABLE:
        H, bad = sweep(n, a, p, w)
        require(sum(hist) == sum(H.values()) and tuple(H[i] for i in (2, 3, 4, 5)) == hist, "closure histogram")
        require(bad == (set(SIDES) if n == 42 else set()), "uncovered support orbit")
        for S in bad:
            certify_sides(n, a, S, SIDES[S], R)
        totals += sum(hist)
        print("n=%d a=%d p=%d omega=%d closures=%d support_cap=4" % (n, a, p, w, sum(hist)))
    pos, neg = test_controls(R)
    print("n=38 index_two=absent; total_closures=%d remaining_42_orbits=4 all_cut" % totals)
    print("positive_controls=%d negative_controls=%d; bounded field theorem PASS; no unrestricted rank claim" % (pos, neg))


if __name__ == "__main__":
    main()
