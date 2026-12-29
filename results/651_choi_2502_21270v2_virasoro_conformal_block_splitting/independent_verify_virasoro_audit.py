"""Independent rational checks for the two Virasoro audit statements. Python 3.9+."""
import sys
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(test, detail):
    if not test:
        raise ArithmeticError(str(detail))


def choose2(n):
    return n * (n - 1) // 2


@lru_cache(None)
def fusion(k, a, b):
    p = 2 * k + 1
    hi = min(a + b, 2 * p - a - b) - 1
    return tuple(sorted(min(j, p - j) for j in range(abs(a - b) + 1, hi + 1, 2)))


@lru_cache(None)
def weight(k, a):
    return Q(-(2 * k - a) * (a - 1), 2 * (2 * k + 1))


def central(k):
    p = 2 * k + 1
    c = Q(-2 * (k - 1) * (6 * k - 1), p)
    check(c == 1 - Q(6 * (p - 2) ** 2, 2 * p), ("c", k))
    return c


def triple(p, a, b, j):
    # Unfolded alcove: independently test triangle, parity, affine wall.
    return (a + b + j) % 2 == 1 and 2 * max(a, b, j) < a + b + j <= 2 * p - 1


def finite():
    t = Counter()
    for k in range(2, 19):
        labels = range(1, k + 1)
        p = 2 * k + 1
        c = central(k)
        for a in labels:
            for j in (a, p - a):
                check(weight(k, a) == Q((p - 2 * j) ** 2 - (p - 2) ** 2, 8 * p), ("Kac", k, a, j))
            channels = [j for j in labels if a in fusion(k, j, j)]
            r = len(channels)
            odd = a if a % 2 else p - a
            i = (odd - 1) // 2
            check(channels == list(range(i + 1, k + 1)), ("trace", k, a))
            det = r * (c * Q(1, 2) + weight(k, a)) - 12 * sum(weight(k, j) for j in channels)
            check(det == -r * (r - 1), ("genus1", k, a, det))
            t["one-point"] += 1
        for a, b in product(labels, repeat=2):
            expected = tuple(j for j in labels if triple(p, a, b, j) or triple(p, a, b, p - j))
            check(expected == fusion(k, a, b), ("fusion", k, a, b))
            t["fusion"] += 1
        for a, b, d, e in combinations_with_replacement(labels, 4):
            def common(u, v, w, z):
                return set(fusion(k, u, v)).intersection(fusion(k, w, z))

            parts = [common(a, b, d, e), common(a, d, b, e), common(a, e, b, d)]
            r = len(parts[0])
            check(all(len(ch) == r for ch in parts), ("channel ranks", k, a, b, d, e))
            degree = r * sum(weight(k, v) for v in (a, b, d, e))
            degree -= sum(weight(k, j) for ch in parts for j in ch)
            check(degree == -choose2(r), ("genus0", k, a, b, d, e, degree))
            t["four-point"] += 1
    return sorted(t.items())


def cohomology():
    # Laurent Cech quotient: both coordinate exponents strictly negative.
    dims = {m: sum(1 for a, b in product(range(-11, 0), repeat=2) if 4 * a + 6 * b == m)
            for m in range(-40, 41)}
    for m, h in dims.items():
        rhs = sum(1 for a in range(0, 11) if -10 - m - 4 * a >= 0 and (-10 - m - 4 * a) % 6 == 0)
        check(h == rhs and (m <= -10 or h == 0), ("Serre", m))
    check((dims[-10], dims[-12], dims[-14], dims[-16], dims[-22]) == (1, 0, 1, 1, 2), "weighted samples")
    return tuple((m, h) for m, h in dims.items() if h)


# Full coefficient arrays, never interpolation or evaluation at floating points.
class P(tuple):
    def __new__(cls, *coeff):
        a = list(map(Q, coeff))
        while a and a[-1] == 0:
            a.pop()
        return tuple.__new__(cls, a)

    def __add__(self, v):
        if not isinstance(v, P):
            v = P(v)
        n = max(len(self), len(v))
        return P(*((self[i] if i < len(self) else 0) + (v[i] if i < len(v) else 0) for i in range(n)))

    __radd__ = __add__

    def __neg__(self):
        return P(*(-c for c in self))

    def __sub__(self, v):
        return self + (-v)

    def __mul__(self, v):
        if not isinstance(v, P):
            v = P(v)
        arr = [0] * (len(self) + len(v))
        for i, a in enumerate(self):
            for j, b in enumerate(v):
                arr[i + j] += a * b
        return P(*arr)

    __rmul__ = __mul__


@lru_cache(None)
def H(a):
    return P(Q(1 - a, 2), Q(a * a - 1, 2))


@lru_cache(None)
def rank(k, labs):
    if not labs:
        return 1
    bag = {1: 1}
    for a in labs:
        z = Counter()
        for b, w in bag.items():
            for j in fusion(k, a, b):
                z[j] += w
        bag = z
    return bag.get(1, 0)


def graph(A):
    n = len(A)
    I = set(range(n))
    k = max(2, 1 + sum(a - 1 for a in A))
    h = [H(a) for a in A]
    r = rank(k, A)
    splits = list(combinations(range(n), 2))
    if n == 4:
        splits = [u for u in splits if 0 in u]
    z, ch = {}, {}
    top = sum(h, P())
    graph2 = sum((p * p for p in h), P()) + 4 * sum((h[i] * h[j] for i, j in combinations(I, 2)), P())
    graph2 = graph2 * (r * Q(1, 2))
    for pair in splits:
        a, b = (A[i] for i in pair)
        rest = tuple(sorted(I.difference(pair)))
        tail = tuple(A[i] for i in rest)
        ch[pair] = []
        z[pair] = P()
        for j in fusion(k, a, b):
            mult = rank(k, tail + (j,))
            if not mult:
                continue
            ch[pair].append(j)
            z[pair] += H(j) * mult
            if n == 5:
                # Only the four-point vertex carries psi-classes under this gluing map.
                graph2 -= (H(j) * sum((h[i] for i in rest), P()) + H(j) * H(j) * Q(1, 2)) * mult
    if n == 4:
        out = r * top - sum(z.values(), P())
        check(out == P(-choose2(r)), ("symbolic curve", A, out))
        return r, (out,), P(), P()
    # The ten boundary curves generate Pic, with self-intersection -1, disjoint pairs meeting once.
    def inter(U, V):
        return -1 if U == V else int(not set(U).intersection(V))

    div = {}
    for U in splits:
        div[U] = r * sum((h[i] for i in I.difference(U)), P())
        div[U] -= sum((z[V] * inter(U, V) for V in splits), P())
    for U, V in combinations(splits, 2):
        if inter(U, V) == 1:
            center = A[next(iter(I.difference(U, V)))]
            for j, l in product(ch[U], ch[V]):
                if center in fusion(k, j, l):
                    graph2 += H(j) * H(l)
    # Independently expand psi_i into boundary classes, choosing two other anchors for the psi relation.
    linear = {U: -dp for U, dp in z.items()}
    for i in sorted(I):
        a, b, j, l = sorted(I.difference((i,)))
        for U in ((i, j), (i, l), (a, b)):
            linear[tuple(sorted(U))] += r * h[i]
    for U in splits:
        v = sum((linear[V] * inter(U, V) for V in splits), P())
        check(v == div[U], ("boundary basis", A, U, v, div[U]))
    square = sum((linear[U] * div[U] for U in splits), P())
    c2 = square * Q(1, 2) - graph2
    pols = list(div.values()) + [graph2, c2]
    check(all(len(u) <= 1 for u in pols), ("nonconstant", A, pols))
    check(all(not u or u[0].denominator == 1 for u in list(div.values()) + [c2]), ("integrality", A))
    return r, tuple(div.values()), graph2, c2


def pretty(p):
    return str(p[0]) if p else "0"


def main():
    print("finite", finite())
    print("H1 nonzero on [-40,40]", cohomology())
    for n in (4, 5):
        cnt, nr = 0, 0
        for A in combinations_with_replacement(range(1, 6), n):
            r, _, _, _ = graph(A)
            cnt += 1
            nr += int(r > 1)
        print("symbolic stable trees", n, "label multisets", cnt, "rank>1", nr)
    for A in ((2, 2, 2, 2), (3, 3, 3, 3), (2, 2, 2, 2, 3), (3, 3, 3, 3, 3)):
        r, D, u, v = graph(A)
        print("A", A, "rank", r, "c1 boundary degrees", tuple(map(pretty, D)), "int ch2,c2", pretty(u), pretty(v))
    print("all x^1,x^2 coefficients vanish in the tested stable classes; numerical tests are not general proofs")


if __name__ == "__main__":
    main()
