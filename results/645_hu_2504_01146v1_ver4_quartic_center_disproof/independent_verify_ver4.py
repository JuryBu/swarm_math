"""Clean-room finite checks over the two-element field, using column bitsets."""
import sys
from functools import reduce
from itertools import permutations
from operator import xor

sys.stdout.reconfigure(encoding="ascii", errors="strict", newline="\n")
sys.stderr.reconfigure(encoding="ascii", errors="strict", newline="\n")


def need(cond, label):
    if not cond:
        raise ValueError("FAIL: " + label)


def one(n):
    return tuple(1 << i for i in range(n))


def zero(n):
    return (0,) * n


def support(v):
    while v:
        b = v & -v
        yield b.bit_length() - 1
        v ^= b


def mv(a, v):
    return reduce(xor, (a[i] for i in support(v)), 0)


def mul(a, b):
    return tuple(mv(a, v) for v in b)


def add(*args):
    return tuple(reduce(xor, col) for col in zip(*args))


def comm(a, b):
    return add(mul(a, b), mul(b, a))


def tensor(a, b):
    return tuple(sum(y << (j * len(b)) for j in support(x))
                 for x in a for y in b)


def lift(a, d, side):
    da = comm(a, d)
    u = one(len(a))
    term = tensor(d, da) if side == 0 else tensor(da, d)
    return add(tensor(a, u), tensor(u, a), term)


def rank(cols):
    piv = {}
    for v in cols:
        while v:
            p = v.bit_length() - 1
            if p not in piv:
                piv[p] = v
                break
            v ^= piv[p]
    return len(piv)


def units(m, n):
    s = m + n + n
    d = tuple(1 << (j + n) if m <= j < m + n else 0 for j in range(s))
    es = [tuple(1 << r if j == c else 0 for j in range(s))
          for r in range(s) for c in range(s)]
    ds = [comm(d, a) for a in es]
    wrong = [0, 0]
    tests = len(es) ** 2
    noncommuting = 0
    side_diff = sum(lift(a, d, 0) != lift(a, d, 1) for a in es)
    for side in range(2):
        ts = [lift(a, d, side) for a in es]
        dts = [lift(v, d, side) for v in ds]
        for i, a in enumerate(es):
            for j, b in enumerate(es):
                p = comm(a, b)
                if side == 0 and p != zero(s):
                    noncommuting += 1
                forward = mul(ds[i], ds[j])
                backward = mul(ds[j], ds[i])
                base = comm(ts[i], ts[j])
                v = add(base, mul(dts[j], dts[i]))
                need(v == lift(add(p, backward), d, side), "relation")
                other = lift(add(p, forward), d, side)
                wrong[side] += v != other
                need(add(base, mul(dts[i], dts[j])) == other, "swapped pair")
    need(wrong[0] == wrong[1] and noncommuting > 0, "coverage")
    need((wrong[0] == 0) == (m == 0 and n == 1), "unilateral error control")
    need(side_diff > 0, "different tensor conventions tested")
    print("units m=%d n=%d pairs=%d noncommuting=%d pass=%d,%d"
          " one_sided_order_fail=%d,%d distinct_lifts=%d" %
          (m, n, tests, noncommuting, tests, tests, *wrong, side_diff))


def repeat(a, n, v):
    for _ in range(n):
        v = mv(a, v)
    return v


def determinant2(rows):
    k = len(rows)
    return sum(all(rows[j][i] for j, i in enumerate(p))
               for p in permutations(range(k))) & 1


def witness(h):
    mons = [(q, j) for q in range(2) for j in range(h + 1)]
    s = len(mons)
    pos = {v: j for j, v in enumerate(mons)}

    def bit(q, j):
        return 1 << pos[q, j] if (q, j) in pos else 0

    def tpos(q, j, z, k):
        return pos[q, j] * s + pos[z, k]

    x = tuple(bit(q + 1, j) for q, j in mons)
    b = tuple(bit(q, j + 1) for q, j in mons)
    c = tuple(bit(q, j + 2) for q, j in mons)
    d = tuple(bit(0, j + 1) if q else 0 for q, j in mons)
    e = (1,) + (0,) * (s - 1)
    need(mul(d, d) == zero(s) and rank(d) == h and s - 2 * rank(d) == 2,
         "Jordan types")
    need(comm(d, x) == b and b != zero(s) and comm(b, x) == zero(s)
         and mul(x, x) == comm(d, b) == zero(s), "witness")
    need(mul(d, e) == mul(e, d) == zero(s), "invariant projector")
    u = one(s)
    X, B, C, E = [lift(a, d, 0) for a in (x, b, c, e)]
    need(B == add(tensor(b, u), tensor(u, b)), "B diagonal")
    need(mul(X, X) == tensor(b, b), "X squared on every basis input")
    need(comm(X, B) == zero(s * s), "commuting pair")
    need(mul(b, b) == c and mul(B, B) == C, "extra letter")
    pure = add(tensor(x, u), tensor(u, x))
    for j in range(h + 1):
        for k in range(h + 1):
            ix = tpos(0, j, 0, k)
            need(X[ix] == pure[ix], "X on the u subspace")
    w = 1 << tpos(0, 0, 0, 1)
    need(mv(E, w) == w, "test vector")
    cols = {}
    for degree in range(1, h + 1):
        for i in range(degree + 1):
            j = degree - i
            def mon(v):
                return repeat(X, i, repeat(B, j, v))
            v = mon(w)
            col = mv(E, v) ^ mon(mv(E, w))
            decoded = 0
            for ix in support(v):
                l, r = divmod(ix, s)
                need(mons[r] != (0, 0), "second factor")
                need(sum(mons[l]) + sum(mons[r]) == degree + 1, "grading")
                if mons[l] != (0, 0):
                    decoded |= 1 << ix
            need(col == decoded, "projection")
            cols[i, j] = col
    expected = (h * (h + 3)) >> 1
    need(rank(cols.values()) == len(cols) == expected, "total rank")
    print("witness h=%d dim=%d rankD=%d columns=%d rank=%d T_C=T_B_squared" %
          (h, s, rank(d), len(cols), rank(cols.values())))
    if h == 4:
        rows = [tpos(0, 4, 0, 1), tpos(1, 3, 0, 1), tpos(0, 3, 0, 2),
                tpos(1, 2, 0, 2), tpos(0, 2, 0, 3)]
        minor = [[(cols[i, 4 - i] >> ix) & 1 for i in range(5)] for ix in rows]
        encoded = ["".join(map(str, row)) for row in minor]
        need(encoded == ["10000", "01000", "00100", "01010", "00001"]
             and determinant2(minor) == 1, "five square minor")
        cert = 1 << rows[-1]
        need(all(bool(v & cert) == (ij == (4, 0)) for ij, v in cols.items()),
             "isolated entry in all fourteen columns")
        count = 0
        triples = []
        for i in range(5):
            for j in range(5 - i):
                for k in range(5 - i - j):
                    if i + j + k == 0:
                        continue
                    v = repeat(X, i, repeat(B, j, repeat(C, k, w)))
                    col = mv(E, v) ^ v
                    full = repeat(X, i, repeat(B, j + 2 * k, w))
                    need(v == full, "C specialization")
                    need(bool(col & cert) == ((i, j, k) == (4, 0, 0)),
                         "enlarged quartic obstruction")
                    count += 1
                    triples.append(col)
        d2 = lift(d, d, 0)
        u2 = one(s * s)

        def lift3(a2, a):
            return add(tensor(a2, u), tensor(u2, a), tensor(d2, comm(a, d)))

        X3, B3, C3, E3 = [lift3(a2, a) for a2, a in ((X, x), (B, b), (C, c), (E, e))]
        need(mul(B3, B3) == C3, "cube extra letter")
        w3 = 1 << (tpos(0, 0, 0, 1) * s + pos[0, 1])
        need(mv(E3, w3) == w3, "cube test vector")
        cert3 = 1 << (tpos(0, 2, 0, 3) * s + pos[0, 1])
        piv202 = 1 << (tpos(0, 4, 0, 2) * s + pos[0, 2])
        triples3 = []
        for i in range(5):
            for j in range(5 - i):
                for k in range(5 - i - j):
                    if i + j + k == 0:
                        continue
                    v3 = repeat(X3, i, repeat(B3, j, repeat(C3, k, w3)))
                    col3 = mv(E3, v3) ^ v3
                    need(v3 == repeat(X3, i, repeat(B3, j + 2 * k, w3)), "cube C specialization")
                    need((col3 == 0) == ((i, j, k) == (0, 0, 4)), "cube C^4 zero")
                    need(bool(col3 & cert3) == ((i, j, k) == (4, 0, 0)), "cube isolated X^4")
                    if (i, j, k) == (2, 0, 2):
                        need(col3 == piv202, "cube (2,0,2) pivot")
                    triples3.append(col3)
        need(rank(triples) == 22 and rank(triples3) == 23, "square 22 vs cube 23")
        print("quartic minor=%s det=%d isolated=X^4" %
              (",".join(encoded), determinant2(minor)))
        print("enlarged quartic: triples=%d rank_on_w=%d isolated=X^4"
              % (count, rank(triples)))
        print("enlarged quartic cube: triples=%d nonzero_pairs=23 rank_on_w3=%d isolated=X^4"
              % (len(triples3), rank(triples3)))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    for m, n in ((0, 1), (1, 1), (0, 2), (2, 1)):
        units(m, n)
    for h in range(1, 7):
        witness(h)
    print("PASS")


if __name__ == "__main__":
    main()
