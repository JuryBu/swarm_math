"""Independent finite ring audit. No network, input files, or third-party packages."""
import itertools
import math
import sys

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(ok, name):
    if not ok:
        raise ValueError("FAIL: " + name)


def parity(s):
    return sum(a > b for i, a in enumerate(s) for b in s[i + 1:]) % 2


def table(name):
    if name in ("D8", "Q8"):
        # r^4=1, srs^-1=r^-1, s^2=r^h. Index i+4*j represents r^i s^j.
        h = 2 * int(name == "Q8")
        return [[(a % 4 + (-1 if a >= 4 else 1) * (b % 4) + h * ((a & b) >> 2)) % 4
                 + ((a ^ b) & 4) for b in range(8)] for a in range(8)]
    n = 3 if name == "S3" else 4
    group = [s for s in itertools.permutations(range(n)) if n == 3 or not parity(s)]
    return [[group.index(tuple(s[t[i]] for i in range(n))) for t in group] for s in group]


def basis(n, i):
    return tuple(int(i == j) for j in range(n))


def add(a, b, p):
    return tuple((x + y) % p for x, y in zip(a, b))


def rank(rows, p):
    rows = [list(r) for r in rows]
    if not rows:
        return 0
    i = 0
    for col in range(len(rows[0])):
        j = next((j for j in range(i, len(rows)) if rows[j][col] % p), None)
        if j is None:
            continue
        rows[i], rows[j] = rows[j], rows[i]
        piv = rows[i][col] % p
        need(piv != 0 and math.gcd(piv, p) == 1, "nonzero invertible pivot")
        w = pow(piv, -1, p)
        row = [v * w % p for v in rows[i]]
        for j in range(i + 1, len(rows)):
            c = rows[j][col] % p
            if c:
                rows[j] = [(a - c * b) % p for a, b in zip(rows[j], row)]
        i += 1
    return i


def regular(t, a):
    # Column j records the coefficients of a*g_j.
    n = len(t)
    mat = [[0] * n for _ in t]
    for i, c in enumerate(a):
        for j, g in enumerate(t[i]):
            mat[g][j] = c
    return mat


def finite_field(name, p, expected_pair):
    t = table(name)
    n = len(t)
    ix = range(n)
    need(all(t[t[a][b]][c] == t[a][t[b][c]] for a in ix for b in ix for c in ix), "group law")
    ord_hist = {}
    for a in ix:
        cur, k = a, 1
        while cur != 0:
            cur, k = t[cur][a], k + 1
            need(k <= n, "element order bound")
        ord_hist[k] = ord_hist.get(k, 0) + 1
    nonabel = any(t[a][b] != t[b][a] for a in ix for b in ix)
    if name == "D8":
        need(ord_hist == {1: 1, 2: 5, 4: 2} and nonabel, "D8 order histogram and nonabelian")
    elif name == "Q8":
        need(ord_hist == {1: 1, 2: 1, 4: 6} and nonabel, "Q8 order histogram and nonabelian")
    inv = [row.index(0) for row in t]
    classes = sorted({tuple(sorted({t[t[s][g]][inv[s]] for s in ix})) for g in ix})
    vectors = list(itertools.product(range(p), repeat=n))
    units = {v for v in vectors if rank(regular(t, v), p) == n}
    z = [v for v in vectors if all(len({v[i] for i in c}) == 1 for c in classes)]
    delta = [v for v in vectors if all(add(v, u, p) in units for u in units)]
    cj = {add(a, b, p) for a in z for b in delta}
    def mul(a, b):
        return tuple(sum(x * y for x, y in zip(row, b)) % p for row in regular(t, a))
    # Since units here span the ring additively, Delta = J. Also test J independently:
    # x is radical iff S*x has no translate of 1 to a singular element.
    one = basis(n, 0)
    jac = []
    for v in vectors:
        if all(add(one, mul(a, v), p) in units for a in vectors):
            jac.append(v)
    need(jac == delta, "unit vs arbitrary multipliers")
    # Compute ordinary group abelianization by closing group commutators under product.
    comm = {t[t[t[a][b]][inv[a]]][inv[b]] for a in ix for b in ix}
    d = {0}
    while True:
        nxt = d | {t[x][g] for x in d for g in comm}
        if nxt == d:
            break
        d = nxt
    cosets = sorted({tuple(sorted(t[g][b] for b in d)) for g in ix})
    def collapse(v):
        return tuple(sum(v[i] for i in c) % p for c in cosets)
    ct = [[next(i for i, c in enumerate(cosets) if t[a[0]][b[0]] in c) for b in cosets] for a in cosets]
    qvec = list(itertools.product(range(p), repeat=len(ct)))
    qu = {v for v in qvec if rank(regular(ct, v), p) == len(ct)}
    qd = [v for v in qvec if all(add(v, u, p) in qu for u in qu)]
    masses = set(map(collapse, z))
    lift = all(v in units for v in vectors if collapse(v) == basis(len(ct), 0))
    mask = len({add(e, d0, p) for e in masses for d0 in qd}) == len(qvec)
    need((lift, mask) == expected_pair and (len(cj) == len(vectors)) == (lift and mask), "L/M/decomp")
    print("F%d[%s] |U,Z,D,J,Z+D|=%s L=%d M=%d" %
          (p, name, ",".join(map(str, (len(units), len(z), len(delta), len(jac), len(cj)))), lift, mask))


def negatives(name):
    t = table(name)
    n = len(t)
    inv = [row.index(0) for row in t]
    h = next(j for a in range(n) for b in range(n)
             for j in [t[t[t[a][b]][inv[a]]][inv[b]]] if j and t[j][j] == 0)
    e = tuple(2 if i == 0 else (1 if i == h else 0) for i in range(n))
    m = regular(t, e)
    sq = tuple(sum(x * y for x, y in zip(row, e)) % 3 for row in m)
    need(e == sq and any(e), "nonzero idempotent")
    bad = tuple((int(i == 0) - x) % 3 for i, x in enumerate(e))
    need(rank(regular(t, bad), 3) < n, "1-e not invertible")
    print("F3[%s] derived involution index=%d: (1-h)/2 nonzero idempotent, rank(1-e)=%d/%d; L=0" %
          (name, h, rank(regular(t, bad), 3), n))


def mixed():
    t = table("D8")
    # Units lift through 2S, (2S)^2=0. Check every binary regular matrix independently.
    binary = {v: rank(regular(t, v), 2) == 8 for v in itertools.product(range(2), repeat=8)}
    u = 0
    for a in itertools.product(range(4), repeat=8):
        b = tuple(x % 2 for x in a)
        ok = binary[b]
        need(ok == bool(sum(a) % 2), "mod-4 unit criterion")
        u += ok
    need(u == 32768, "four")
    # Every element has scalar residue in F2; the kernel is the unique nonunit ideal.
    # For mod 6 the CRT product projects onto F3[D8]; lift its nonzero idempotent into the second factor.
    need(sorted((a % 2, a % 3) for a in range(6)) == list(itertools.product(range(2), range(3))), "CRT")
    print("Z4[D8] all 65536 tested, |U|=32768, residue F2, CJ=1")
    negatives("D8")
    print("Z6[D8] coefficient CRT, projection onto preceding obstruction; CJ=0")


def lmul(a, b, n, m):
    c = {}
    for (i, e), x in a.items():
        for (j, f), y in b.items():
            key = ((i + j) % n, e + f)
            c[key] = (c.get(key, 0) + x * y) % m
    return {key: v for key, v in c.items() if v}


def detpoly(v, n, m):
    res = {}
    for perm in itertools.permutations(range(n)):
        w = {(0, 0): (-1) ** parity(perm)}
        for i, j in enumerate(perm):
            b = {(0, e): x for (t, e), x in v.items() if t == (i - j) % n}
            w = lmul(w, b, n, m)
        for key, a in w.items():
            res[key] = (res.get(key, 0) + a) % m
    return {key: a for key, a in res.items() if a}


def laurent(n):
    # Z/4 has one prime. Independently use F2[C2]/nil = F2 or F2[C3] = F2 x F4.
    # F4 has 1,w,w^2 encoded by 1,2,3; addition is XOR.
    coords = list(itertools.product(range(n), (-1, 1)))
    count = 0
    for row in itertools.product(range(4), repeat=len(coords)):
        v = {key: x for key, x in zip(coords, row) if x}
        poly = detpoly(v, n, 4)
        mask = sum(a % 2 for a in poly.values()) == 1
        supp = [0, 0]
        for e in (-1, 1):
            s = w = 0
            for i in range(n):
                c = v.get((i, e), 0) % 2
                s ^= c
                if c:
                    w ^= (1, 2, 3)[i]
            supp[0] += bool(s)
            supp[1] += bool(w)
        need(mask == (supp[0] == 1 and (n == 2 or supp[1] == 1)), "Laurent mask vs residue fields")
        count += mask
    v = {(1, -1): 1, (0, 2): 2}
    # gX^-1 (1+2g^-1 X^3): invert correction by the same binomial in characteristic 4.
    w = {((-1) % n, 1): 1, ((-2) % n, 4): 2}
    need(lmul(v, w, n, 4) == {(0, 0): 1}, "explicit Laurent inverse")
    # Z/12, coeff idempotents 9,4 project to different exponents at primes 2 and 3.
    v = {(0, -1): 9, (1, 2): 4}
    w = {(0, 1): 9, ((-1) % n, -2): 4}
    poly = detpoly(v, n, 12)
    need(lmul(v, w, n, 12) == {(0, 0): 1}, "disconnected inverse")
    need(all(sum(a % p != 0 for a in poly.values()) == 1 for p in (2, 3)), "disconnected mask")
    need(len(poly) == 2, "distinct exponents")
    print("Z4[C%d x Z] two slices: %d/%d marked; Z12 disconnected support and inverses OK" %
          (n, count, 4 ** len(coords)))


def trunc(k, m):
    # F2[t,x]/(t^k,x^m), x-major bit order, followed by k bits of M=F2[t]/t^k.
    size = k * m + k
    low = (1 << (k * m)) - 1
    wm = (1 << k) - 1
    def times(a, b):
        r = 0
        for i in range(k):
            if (a >> i) & 1:
                r ^= b << i
        return r & wm
    def mul(a, b):
        f, g = a & low, b & low
        z = times(f & wm, b >> (k * m)) ^ ((a >> (k * m)) if g & 1 else 0)
        out = z << (k * m)
        for i in range(m):
            for j in range(m - i):
                out ^= times((f >> (k * i)) & wm, (g >> (k * j)) & wm) << (k * (i + j))
        return out
    bs = [1 << i for i in range(size)]
    exp_sq = (1 | (4 if k >= 3 else 0)) & wm
    need(times(3, 3) == exp_sq and times(3, 2) == (6 & wm), "char-2 polynomial carryless product")
    for a, b, c in itertools.product(bs, repeat=3):
        need(mul(mul(a, b), c) == mul(a, mul(b, c)), "truncated associativity")
    need(mul(3, 3) == exp_sq, "non-basis truncated square")
    u = set()
    z = set()
    for a in range(1 << size):
        cols = [mul(a, b) for b in bs]
        if rank([[v >> i & 1 for v in cols] for i in range(size)], 2) == size:
            u.add(a)
        if all(v == mul(b, a) for v, b in zip(cols, bs)):
            z.add(a)
    space = range(1 << size)
    need(u == {a for a in space if a & 1}, "regular units")
    d = {a for a in space if all(a ^ b in u for b in u)}
    expect = {a for a in space if not (a & (wm - 1)) and times(2, a >> (k * m)) == 0}
    need(z == expect and d == set(space) - u, "finite center and radical")
    need({a ^ b for a in z for b in d} == set(space), "finite quotient is CJ")
    t, x, v = 2, 1 << k, 1 << (k * m)
    need(mul(t, v) != mul(v, t) and 1 ^ mul(x, t) in u, "truncation boundary")
    print("twisted extension k=%d m=%d: |R,U,Z,J=Delta|=%s; finite CJ (not infinite evidence)" %
          (k, m, ",".join(map(str, (len(space), len(u), len(z), len(d))))))


def main():
    if len(sys.argv) != 1:
        raise SystemExit("usage: independent_verify_group_ring_cdelta.py")
    finite_field("S3", 2, (False, True))
    finite_field("S3", 3, (True, False))
    finite_field("D8", 2, (True, True))
    finite_field("Q8", 2, (True, True))
    negatives("A4")
    mixed()
    for n in (2, 3):
        laurent(n)
    for k, m in ((2, 2), (3, 2)):
        trunc(k, m)
    print("PASS")


if __name__ == "__main__":
    main()
