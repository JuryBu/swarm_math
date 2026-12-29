"""Finite skew braces on bit vectors; standalone exact replication and mutation tests."""
import sys

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def need(ok, reason):
    if not ok:
        raise Failure(reason)


def small():
    # Coordinates x*a+y*b of Example 7, encoded by x+4*y.
    n = 8
    coords = (0, 5, 4, 1, 2, 7, 6, 3)
    add = [[((a + b) % 4) + ((a ^ b) & 4) for b in range(n)] for a in range(n)]
    circ = [[0] * n for _ in range(n)]
    for i in range(8):
        for j in range(8):
            z = ((i & 3) + (1 if i < 4 else -1) * (j & 3)) % 4
            circ[coords[i]][coords[j]] = coords[z + ((i ^ j) & 4)]
    return add, circ


def ops(m, q, dmask=None, jmask=None):
    full = (1 << (m + 1)) - 1
    if dmask is None:
        dmask = full
    if jmask is None:
        jmask = full >> 1

    def d(x):
        return (x << 1) & dmask

    def a(x):
        return x ^ ((x << 1) & jmask)

    def ap(k, x):
        for _ in range(k % q):
            x = a(x)
        return x

    def f(i, x):
        y = 0
        for _ in range(i):
            y ^= x
            x = a(x)
        return y

    return d, a, ap, f


def family(m, seed=1, drop_d=0, drop_j=0, inverse=True, drift=True):
    dim = m + 1
    v = 1 << dim
    q = 2 << (max(2, m) - 1).bit_length()
    n = v * q
    d, _, ap, f = ops(m, q, (v - 1) & ~drop_d, ((v - 1) >> 1) & ~drop_j)
    u = [0]
    for k in range(q):
        u.append(u[-1] ^ (ap(k, seed) if k & 1 else 0))
    need(u[-1] == 0, "cyclic drift")
    p = [[ap(i, x) for x in range(v)] for i in range(q)]
    sums = [[f(i, x) for x in range(v)] for i in range(q)]
    add = []
    circ = []
    for x in range(n):
        i, a = divmod(x, v)
        pre = p[(-i if inverse else i) % q][a ^ (u[i] if drift else 0)]
        w = (seed if i & 1 else 0) ^ d(pre)
        ar, cr = [], []
        for y in range(n):
            j, b = divmod(y, v)
            t = ((i + j) % q) * v
            ar.append(t + (a ^ p[i][b]))
            cr.append(t + (a ^ p[i][b ^ sums[j][w]]))
        add.append(ar)
        circ.append(cr)
    return add, circ


def group(table):
    n = len(table)
    allx = set(range(n))
    inv = []
    for a, row in enumerate(table):
        need(set(row) == allx and row[0] == a and table[0][a] == a, "group rows/identity")
        b = row.index(0)
        need(table[b][a] == 0, "two-sided inverse")
        inv.append(b)
    for a, row in enumerate(table):
        for b, rb in enumerate(table):
            lhs = table[row[b]]
            for k, v in enumerate(rb):
                need(lhs[k] == row[v], "associativity")
    return inv


def closure(add, gens):
    gens = tuple(set(gens) - {0})
    have = {0}
    todo = [0]
    while todo:
        x = todo.pop()
        for y in gens:
            z = add[x][y]
            if z not in have:
                have.add(z)
                todo.append(z)
    return have


def series(init, step):
    seq = [init]
    while len(seq[-1]) > 1:
        sub = step(seq[-1])
        need(sub < seq[-1], "series failed strict descent")
        seq.append(sub)
    return seq


def verify(A, C, target):
    n = len(A)
    need(len(C) == n, "orders")
    inv = group(A)
    group(C)
    U = set(range(n))
    lam = [[A[inv[a]][v] for v in C[a]] for a in range(n)]
    for a, row in enumerate(C):
        ll = lam[a]
        for b, rb in enumerate(A):
            k = A[row[b]][inv[a]]
            for c, bc in enumerate(rb):
                need(row[bc] == A[k][row[c]], "brace distributivity")
                need(ll[bc] == A[ll[b]][ll[c]], "lambda is additive")
    st = [[A[lam[a][b]][inv[b]] for b in range(n)] for a in range(n)]
    comm = [[A[A[A[a][b]][inv[a]]][inv[b]] for b in range(n)] for a in range(n)]

    def span(table, s, t):
        return closure(A, (table[a][b] for a in s for b in t))

    left = series(U, lambda s: span(st, U, s))
    right = series(U, lambda s: span(st, s, U))
    square = right[1]
    low = series(U, lambda s: span(comm, s, U))
    sqlow = series(square, lambda s: span(comm, s, square))
    for got, want in zip((left, right, low, sqlow), target):
        need(got == want, "exact subgroups")
    kernel = {k for k in square if lam[k] == list(range(n))}
    for a in range(n):
        for b in range(n):
            ab = C[a][b]
            for y in range(n):
                need(lam[ab][y] == lam[a][lam[b][y]], "lambda composition")
                need(st[ab][y] == A[st[b][y]][st[a][y]], "opposite product law")
            need(all(comm[st[a][b]][s] == 0 for s in square), "defects centralize square")
        for s in square:
            need(lam[a][s] == s, "left square fixation")
            # Modulo K, s*a is the additive commutator [a,s].
            need(A[st[s][a]][inv[comm[a][s]]] in kernel, "commutator comparison")
    return [tuple(map(len, seq)) for seq in (left, right, low, sqlow)]


def expected(m):
    v = 1 << (m + 1)
    q = 2 << (max(2, m) - 1).bit_length()
    U, V, Z = set(range(v * q)), set(range(v)), {0}
    rr = [U] + [set(range(0, v, 1 << j)) for j in range(m + 2)]
    low = [U] + [set(range(0, v >> 1, 1 << j)) for j in range(1, m + 1)]
    return [U, V, Z], rr, low, [V, Z]


def exspec():
    U, V, Z = set(range(8)), {0, 2, 4, 6}, {0}
    return [U, V, Z], [U, V, {0, 4}, Z], [U, Z], [V, Z]


def symbolic():
    for m in range(1, 41):
        q = 2 << (max(2, m) - 1).bit_length()
        d, a, ap, f = ops(m, q)
        for i in range(m + 1):
            v = 1 << i
            jv = a(v) ^ v
            need(d(jv) == d(d(v)), "DJ=D^2")
            need(ap(q >> 1, v) == v and not f(q, v), "period and geometric sum")
            b = a(v)
            c = 0
            while b:
                c ^= b
                b = d(b)
            need(c ^ d(c) == a(v) and d(c) == d(v), "intertwiner and fixed defect")
        j = dvec = 1
        for _ in range(m - 1):
            j = a(j) ^ j
            dvec = d(dvec)
        need(j != 0 and a(j) == j, "exact short Jordan length")
        need(d(dvec) != 0 and d(d(dvec)) == 0, "exact long Jordan length")


def mutants():
    total = 0

    def kill(A, C, spec):
        nonlocal total
        try:
            verify(A, C, spec)
        except Failure:
            total += 1
            return
        raise Failure("surviving mathematical mutation")

    A, C = small()
    for tableside in (0, 1):
        for a in range(1, 8):
            b = 1 + (a % 7)
            c = 1 + (b % 7)
            M = [row[:] for row in (A, C)[tableside]]
            M[a][b], M[a][c] = M[a][c], M[a][b]
            kill(M if not tableside else A, M if tableside else C, exspec())
    for m in (1, 2):
        for j in range(m + 1):
            A, C = family(m, seed=0 if j == 0 else 1 << j)
            kill(A, C, expected(m))
        for j in range(1, m + 1):
            A, C = family(m, drop_d=1 << j)
            kill(A, C, expected(m))
    A, C = family(2, drop_j=2)
    kill(A, C, expected(2))
    A, C = family(2, drift=False)
    kill(A, C, expected(2))
    A, C = family(2)
    for j in range(1, 4):
        trg = list(expected(2))
        trg[1] = list(trg[1])
        trg[1][j] = set(trg[1][j]) - {1 << (j - 1)}
        kill(A, C, trg)
    for k in (0, 1, 2, 3):
        trg = list(expected(2))
        trg[k] = trg[k][:-1]
        kill(A, C, trg)
    return total


def main():
    need(sys.argv[1:] in ([], ["--mutate"]), "unknown arguments")
    symbolic()
    print("Jordan and normalization checks: m=1..40")
    print("Published order-8 brace:", verify(*small(), exspec()))
    for m in (1, 2, 3):
        print("Uniform family m=%d:" % m, verify(*family(m), expected(m)))
    if sys.argv[1:]:
        print("Rejected mathematical mutations:", mutants())


if __name__ == "__main__":
    main()
