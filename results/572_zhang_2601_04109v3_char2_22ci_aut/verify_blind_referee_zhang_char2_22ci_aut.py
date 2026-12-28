"""Blind arithmetic cross-check. All polynomial identities are exact; this is not a scheme proof."""
import sys
import itertools
import operator
import functools
import tempfile
import subprocess
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def ck(x, msg):
    if not x:
        raise Failure(msg)


def xor(xs):
    return functools.reduce(operator.xor, xs, 0)


class GF:
    def __init__(self, mod):
        self.d = mod.bit_length() - 1
        self.q = 1 << self.d

        def product(a, b):
            t = 0
            while b:
                if b & 1:
                    t ^= a
                a <<= 1
                if a & self.q:
                    a ^= mod
                b >>= 1
            return t

        self.m = [[product(a, b) for b in range(self.q)] for a in range(self.q)]
        self.inv = [0] + [row.index(1) for row in self.m[1:]]
        self.sqrt = [0] * self.q
        for a in range(self.q):
            self.sqrt[self.m[a][a]] = a

    def tr(self, a):
        vals = []
        for _ in range(self.d):
            vals.append(a)
            a = self.m[a][a]
        return xor(vals)


def rref(rows, F):
    a = [r[:] for r in rows]
    piv = []
    for j in range(len(a[0])):
        p = len(piv)
        i = next((i for i in range(p, len(a)) if a[i][j]), None)
        if i is None:
            continue
        a[p], a[i] = a[i], a[p]
        m = F.m[F.inv[a[p][j]]]
        a[p] = [m[c] for c in a[p]]
        for i, r in enumerate(a):
            if i != p and r[j]:
                m = F.m[r[j]]
                a[i] = [v ^ m[c] for v, c in zip(r, a[p])]
        piv.append(j)
    return a, piv


def null(rows, F):
    a, piv = rref(rows, F)
    b = []
    for j in range(len(a[0])):
        if j not in piv:
            v = [0] * len(a[0])
            v[j] = 1
            for h, p in enumerate(piv):
                v[p] = a[h][j]
            b.append(v)
    return b


def trim(x):
    while x and not x[-1]:
        x.pop()
    return x


def psum(x, y):
    return trim([a ^ b for a, b in itertools.zip_longest(x, y, fillvalue=0)])


def pmul(x, y, F):
    z = [0] * (len(x) + len(y))
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            z[i + j] ^= F.m[a][b]
    return trim(z)


def det(a, F):
    if not a:
        return [1]
    b = []
    for j, v in enumerate(a[0]):
        if v:
            k = [r[:j] + r[j + 1:] for r in a[1:]]
            b = psum(b, pmul(v, det(k, F), F))
    return b


def shift(f, b, F):
    out = []
    for v in reversed(f):
        out = psum(pmul(out, [b, 1], F), [v])
    return out


def lpoly(b):
    return [(b >> i) & 1 for i in range(b.bit_length())]


def multroot(p, root, F):
    return next((i for i, v in enumerate(shift(p, root, F)) if v), None)


def crossinv(e, F):
    # Polynomials, with all inverse entries put over z**e; independent cofactors.
    a = [[trim([int(i + j == e - 2), int(i + j == e - 1)]) for j in range(e)] for i in range(e)]
    den = det(a, F)
    ck(den == [0] * e + [1], "local determinant")
    for i, j in itertools.product(range(e), repeat=2):
        minor = [r[:i] + r[i + 1:] for r in a[:j] + a[j + 1:]]
        power = 2 * e - 2 - i - j
        pred = [0] * power + [1] if i + j >= e - 1 else []
        ck(det(minor, F) == pred, "exact inverse entry")


PARTS = ((3,), (2, 1), (1, 1, 1), (4,), (3, 1), (2, 2), (2, 1, 1), (1, 1, 1, 1),
         (5,), (4, 1), (3, 2), (3, 1, 1), (2, 2, 1), (2, 1, 1, 1), (1, 1, 1, 1, 1))


def orbits(part):
    # Rational branch plus Frobenius orbits, even when there are too few rational parameters.
    for es in itertools.product((0,) + tuple(set(part)), repeat=4):
        out = [(f, e) for f, e in zip((2, 3, 7, 11), es) if e]
        geom = [e for f, e in out for _ in range(f.bit_length() - 1)]
        if sorted(part) == sorted(geom) and any(f < 4 for f, e in out):
            return out
    raise Failure("missing orbit assignment")


def linear_quot(p, a, F):
    out = [0] * (len(p) - 1)
    tail = 0
    for i in range(len(p) - 1, 0, -1):
        tail = p[i] ^ F.m[a][tail]
        out[i - 1] = tail
    ck(p[0] == F.m[a][tail], "inexact linear quotient")
    return out


def expected_arf(den, data):
    # Sum over each geometric root a of den**2 * (s-a)**(1-2e), traced down.
    base = GF(3)
    full = pmul(den, den, base)
    expected = []
    for f, e in data:
        L = GF(f)
        a = f & 1 if L.d == 1 else 2
        p = full[:]
        for _ in range(2 * e - 1):
            p = linear_quot(p, a, L)
        expected = psum(expected, [L.tr(x) for x in p])
    return expected


def arf_slots(e, F):
    # Additional non-monomial diagonal data; compare projected cofactor sum to A*D.
    p = [[trim([int(i + j == e - 2), int(i + j == e - 1)]) for j in range(e)] for i in range(e)]
    rows = [[[1 + ((i + t) % (F.q - 1)), (2 * i + t) % F.q] for i in range(e)] for t in (0, 1)]
    ad = []
    for row in rows:
        accum = []
        for i, coeff in enumerate(row):
            accum = psum(accum, [0] * (2 * (e - 1 - i)) + coeff)
        ad.append(accum)
    sym = []
    for i, j in itertools.product(range(e), repeat=2):
        cof = det([r[:j] + r[j + 1:] for r in p[:i] + p[i + 1:]], F)
        diag = pmul(rows[0][i], rows[1][j], F)
        sym = psum(sym, pmul(diag, pmul(cof, cof, F), F))
    ck(trim(sym[:2 * e]) == trim(pmul(*ad, F)[:2 * e]), "Arf all slots")


def forms(data):
    n = sum((f.bit_length() - 1) * e for f, e in data)
    N = 2 * n
    Q = [[[0] * N for i in range(N)] for j in (0, 1)]
    offset = 0
    vert = None
    for f, e in data:
        L = GF(f)
        d = L.d
        alpha = (f & 1) if d == 1 else 2
        if d == 1:
            vert = n + offset + e - 1
        for i, k in itertools.product(range(e), range(d)):
            X = offset + i * d + k
            Y = X + n
            if i == e - 1:
                sq = L.m[1 << k][1 << k]
                Q[0][Y][Y] = L.tr(sq)
                Q[1][X][X] = L.tr(sq)
                Q[1][Y][Y] = L.tr(L.m[alpha][sq])
            for j, l in itertools.product(range(e), range(d)):
                H = n + offset + j * d + l
                raw = L.m[1 << k][1 << l]
                if i + j == e - 1:
                    Q[0][X][H] = L.tr(raw)
                    Q[1][X][H] = L.tr(L.m[alpha][raw])
                if i + j == e - 2:
                    Q[1][X][H] = L.tr(raw)
        offset += d * e
    return Q, vert


def quad(Q, v, F):
    m = F.m
    return xor(m[c][m[v[i]][v[j]]] for i, r in enumerate(Q) for j, c in enumerate(r) if c)


def polar(Q):
    return [[a ^ b for a, b in zip(r, s)] for r, s in zip(Q, zip(*Q))]


def pencilplus(Q, b, F):
    return [[v ^ F.m[b][w] for v, w in zip(r, s)] for r, s in zip(Q[1], Q[0])]


def regular(Q, f, e):
    # Direct geometric Jacobian test at one representative per absolute Frobenius orbit.
    L = GF(f)
    a = f & 1 if L.d == 1 else 2
    H = pencilplus(Q, a, L)
    rad = null(polar(H), L)
    ck(len(rad) == 2, "polar corank")
    v, w = rad
    c, b = L.sqrt[quad(H, w, L)], L.sqrt[quad(H, v, L)]
    P = [L.m[c][x] ^ L.m[b][y] for x, y in zip(v, w)]
    ck(any(P) and not quad(H, P, L) and quad(Q[0], P, L), "geometric vertex")
    crossinv(e, L)


def pf_arf(Q, F):
    # Matrix of the cross pairing and its cofactors; this gives Arf = num / den**2.
    n = len(Q[0]) // 2
    A = [[trim([Q[1][i][j + n], Q[0][i][j + n]]) for j in range(n)] for i in range(n)]
    den = det(A, F)
    num = []
    for i, j in itertools.product(range(n), repeat=2):
        c = det([r[:j] + r[j + 1:] for r in A[:i] + A[i + 1:]], F)
        x = [Q[1][i][i], Q[0][i][i]]
        h = j + n
        y = [Q[1][h][h], Q[0][h][h]]
        term = pmul(pmul(x, y, F), pmul(c, c, F), F)
        num = psum(num, term)
    return den, num


def matmul(a, b, F):
    return [[xor(F.m[x][y] for x, y in zip(r, c)) for c in zip(*b)] for r in a]


def ident(g):
    return [[int(i == j) for j in range(g)] for i in range(g)]


def cartier(h, F, r):
    g = len(h) - 2
    # Basis s**j ds/h; C extracts square roots of odd-index coefficients of s**j h.
    M = []
    for i in range(g):
        row = []
        for j in range(g):
            k = 2 * i + 1 - j
            row.append(F.sqrt[h[k]] if 0 <= k < len(h) else 0)
        M.append(row)
    A = ident(g)
    ranks = []
    for _ in range(g + 1):
        A = matmul(M, [[F.sqrt[x] for x in row] for row in A], F)
        ranks.append(len(rref(A, F)[1]))
    ck(ranks[-1] == ranks[-2] == r - 1, "Cartier stable rank")
    # On polynomials, unite even and odd parts to check each semilinear column.
    for j in range(g):
        z = [0] * j + h
        odd = [F.m[row[j]][row[j]] for row in M]
        ck(trim(odd) == trim(z[1::2]), "Cartier columns")
    return M, ranks


def tangent(Q, F):
    N = len(Q[0])
    # I+eps*L; 4 pencil coefficient variables. Equate ALL quadratic coefficients.
    rows = []
    for h in (0, 1):
        B = polar(Q[h])
        for i in range(N):
            for j in range(i, N):
                row = [0] * (N * N + 4)
                for k in range(N):
                    row[k * N + j] ^= B[i][k]
                    if i != j:
                        row[k * N + i] ^= B[j][k]
                row[N * N + 2 * h] = Q[0][i][j]
                row[N * N + 2 * h + 1] = Q[1][i][j]
                rows.append(row)
    K = null(rows, F)
    # Projectivities quotient out the 1-dimensional scalar matrices.
    dim = len(K) - 1
    ck(dim == N // 2 - 1, "dual-number tangent dimension")
    # Explicit substitution on each kernel vector, diagonals AND pair sums.
    for vector in K:
        L = [vector[i * N:(i + 1) * N] for i in range(N)]
        for h in (0, 1):
            M = matmul(polar(Q[h]), L, F)
            a, b = vector[N * N + h * 2:N * N + h * 2 + 2]
            for i in range(N):
                for j in range(i, N):
                    lhs = M[i][j] ^ (M[j][i] if i != j else 0)
                    rhs = F.m[a][Q[0][i][j]] ^ F.m[b][Q[1][i][j]]
                    ck(lhs == rhs, "dual substitution")
    return dim


def deck(Q, F, vertex, scale):
    N = len(Q[0])
    n = N // 2
    v = [0] * N
    v[vertex] = scale
    diag = quad(Q[0], v, F)
    BI = polar(Q[0])
    image = []
    I = ident(N)
    for i, row in enumerate(I):
        b = xor(F.m[x][y] for x, y in zip(BI[i], v))
        u = F.m[b][F.inv[diag]]
        image.append([x ^ F.m[u][y] for x, y in zip(row, v)])
    for form in Q:
        for i, A in enumerate(image):
            ck(quad(form, A, F) == form[i][i], "deck diagonal")
            for j in range(i):
                S = [x ^ y for x, y in zip(A, image[j])]
                ref = form[j][j] ^ form[j][i] ^ form[i][i]
                ck(quad(form, S, F) == ref, "deck off-diagonal")
    ck(matmul(image, image, F) == I, "deck square")
    unionrank = len(rref(I[:n] + image[:n], F)[1])
    ck(unionrank == n + 1, "deck ruling parity")
    ck(all(Q[0][i][j] == 0 for i in range(n) for j in range(n)), "maximal isotropic")


def law():
    # Degree-zero divisor module mod 8 on a three-point orbit; S3 is nonabelian.
    # Pick a degree-class origin relative to an invariant degree convention.
    U = list(itertools.permutations(range(3)))
    c = (2, 0, 0)
    vals = [a for a in itertools.product(range(8), repeat=3) if sum(a) % 8 == 0]

    def act(p, x):
        return tuple(x[p.index(j)] for j in range(3))

    def add(x, y):
        return tuple((i + j) % 8 for i, j in zip(x, y))

    def prod(z, w):
        t, p = z
        v, q = w
        return add(t, act(p, v)), tuple(p[i] for i in q)

    E = [(t, p) for t in vals for p in U if add(add(t, t), c) == act(p, c)]
    ck(len(E) == 24, "extension fibers")
    identit = ((0, 0, 0), (0, 1, 2))
    table = {}
    for i in E:
        for j in E:
            a = prod(i, j)
            ck(a in E, "extension closure")
            table[i, j] = a
        ck(prod(identit, i) == i == prod(i, identit), "identity")
        ck(any(prod(i, j) == prod(j, i) == identit for j in E), "inverse")
    for i, j, k in itertools.product(E, repeat=3):
        ck(table[i, table[j, k]] == table[table[i, j], k], "associativity")


def geometric_deck_fibers(r):
    # In Pic^0 put P=[c0-w0], where w0 is ramified and c0 is not. Then iota(P)=-P.
    # Every 2-torsion point is a branch-difference mask; 2*w_i and c0+iota(c0) are fibers.
    # Use integral expressions in P before specialization: no assumption that P has infinite order.
    pairs = [(i, -i, h) for i in (0, 1) for h in range(1 << (r - 1))]
    for i, a, h in pairs:
        for j, b, k in pairs:
            sign = 1 - 2 * i
            u = a + sign * b
            w = h ^ k
            ij = i ^ j
            ck(2 * u == -2 * ij and (ij, u, w) in pairs, "geometric deck fibers")
            # Independently compose actions on x evaluated at P and two branch divisors.
            for x, v in ((1, 0), (0, h), (0, k)):
                image = a + sign * (b + (1 - 2 * j) * x), h ^ (k ^ v)
                ck(image == (u + (1 - 2 * ij) * x, w ^ v), "geometric affine action")


def run():
    F2 = GF(3)
    out = []
    for e, mod in itertools.product(range(1, 6), (3, 7, 11, 19)):
        arf_slots(e, GF(mod))
    for part in PARTS:
        data = orbits(part)
        Q, vertex = forms(data)
        n, r = sum(part), len(part)
        for f, e in data:
            regular(Q, f, e)
        den, num = pf_arf(Q, F2)
        ck(num == expected_arf(den, data), "Arf full trace numerator")
        for f, e in data:
            L = GF(f)
            a = f & 1 if L.d == 1 else 2
            ck(multroot(den, a, L) == e, "Pfaffian multiplicity")
            ck(multroot(num, a, L) == 1, "odd Arf pole")
        for mod in (3, 7, 11, 19):
            F = GF(mod)
            b = F.q - 1
            A = [Q[0], pencilplus(Q, b, F)]
            # Change the anisotropic square on each geometric radical over THIS ground field.
            for i in range(n):
                A[1][i][i] = F.m[b][A[1][i][i]]
            h, u = pf_arf(A, F)
            ck(h == shift(den, b, F) and len(h) == n + 1, "translated Pfaffian")
            ck(u == [F.m[b][x] for x in shift(num, b, F)], "scaled translated Arf numerator")
            M, ranks = cartier(h, F, r)
            d = tangent(A, F)
            geometric_deck_fibers(r)
            deck(A, F, vertex, b)
            out.append((part, F.q, data, h, u, M, ranks, d))
    ck(len(out) == 60, "coverage")
    law()
    return out


# mutation catalogue: each needle is unique in the preceding live source.
MUT = (
    ("local polynomial", "power = 2 * e - 2 - i - j", "power = 2 * e - 1 - i - j"),
    ("inverse boundary", "if i + j >= e - 1 else []", "if i + j > e - 1 else []"),
    ("diagonal packing", "(2 * (e - 1 - i)) + coeff", "(2 * i) + coeff"),
    ("cofactor square", "pmul(diag, pmul(cof, cof, F), F)", "pmul(diag, cof, F)"),
    ("Arf symmetry", "diag = pmul(rows[0][i], rows[1][j], F)", "diag = pmul(rows[0][i], rows[1][i], F)"),
    ("root denominator", "range(2 * e - 1):", "range(2 * e - 2):"),
    ("constant-field trace", "[L.tr(x) for x in p]", "[x for x in p]"),
    ("quadratic term", "Q[0][Y][Y] = L.tr(sq)", "Q[0][Y][Y] = 0"),
    ("vertex diagonal", "Q[1][X][X] = L.tr(sq)", "Q[1][X][X] = 0"),
    ("Jordan shift", "if i + j == e - 2:", "if i + j == e:"),
    ("eigenvalue weight", "Q[1][X][H] = L.tr(L.m[alpha][raw])", "Q[1][X][H] = L.tr(raw)"),
    ("pairing reversal", "if i + j == e - 1:", "if i == j:"),
    ("vertex direction", "L.m[c][x] ^ L.m[b][y]", "L.m[b][x] ^ L.m[c][y]"),
    ("Arf adjugate power", "pmul(x, y, F), pmul(c, c, F)", "pmul(x, y, F), c"),
    ("Arf dual summand", "h = j + n", "h = i + n"),
    ("Cartier shift", "k = 2 * i + 1 - j", "k = 2 * i - j"),
    ("Cartier root", "F.sqrt[h[k]] if 0 <= k", "h[k] if 0 <= k"),
    ("semilinear iterate", "F.sqrt[x] for x in row] for row in A", "x for x in row] for row in A"),
    ("polar diagonal", "row[k * N + j] ^= B[i][k]", "row[k * N + j] ^= 0"),
    ("off diagonal", "row[k * N + i] ^= B[j][k]", "row[k * N + i] ^= 0"),
    ("source dimension", "dim = len(K) - 1", "dim = len(K)"),
    ("pencil deformation", "row[N * N + 2 * h] = Q[0][i][j]", "row[N * N + 2 * h] = 0"),
    ("target deformation", "row[N * N + 2 * h + 1] = Q[1][i][j]", "row[N * N + 2 * h + 1] = 0"),
    ("deck inverse norm", "u = F.m[b][F.inv[diag]]", "u = b"),
    ("deck coefficient", "b = xor(F.m[x][y] for x, y in zip(BI[i], v))", "b = 0"),
    ("deck image", "x ^ F.m[u][y] for x, y in zip(row, v)", "F.m[u][y] for x, y in zip(row, v)"),
    ("ruling intersection", "I[:n] + image[:n]", "I[:n] + I[:n]"),
    ("semidirect action", "add(t, act(p, v)), tuple(p[i] for i in q)", "add(t, v), tuple(p[i] for i in q)"),
    ("Jacobian deck action", "u = a + sign * b", "u = a + b"),
    ("composition order", "tuple(p[i] for i in q)", "tuple(q[i] for i in p)"),
    ("fiber doubling", "add(add(t, t), c) == act(p, c)", "add(t, c) == act(p, c)"),
    ("inverse action", "tuple(x[p.index(j)] for j in range(3))", "tuple(x[p[j]] for j in range(3))"),
)


def mutate():
    source = Path(__file__).read_bytes()
    head, tail = source.split(b"# mutation catalogue:", 1)
    with tempfile.TemporaryDirectory() as d:
        path = Path(d).joinpath("case.py")
        for name, old, new in MUT:
            a, b = old.encode("ascii"), new.encode("ascii")
            ck(head.count(a) == 1, "needle " + name)
            data = head.replace(a, b, 1) + b"# mutation catalogue:" + tail
            ck(sum(x != y for x, y in zip(source.splitlines(), data.splitlines())) == 1, "one line")
            path.write_bytes(data)
            outputs = []
            for opt in (0, 1):
                flags = ["-B", "-S"] + (["-O"] if opt else [])
                argv = [sys.executable] + flags + [str(path), "--child", str(opt)]
                p = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=30)
                ck(p.returncode == 37 and p.stdout.startswith(b"DETECTED "), "mutant escaped: " + name)
                ck(not p.stderr, "mutant stderr: " + name)
                outputs.append(p.stdout)
            ck(outputs[0] == outputs[1], "mode disagreement: " + name)
            print("KILL", name, outputs[0].decode("ascii").strip())
    print("physical mutants:", len(MUT), "fresh children:", 2 * len(MUT))


def main():
    child = sys.argv[1:2] == ["--child"]
    if child:
        ck(sys.flags.dont_write_bytecode and sys.flags.no_site and sys.flags.optimize == int(sys.argv[2]),
           "wrong child flags")
    try:
        rows = run()
    except Failure as e:
        if not child:
            raise
        print("DETECTED", e)
        return 37
    if child:
        return 0
    for row in rows:
        print("partition field orbit_data pf arf_numerator Cartier ranks Lie:", *row)
    print("PASS: 60 smooth pencils, 20 extra Arf-slot tests, extension model: 24 elements, 13824 triples")
    if "--mutate" in sys.argv[1:]:
        mutate()
    return 0


if __name__ == "__main__":
    sys.exit(main())
