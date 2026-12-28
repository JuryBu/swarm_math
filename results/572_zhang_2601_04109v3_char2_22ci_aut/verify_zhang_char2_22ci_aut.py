import sys
sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
import itertools
import os
import subprocess
import tempfile


class Bad(Exception):
    pass


def ck(a, b, tag):
    if a != b:
        raise Bad(tag)


def xor(seq):
    s = 0
    for v in seq:
        s ^= v
    return s


class Field:
    def __init__(self, d):
        self.q = 1 << d
        mod = (0, 3, 7, 11, 19)[d]
        q = self.q
        def mul(a, b):
            v = 0
            while b:
                if b & 1:
                    v ^= a
                b >>= 1
                a <<= 1
                if a & q:
                    a ^= mod
            return v
        self.m = [[mul(a, b) for b in range(q)] for a in range(q)]
        self.inv = [0] + [self.m[a].index(1) for a in range(1, q)]
        self.rt = [0] * q
        for a in range(q):
            self.rt[self.m[a][a]] = a


def mm(A, B, F):
    m = F.m
    return [[xor(m[x][y] for x, y in zip(r, c)) for c in zip(*B)] for r in A]


def rank(A, F):
    if not A:
        return 0
    A = [list(r) for r in A]
    m = F.m
    k = 0
    for j in range(len(A[0])):
        s = next((i for i in range(k, len(A)) if A[i][j]), None)
        if s is None:
            continue
        A[k], A[s] = A[s], A[k]
        inv = F.inv[A[k][j]]
        t = [m[x][inv] for x in A[k]]
        for i in range(k + 1, len(A)):
            a = A[i][j]
            if a:
                A[i] = [x ^ m[a][y] for x, y in zip(A[i], t)]
        k += 1
        if k == len(A):
            break
    return k


def ident(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def zero(n):
    return [[0] * n for _ in range(n)]


def add(A, B):
    return [[x ^ y for x, y in zip(a, b)] for a, b in zip(A, B)]


def scale(c, A, F):
    return [[F.m[c][x] for x in r] for r in A]


def tr(A):
    return list(map(list, zip(*A)))


def pol(A):
    return add(A, tr(A))


def upper(A):
    n = len(A)
    return tuple(A[i][j] ^ (A[j][i] if i != j else 0) for i in range(n) for j in range(i, n))


def qm(A, P, F):
    return upper(mm(mm(tr(P), A, F), P, F))


def px(a, b):
    t = [0] * max(len(a), len(b))
    for i, x in enumerate(a):
        t[i] = x
    for i, x in enumerate(b):
        t[i] ^= x
    while t and not t[-1]:
        t.pop()
    return t


def pm(a, b, F):
    out = [0] * (len(a) + len(b))
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] ^= F.m[x][y]
    return px(out, [])


def pe(a, x, F):
    s = 0
    for c in reversed(a):
        s = F.m[s][x] ^ c
    return s


def pf(A, B, F):
    def rec(ids):
        if not ids:
            return [1]
        i = ids[0]
        out = []
        for pos, j in enumerate(ids[1:], 1):
            if A[i][j] or B[i][j]:
                sub = rec(ids[1:pos] + ids[pos + 1:])
                out = px(out, pm([A[i][j], B[i][j]], sub, F))
        return out
    return rec(tuple(range(len(A))))


def cart(p, g, F):
    def coef(i):
        return p[i] if 0 <= i < len(p) else 0
    C = [[F.rt[coef(2 * i + 1 - j)] for j in range(g)] for i in range(g)]
    mat = ident(g)
    ranks = []
    for _ in range(g):
        tw = [[F.rt[x] for x in row] for row in mat]
        mat = mm(C, tw, F)
        ranks.append(rank(mat, F))
    return C, ranks


def cart_oracle(p, coef, F):
    h = pm(p, coef, F)
    return [F.rt[h[i]] for i in range(1, len(h), 2)]


def forms(profile, F):
    n = 2 * sum(e for a, e in profile)
    A, B = zero(n), zero(n)
    gens, lies = [], []
    start = 0
    for a, e in profile:
        C, D = zero(n), zero(n)
        i0, j0 = start, start + e
        for i in range(e):
            C[i0 + i][j0 + e - 1 - i] = 1
            if i + 1 < e:
                D[i0 + i][j0 + e - 2 - i] = 1
        C[j0 + e - 1][j0 + e - 1] = 1
        D[i0 + e - 1][i0 + e - 1] = 1
        if a is None:
            A = add(A, D)
            B = add(B, C)
        else:
            A = add(A, C)
            B = add(B, add(scale(a, C, F), D))
        S = ident(n)
        S[j0 + e - 1][i0] ^= 1
        gens.append(S)
        for j in range(e):
            L = zero(n)
            for b in (i0, j0):
                for i in range(e - j):
                    L[b + i + j][b + i] = 1
            lies.append(L)
        start += 2 * e
    return A, B, gens, lies


def lie_matrix(A, B, F, pencil):
    n = len(A)
    P = [pol(A), pol(B)]
    rows = []
    for t, G in enumerate(P):
        for i in range(n):
            for j in range(i, n):
                row = [0] * (n * n + (4 if pencil else 1))
                for l in range(n):
                    row[l * n + j] ^= G[i][l]
                    if i != j:
                        row[l * n + i] ^= G[j][l]
                if pencil:
                    row[n * n + 2 * t] = A[i][j]
                    row[n * n + 2 * t + 1] = B[i][j]
                else:
                    row[-1] = (A, B)[t][i][j]
                rows.append(row)
    return len(rows[0]) - rank(rows, F) - 1


def zeta_mod2_rational_branch(r):
    # At an unramified closed point, both split and inert give 1/(1-t^(2d)) mod 2.
    # Replace that factor at each rational branch by 1/(1-t); remove the base denominator.
    p = [1]
    for _ in range(r - 1):
        p = px(p, [0] + p)
    return len(p) - 1


def local_norm(e, F):
    m = F.m
    for t in range(1, F.q):
        # Canonical block A(z)=1, D(z)=z. Compare its principal part with the exact inverse cross basis.
        inv = F.inv[t]
        n = 2 * e
        C, D, _, _ = forms([(0, e)], F)
        G = add(D, scale(t, C, F))
        cross = [row[e:] for row in pol(G)[:e]]
        H = zero(e)
        for i in range(e):
            for j in range(e):
                if i + j >= e - 1:
                    v = 1
                    for _ in range(i + j - e + 2):
                        v = m[v][inv]
                    H[i][j] = v
        ck(mm(cross, H, F), ident(e), "local inverse")
        arf = xor(m[m[G[i][i]][G[j + e][j + e]]][m[H[i][j]][H[i][j]]]
                  for i in range(e) for j in range(e))
        v = 1
        for _ in range(n - 1):
            v = m[v][inv]
        ck(arf, v, "local jump")
        ck(rank(pol(G), F), n, "nonsingular member")


def analyze(profile, F):
    A, B, gens, lies = forms(profile, F)
    n = len(A)
    g = n // 2 - 1
    P = pf(pol(B), pol(A), F)
    p = [1]
    for a, e in profile:
        for _ in range(e):
            p = pm(p, [a, 1] if a is not None else [1], F)
    ck(P, p, "homogeneous pfaffian")
    C, ran = cart(P, g, F)
    for j in range(g):
        coeff = [0] * g
        coeff[j] = max(1, F.q - 2)
        raw = cart_oracle(P, coeff, F)
        calc = [F.m[C[i][j]][F.rt[coeff[j]]] for i in range(g)]
        ck(px(raw, []), px(calc, []), "Cartier coefficients")
    ck(ran[-1], zeta_mod2_rational_branch(len(profile)), "stable rank")
    # Independent rank formula from branch jumps: a=sum floor(e/2).
    ck(ran[0], g - sum(e // 2 for a, e in profile), "first Cartier rank")
    f = len(profile) - 1
    ck(lie_matrix(A, B, F, True), g, "full projective tangent")
    ck(lie_matrix(A, B, F, False), g, "pencil kernel tangent")
    for L in lies:
        for Q in (A, B):
            ck(any(upper(mm(pol(Q), L, F))), False, "infinitesimal preserve")
    ck(rank([[v for r in L for v in r] for L in lies], F) - 1, g, "Lie basis")
    seen = set()
    for mask in itertools.product((0, 1), repeat=len(gens)):
        U = ident(n)
        for bit, G in zip(mask, gens):
            if bit:
                U = mm(U, G, F)
        ck(qm(A, U, F), upper(A), "finite action A")
        ck(qm(B, U, F), upper(B), "finite action B")
        ck(mm(U, U, F), ident(n), "two torsion")
        h = rank(add(U, ident(n)), F)
        ck(h, sum(mask), "Dickson rank")
        if not (h & 1):
            seen.add(tuple(map(tuple, U)))
    ck(len(seen), 1 << f, "geometric two torsion")
    for s in range(F.q):
        singular = int(pe(p, s, F) == 0)
        ck(rank(pol(add(B, scale(s, A, F))), F), n - 2 * singular, "polar radical")
    return g, ran[0], ran[-1]


def jet_test(e, F):
    # Inhomogeneous coefficients and a nonconstant elementary SL2 shear.
    m = F.m
    n = 2 * e
    C, D, _, _ = forms([(0, e)], F)
    for i in range(n):
        C[i][i] = (3 * i + 1) % F.q
        D[i][i] = (5 * i + 2) % F.q
    def packed(i):
        a = [0] * n
        for j in range(e):
            a[2 * (e - 1 - j)] = D[i + j][i + j]
            a[2 * (e - 1 - j) + 1] = C[i + j][i + j]
        return a
    a, b = packed(0), packed(e)
    def val(Q, v):
        return xor(m[m[v[i]][v[j]]][Q[i][j]] for i in range(n) for j in range(i, n))
    def norm(a0, b0, x, y):
        x2, y2 = pm(x, x, F), pm(y, y, F)
        v = px(px(pm(a0, x2, F), pm(b0, y2, F)), [0] * e + pm(x, y, F))
        return (v + [0] * n)[:n]
    shear = [1, F.q - 1]
    b2 = norm(a, b, shear, [1])
    for i in range(12):
        x = [(i + 3 * j + i * j) % F.q for j in range(e)]
        y = [(2 * i + j + 1) % F.q for j in range(e)]
        oracle = [0] * n
        for j in range(e):
            v = ([0] * j + x)[:e] + ([0] * j + y)[:e]
            oracle[2 * (e - 1 - j)] = val(D, v)
            oracle[2 * (e - 1 - j) + 1] = val(C, v)
        ck(norm(a, b, x, y), oracle, "binary jet")
        xx = px(x, pm(shear, y, F))[:e]
        ck(norm(a, b, xx, y), norm(a, b2, x, y), "jet shear")


def run():
    total = 0
    for d in (1, 2, 3, 4):
        F = Field(d)
        q = F.q
        u = q - 1
        for a in range(q):
            ck(F.m[F.rt[a]][F.rt[a]], a, "field inverse Frobenius")
        ck(upper([[1]]), (1,), "diagonal coefficient")
        for e in (1, 2, 3, 4):
            local_norm(e, F)
            jet_test(e, F)
        cases = [[(0, 3)], [(u, 2), (0, 1)], [(0, 1), (u, 1), (None, 1)],
                 [(u, 4)], [(0, 2), (None, 2)], [(0, 3), (u, 1)], [(u, 5)]]
        if q > 2:
            cases.append([(1, 1), (2, 1), (3, 1)])
        results = [analyze(case, F) for case in cases]
        total += len(results)
        print("q=%d (genus,Cartier,stable)=%s" % (q, results))
    print("PASS profiles=%d; Lie and geometric involutions tested, not full BT1 certification" % total)

MUTATIONS = [
    ("out[i + j] ^= F.m[x][y]",
     "out[i + j] ^= x & y"),
    ("s = F.m[s][x] ^ c",
     "s = F.m[s][x]"),
    ("out = px(out, pm([A[i][j], B[i][j]], sub, F))",
     "out = px(out, pm([B[i][j], A[i][j]], sub, F))"),
    ("sub = rec(ids[1:pos] + ids[pos + 1:])",
     "sub = rec(())"),
    ("C = [[F.rt[coef(2 * i + 1 - j)]",
     "C = [[F.rt[coef(2 * i - j)]"),
    ("F.rt[coef(2 * i + 1 - j)]",
     "coef(2 * i + 1 - j)"),
    ("mat = mm(C, tw, F)",
     "mat = mm(C, ident(g), F)"),
    ("return [F.rt[h[i]] for i in range(1, len(h), 2)]",
     "return [F.rt[h[i]] for i in range(0, len(h), 2)]"),
    ("C[i0 + i][j0 + e - 1 - i] = 1",
     "C[i0 + i][j0 + i] = 1"),
    ("D[i0 + i][j0 + e - 2 - i] = 1",
     "D[i0 + i][j0 + e - 1 - i] = 1"),
    ("C[j0 + e - 1][j0 + e - 1] = 1",
     "C[j0 + e - 1][j0 + e - 1] = 0"),
    ("D[i0 + e - 1][i0 + e - 1] = 1",
     "D[i0 + e - 1][i0 + e - 1] = 0"),
    ("A = add(A, D)",
     "A = add(A, C)"),
    ("B = add(B, add(scale(a, C, F), D))",
     "B = add(B, D)"),
    ("S[j0 + e - 1][i0] ^= 1",
     "S[j0][i0] ^= 1"),
    ("L[b + i + j][b + i] = 1",
     "L[b + i][b + i + j] = 1"),
    ("row[l * n + j] ^= G[i][l]",
     "row[l * n + j] ^= 0"),
    ("row[l * n + i] ^= G[j][l]",
     "row[l * n + i] ^= G[i][l]"),
    ("row[n * n + 2 * t] = A[i][j]",
     "row[n * n + 2 * t] = 0"),
    ("row[-1] = (A, B)[t][i][j]",
     "row[-1] = 0"),
    ("return len(rows[0]) - rank(rows, F) - 1",
     "return len(rows[0]) - rank(rows, F)"),
    ("for _ in range(r - 1):",
     "for _ in range(r):"),
    ("if i + j >= e - 1:",
     "if i + j >= e:"),
    ("for _ in range(i + j - e + 2):",
     "for _ in range(i + j - e + 1):"),
    ("m[H[i][j]][H[i][j]]",
     "H[i][j]"),
    ("for _ in range(n - 1):",
     "for _ in range(n):"),
    ("if not (h & 1):",
     "if h >= 0:"),
    ("U = mm(U, G, F)",
     "U = mm(U, ident(n), F)"),
    ("return upper(mm(mm(tr(P), A, F), P, F))",
     "return upper(mm(mm(P, A, F), tr(P), F))"),
    ("return add(A, tr(A))",
     "return A"),
    ("return tuple(A[i][j] ^ (A[j][i] if i != j else 0)",
     "return tuple(A[i][j] ^ A[j][i]"),
    ("p = pm(p, [a, 1] if a is not None else [1], F)",
     "p = pm(p, [a, 1] if a is not None else [0, 1], F)"),
]


def mutate():
    with open(__file__, "r", encoding="ascii") as fh:
        src = fh.read()
    pos = src.index("\nMUTATIONS = [")
    body, foot = src[:pos], src[pos:]
    with tempfile.TemporaryDirectory() as td:
        fn = os.path.join(td, "changed.py")
        for i, (old, new) in enumerate(MUTATIONS, 1):
            ck(body.count(old), 1, "unique mutation %d" % i)
            alt = body.replace(old, new)
            ck(sum(a != b for a, b in zip(body.splitlines(), alt.splitlines())), 1, "physical")
            with open(fn, "w", encoding="ascii", newline="\n") as fh:
                fh.write(alt + foot)
            args = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                args.append("-O")
            cp = subprocess.run(args + [fn], capture_output=True, timeout=40)
            ck(cp.returncode, 3, "mutant status %d %s" % (i, cp.stderr[:180]))
            ck(cp.stdout.splitlines()[-1].startswith(b"MATH "), True, "mutant diagnosis %d" % i)
            ck(cp.stderr, b"", "mutant stderr")
    print("%d/%d physical one-line mutants rejected by mathematical checks" % (len(MUTATIONS), len(MUTATIONS)))


if __name__ == "__main__":
    try:
        run()
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        elif sys.argv[1:]:
            raise Bad("usage")
    except Bad as ex:
        print("MATH " + str(ex))
        sys.exit(3)
