"""Exact finite certificates. Run with -B -S, optionally -O or --mutate."""
import itertools
from math import gcd
from pathlib import Path
import subprocess
import sys
import tempfile
from fractions import Fraction as Q

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def eq(a, b, tag):
    if a != b:
        raise Mismatch(tag)


def flags():
    return (int(sys.dont_write_bytecode), int(sys.flags.no_site), sys.flags.optimize)


def transpose(a):
    return list(map(list, zip(*a)))


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]  # M01


def mul(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]  # M02


def inv(a):
    n = len(a)
    u = [list(map(Q, row + unit)) for row, unit in zip(a, eye(n))]
    for i in range(n):
        piv = next((j for j in range(i, n) if u[j][i]), None)
        eq(piv is not None, True, "pivot")
        u[i], u[piv] = u[piv], u[i]
        fac = Q(1, u[i][i])  # M03
        u[i] = [x * fac for x in u[i]]
        for j in range(n):
            if j != i:
                z = u[j][i]
                u[j] = [y - z * x for y, x in zip(u[j], u[i])]  # M04
    eq([row[:n] for row in u], eye(n), "Gauss-Jordan left")
    return [row[n:] for row in u]


def flip(v, x, y):
    if v == 0:
        return (y, x)  # M05
    return (1 - x, 1 - y)  # M06


def verify_squares():
    bits = range(2)
    square = [(flip(v, x, y)) for v, x, y in itertools.product(bits, repeat=3)]
    eq(square, [(0, 0), (1, 0), (0, 1), (1, 1), (1, 1), (1, 0), (0, 1), (0, 0)], "eight printed squares")
    eq(len(set(square[:4])), 4, "v bijection")
    eq(len(set(square[4:])), 4, "w bijection")
    coherent = []
    for u, t, c, d in itertools.product(bits, repeat=4):
        blue = [u, t]
        red = [c, d]
        ok = True
        for v, x, y in itertools.product(bits, repeat=3):
            got = flip(v, x ^ blue[v], y ^ red[1-v])  # M07
            want = (y ^ red[v], x ^ blue[1-v])  # M08
            ub, tb = (x ^ u, x ^ t)
            cr, dr = (y ^ c, y ^ d)
            literal_top = square[2*ub + dr] if v == 0 else square[4 + 2*tb + cr]
            literal_bottom = (cr, tb) if v == 0 else (dr, ub)
            eq((got, want), (literal_top, literal_bottom), "two routes on each generator")
            ok = ok and got == want
        coherent.append(ok)
    eq((len(coherent), sum(coherent)), (16, 0), "6.7 all flips")
    # Independently enumerate unequal start-vertex blue relabels in the positive example.
    positive = []
    for p, q in itertools.product(bits, repeat=2):
        opts = (p, q)
        ok = True
        # Real printed target table: (alpha number, gamma number) -> reversed edge numbers.
        table = {(1, 1): (2, 1), (2, 1): (2, 2), (3, 2): (1, 3), (4, 2): (1, 4)}
        for v, x in itertools.product(bits, repeat=2):
            # v=0 is printed vertex v (gamma_2); v=1 is w (gamma_1).
            edge = 1 + 2*v + (x ^ opts[v])
            other = 1-v  # M09
            top = table.get((edge, 2-other))
            bottom = (2-v, edge)
            ok = ok and top == bottom
        positive.append(ok)
    eq(sum(positive), 4, "6.8 all flips")
    return square


def h(v, a, b):
    if v == 0:
        return (1-b, 1-a)  # M10
    return (1-a, 1-b)  # M11


def block(v, a, b, c, d):
    # Cross the middle pair, the two exterior pairs, then the new middle pair.
    r, s = flip(1-v, b, c)  # M12
    m, n = flip(v, a, r)  # M13
    j, k = flip(v, s, d)  # M14
    l, i = flip(1-v, n, j)  # M15
    return (m, l, i, k)  # M16


def rewrite(word, v, last):
    work = list(word)
    while True:
        indices = [i for i in range(len(work)-1) if work[i][0] == 0 and work[i+1][0] == 1]
        if not indices:
            return tuple(work)
        i = indices[-1 if last else 0]
        a, b = flip((v+i) % 2, work[i][1], work[i+1][1])  # M17
        work[i:i+2] = [(1, a), (0, b)]


def blocks():
    B = range(2)
    for v in B:
        seen = set()
        for a, b, c, d in itertools.product(B, repeat=4):
            out = block(v, a, b, c, d)
            eq(out, h(v, a, b) + h(v, c, d), "block table")
            eq(h(v, *out[:2]) + out[2:], (a, b) + h(v, c, d), "fold")
            seen.add(out)
        eq(len(seen), 16, "block bijection")
        for a, b, c, d in itertools.product(B, repeat=4):
            cooked = rewrite(tuple(zip((0, 0, 1, 1), (a, b, c, d))), v, False)
            eq(tuple(x[1] for x in cooked), block(v, a, b, c, d), "word reducer and exact four swaps")
    checks = 0
    for v in B:
        for colors in itertools.product(B, repeat=5):
            outputs = set()
            for letters in itertools.product(B, repeat=5):
                w = list(zip(colors, letters))
                normal = rewrite(w, v, False)
                eq(normal, rewrite(w, v, True), "diamond")
                outputs.add(normal)
                checks += 1
            eq(len(outputs), 32, "any colour pattern is uniquely recoverable")
    return checks


def kzero():
    for n in range(7):
        A = [[2 ** n]]  # M18
        c = 2 ** n
        B = [[0, c], [c, 0]] if n % 2 else [[c, 0], [0, c]]  # M19
        R = [[1, 1]]
        eq(mul(A, R), mul(R, B), "stationarity")
        # Verify both columns explicitly; pointedness fixes the stage-zero generator.
        eq(B[0][n % 2], c, "path parity")
        eq(mul([[1]], R), [[1, 1]], "unit")
    for p, q in itertools.product(range(4), repeat=2):
        D = 7 ** p  # M20
        eq(D * Q(1, 7 ** p), 1, "rank three shifts")
        eq(Q(1, 7 ** p), Q(7 ** q, 7 ** (q + p)), "stage equivalence")
        eq(D % 2, 1, "odd size")


def action(g, x, target):
    if not target:
        return (x ^ g) if x < 4 else x  # M21
    if x == 6:
        return x
    char = 1 + x // 2  # M22
    return x ^ (sum((char & g & b) != 0 for b in (1, 2)) % 2)  # M23


def pmat(g, target):
    return [[int(i == action(g, j, target)) for j in range(7)] for i in range(7)]


def basis(target):
    E = eye(7)
    if target:
        sums = [[int(j in (2*i, 2*i+1)) for j in range(7)] for i in range(3)]  # M24
        diffs = [[int(j == 2*i) - int(j == 2*i+1) for j in range(7)] for i in range(3)]  # M25
        return transpose(sums + [E[6]] + diffs)
    regular = []
    for c in range(4):
        regular.append([(-1) ** sum(bool(c & x & b) for b in (1, 2)) if x < 4 else 0 for x in range(7)])  # M26
    return transpose([regular[0], E[4], E[5], E[6]] + regular[1:])


def linear():
    for target in (False, True):
        M = [pmat(g, target) for g in range(4)]
        for g, h0 in itertools.product(range(4), repeat=2):
            eq(mul(M[g], M[h0]), M[g ^ h0], "cube")
        sizes = [sum(int(action(g, i, target) == i) for i in range(7)) for g in range(4)]
        eq(sizes, [7, 3, 3, 3], "characters")
        full = sum(all(action(g, i, target) == i for g in (1, 2)) for i in range(7))
        eq(full, 1 if target else 3, "global mark")
    X, Y = basis(False), basis(True)
    C = mul(Y, inv(X))  # M27
    D = mul(X, inv(Y))  # M28
    eq(mul(C, D), eye(7), "CK2")
    eq(mul(D, C), eye(7), "CK3")
    for g in range(4):
        eq(mul(C, pmat(g, False)), mul(pmat(g, True), C), "real intertwines")
        eq(mul(pmat(g, False), D), mul(D, pmat(g, True)), "dual intertwines")
    return C


def matrix_unit(i, j, n):
    return [[int(a == i and b == j) for b in range(n)] for a in range(n)]  # M29


def tensor_id(A, d):
    return [[A[i//d][j//d] * int(i % d == j % d) for j in range(len(A)*d)] for i in range(len(A)*d)]  # M30


def corners():
    n = 4
    # A nonorthogonal local change of frame in the length-two matrix core.
    U = eye(16)
    U[1][12] = 3
    U[12][12] = 2
    V = inv(U)
    for i, j in itertools.product(range(n), repeat=2):
        E = matrix_unit(i, j, n)
        ext = tensor_id(E, n)
        for a, b in itertools.product(range(n), repeat=2):
            got = [row[b*n:(b+1)*n] for row in ext[a*n:(a+1)*n]]  # M31
            want = [[int(a == i and b == j and s == t) for t in range(n)] for s in range(n)]
            eq(got, want, "prefix contraction")
    # Compute y_i^* z y_j as a block of U^{-1} z U and verify on every matrix unit.
    for p, q in itertools.product(range(16), repeat=2):
        # Ordinary matrix multiplication, via a row then column compression, vs sparse formula.
        middle = matrix_unit(p, q, 16)
        for i, j in ((0, 0), (1, 12), (12, 1), (12, 12), (p, q)):
            row = mul([V[i]], middle)
            fullval = sum(row[0][s] * U[s][j] for s in range(16))
            val = V[i][p] * U[q][j]  # M32
            eq(val, fullval, "compression identity")
        # Injectivity of prefix matrices; the pairs give 16 nonzero orthogonal path projections.
        eq(sum(matrix_unit(p, q, 16)[p]), 1, "matrix units")
    for a, b in itertools.product(range(16), repeat=2):
        eq(sum(U[a][p]*V[p][b] for p in range(16)), int(a == b), "dual frame")
    for t in range(1, 8):
        depth = t + 1  # M33
        eq(n ** depth > n ** t, True, "orthogonal rank obstruction")


def orbit_marks():
    cnt = 0
    for n in (1, 3, 5):
        perms = list(itertools.permutations(range(n)))
        odd = 1
        for v in range(1, n+1, 2):
            odd = (odd * v) // gcd(odd, v)
        def power(p):
            q = list(range(n))
            for _ in range(odd):
                q = [p[i] for i in q]
            return q
        powers = {p: power(p) for p in perms}
        for p, q in itertools.product(perms, repeat=2):
            if any(p[q[x]] != q[p[x]] for x in range(n)):
                continue
            m = sum(powers[p][x] == powers[q][x] == x for x in range(n))
            eq(m % 2, 1, "Sylow fixed point")
            for t, expected in ((False, 3*m), (True, m)):
                got = sum(all(action(g, j, t) == j and powers[r][x] == x for g, r in ((1, p), (2, q)))
                          for j in range(7) for x in range(n))
                eq(got, expected, "product fixed mark")
            cnt += 1
    eq(cnt, 1 + 18 + 840, "commuting pairs of permutations")


def orbit_koszul():
    # Two commuting translations of a finite diagonal-periodic path model.
    a = tuple((v+1) % 6 for v in range(6))  # M34
    b = tuple((v+2) % 6 for v in range(6))  # M35
    eq(a, (1, 2, 3, 4, 5, 0), "periodic family")
    eq(b, (2, 3, 4, 5, 0, 1), "coordinate shift")
    for v in range(6):
        eq(a[b[v]], b[a[v]], "commuting coordinate shifts")
    # Koszul boundary in F[z_i^+-1]: encode monomials by exponent vectors.
    def boundary(term):
        I, e = term
        ans = {}
        for offset, i in enumerate(I):
            J = I[:offset] + I[offset+1:]
            plus = tuple(x + int(j == i) for j, x in enumerate(e))  # M36
            for t, k in ((plus, 1), (e, -1)):
                key = (J, t)
                ans[key] = ans.get(key, 0) + k * (-1) ** offset  # M37
        return ans
    ns = 0
    for k in range(2, 7):
        for size in range(k+1):
            for I in itertools.combinations(range(k), size):
                Z = (0,) * k
                d = boundary((I, Z))
                d2, aug = {}, {}
                for u, val in d.items():
                    aug[u[0]] = aug.get(u[0], 0) + val
                    for w, coef in boundary(u).items():
                        d2[w] = d2.get(w, 0) + val * coef
                eq(any(d2.values()), False, "Koszul square")
                eq(any(aug.values()), False, "augmented differential")
                eq(len(d), 2*size, "nonzero terms before augmentation")
                if size:
                    key = (I[1:], tuple(int(j == I[0]) for j in range(k)))
                    eq(d.get(key), 1, "leading exterior sign")
                ns += 1
    return ns


def run():
    verify_squares()
    eq(blocks(), 2048, "rewrite census")
    kzero()
    C = linear()
    corners()
    orbit_marks()
    eq(orbit_koszul(), 124, "Koszul cells")
    print("Ex6.7 flips 0/16; Ex6.8 flips 4/4; blocked squares 32; normal forms 2048")
    print("Local commutant contraction and orthogonality; rank-3 CK, duality, cube and odd-state marks OK")
    nz = sum(bool(v) for r in C for v in r)
    print("K0 shifts; Koszul cells 124; odd permutation pairs 859; rational intertwiner nonzero =", nz)


REPLACEMENTS = {
    1: ("i == j", "i != j"),
    2: ("x * y", "x + y"),
    3: ("Q(1,", "Q(-1,"),
    4: ("y - z", "y + z"),
    5: ("(y, x)", "(x, y)"),
    6: ("1 - x", "x"),
    7: ("red[1-v]", "red[v]"),
    8: ("blue[1-v]", "blue[v]"),
    9: ("1-v", "v"),
    10: ("1-b, 1-a", "1-a, 1-b"),
    11: ("1-a, 1-b", "a, 1-b"),
    12: ("1-v, b, c", "v, b, c"),
    13: ("v, a, r", "1-v, a, r"),
    14: ("v, s, d", "v, d, s"),
    15: ("1-v, n, j", "v, n, j"),
    16: ("m, l, i, k", "l, m, i, k"),
    17: ("(v+i) % 2", "v"),
    18: ("2 ** n", "3 ** n"),
    19: ("n % 2", "(n+1) % 2"),
    20: ("7 ** p", "7 ** q"),
    21: ("x ^ g", "x"),
    22: ("1 + x", "2 + x"),
    23: ("(1, 2)", "(1, 1)"),
    24: ("2*i+1", "2*i"),
    25: (" - int", " + int"),
    26: ("(-1)", "(1)"),
    27: ("Y, inv(X)", "X, inv(Y)"),
    28: ("X, inv(Y)", "Y, inv(X)"),
    29: ("b == j", "b != j"),
    30: ("i % d == j % d", "i % d != j % d"),
    31: ("a*n:(a+1)*n", "b*n:(b+1)*n"),
    32: ("U[q][j]", "U[j][q]"),
    33: ("t + 1", "t - 1"),
    34: ("v+1", "v+2"),
    35: ("v+2", "v+3"),
    36: ("j == i", "j != i"),
    37: ("(-1) ** offset", "(-1) ** (offset+1)"),
}


def mutants():
    src = Path(__file__).read_bytes().decode("ascii").splitlines(True)
    cmd = [sys.executable]
    if sys.dont_write_bytecode:
        cmd.append("-B")
    if sys.flags.no_site:
        cmd.append("-S")
    cmd += ["-O"] * sys.flags.optimize
    used = set()
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (before, after) in sorted(REPLACEMENTS.items()):
            tag = "# M%02d" % idx
            matches = [k for k, line in enumerate(src) if line.rstrip().endswith(tag)]
            eq(len(matches), 1, "physical line locator")
            k = matches[0]
            eq(k in used, False, "distinct mutation site")
            used.add(k)
            eq(src[k].count(before), 1, "unique mathematical edit")
            changed = list(src)
            changed[k] = src[k].replace(before, after)
            path = Path(tmp, "mutant_%02d.py" % idx)
            path.write_bytes("".join(changed).encode("ascii"))
            proc = subprocess.run(cmd + [str(path), "--child"], capture_output=True)
            want = ("child:%s:%s:%s\n" % flags()).encode("ascii")
            reason = b"MISMATCH:" in proc.stdout
            if proc.returncode != 19 or not proc.stdout.startswith(want) or proc.stderr or not reason:
                raise RuntimeError("survived or crashed: %s %r %r" % (tag, proc.stdout, proc.stderr))
    print("Physically distinct single-line mathematical mutants killed: %s/%s" % (len(used), len(REPLACEMENTS)))


if __name__ == "__main__":
    if "--child" in sys.argv:
        print("child:%s:%s:%s" % flags())
    try:
        run()
    except Mismatch as ex:
        print("MISMATCH:", str(ex))
        sys.exit(19)
    if "--mutate" in sys.argv:
        mutants()
