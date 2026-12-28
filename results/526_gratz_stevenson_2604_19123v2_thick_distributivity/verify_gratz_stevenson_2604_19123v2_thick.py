"""Finite controls for modular thick-lattice calculations. Run with --mutations for physical tests."""
from fractions import Fraction
import itertools as it
import math
import os
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Rejected(Exception):
    pass


def ck(ok, name):
    if not ok:
        raise Rejected(name)


def perm(a, b):
    return tuple(a[j] for j in b)


def odd(a):
    return sum(x > y for i, x in enumerate(a) for y in a[i + 1:]) % 2


def mul2(a, b):
    i, j, k, l = a
    w, x, y, z = b
    return tuple(t % 3 for t in (i*w+j*y, i*x+j*z, k*w+l*y, k*x+l*z))


def group(elements, op, one):
    ls = [one] + sorted(set(elements) - {one})
    ix = {g: i for i, g in enumerate(ls)}
    return [[ix[op(a, b)] for b in ls] for a in ls]


def order(t, i):
    x = i
    for n in range(1, len(t) + 1):
        if x == 0:
            return n
        x = t[x][i]
    raise Rejected("order")


def products(t, gens):
    seen = {0}
    todo = [0]
    while todo:
        x = todo.pop()
        for g in gens:
            y = t[x][g]
            if y not in seen:
                seen.add(y)
                todo.append(y)
    return seen


def central(t, x):
    return [y for y in range(len(t)) if t[x][y] == t[y][x]]


def local(t, p):
    orders = [order(t, i) for i in range(len(t))]
    out = []
    for x, n in enumerate(orders):
        if n != p:
            continue
        h = central(t, x)
        hall = len(h)
        while hall % p == 0:
            hall //= p
        f = products(t, [y for y in h if orders[y] % p != 0])
        out.append((len(h), len(f) == hall))
    return sorted(out)


def permutation_controls():
    cases = [(5, False, 2, 1, 2, 12, True), (6, False, 2, 1, 2, 48, False),
             (6, False, 3, 1, 3, 18, False), (6, True, 3, 1, 3, 9, True),
             (7, True, 3, 1, 3, 36, True), (7, True, 3, 2, 3, 9, True),
             (8, True, 3, 1, 3, 180, False), (7, True, 2, 2, 2, 24, True),
             (8, True, 2, 2, 2, 96, False)]
    for n, alt, width, blocks, p, expected, flag in cases:
        one = tuple(range(n))
        z = list(one)
        for b in range(blocks):
            for i in range(width):
                z[width*b+i] = width*b+(i+1) % width
        h = [g for g in it.permutations(one) if perm(g, z) == perm(z, g) and (not alt or not odd(g))]
        ck(len(h) == expected, "cycle centralizer order")
        t = group(h, perm, one)
        hall = len(h)
        while hall % p == 0:
            hall //= p
        prime_to_p = [i for i in range(len(h)) if order(t, i) % p]
        ck((len(products(t, prime_to_p)) == hall) == flag, "cycle centralizer normal complement")


def sym(n, alt):
    return group((x for x in it.permutations(range(n)) if not alt or not odd(x)), perm, tuple(range(n)))


def affine(fixed):
    # Two order-three actions on an elementary abelian group of order sixteen.
    def wt(x):
        return (x >> 1) + 2*((x ^ (x >> 1)) & 1)
    def act(x):
        return wt(x & 3) + 4*((x >> 2) if fixed else wt(x >> 2))
    def op(a, b):
        v, h = a
        w, k = b
        for _ in range(h):
            w = act(w)
        return (v ^ w, (h+k) % 3)
    return group(it.product(range(16), range(3)), op, (0, 0))


def groupchecks():
    a4, s4, a5, s3 = sym(4, True), sym(4, False), sym(5, True), sym(3, False)
    ck(local(a4, 2) == [(4, True)] * 3, "A4 involutions")
    ck(local(s4, 2) == [(4, True)] * 6 + [(8, True)] * 3, "S4 involutions")
    ck(local(a5, 2) == [(4, True)] * 15, "A5 involutions")
    ck(local(s3, 3) == [(3, True)] * 2, "S3 elements of order three")
    mats = [v for v in it.product(range(3), repeat=4) if (v[0]*v[3]-v[1]*v[2]) % 3]
    gl = group(mats, mul2, (1, 0, 0, 1))
    sl = group((v for v in mats if (v[0]*v[3]-v[1]*v[2]) % 3 == 1), mul2, (1, 0, 0, 1))
    ck(local(sl, 2) == [(24, False)], "binary tetrahedron")
    ck(local(gl, 2) == [(4, True)] * 12 + [(48, False)], "general linear involutions")
    ck(local(affine(False), 2) == [(16, True)] * 15, "fixed-free order-three action")
    ck(local(affine(True), 2) == [(16, True)] * 12 + [(48, False)] * 3, "order-three fixed plane")
    # Present a semidihedral Sylow subgroup by a conjugating involution and a generator of order eight.
    aa = [i for i in range(48) if order(gl, i) == 8]
    bb = [i for i in range(48) if order(gl, i) == 2]
    pairs = [(a, b) for a in aa for b in bb if gl[b][gl[a][b]] == gl[a][gl[a][a]]]
    ck(len(pairs) > 0 and all(len(products(gl, q)) == 16 for q in pairs), "semidihedral Sylow")
    # Stable Mackey terms of Ind_Z^G k occur exactly on the normalizing double cosets.
    for t, p, wanted in ((s4, 2, {4, 8}), (a5, 2, {4}), (s3, 3, {6})):
        sizes = set()
        for x in range(len(t)):
            if order(t, x) != p:
                continue
            z = products(t, [x])
            survive = {g for g in range(len(t)) if {t[g][u] for u in z} == {t[u][g] for u in z}}
            sizes.add(len(survive))
        ck(sizes == wanted, "Mackey normalizers")


def det(a):
    if not a:
        return 1
    return sum((-1)**j * v * det([r[:j] + r[j+1:] for r in a[1:]]) for j, v in enumerate(a[0]))


def smith(a):
    n = len(a)
    prev = 1
    values = []
    for k in range(1, n + 1):
        g = 0
        for i in it.combinations(range(n), k):
            for j in it.combinations(range(n), k):
                g = math.gcd(g, det([[a[x][y] for y in j] for x in i]))
        values.append(g // prev)
        prev = g
    return values


def gram(d):
    return [[sum(r[i]*r[j] for r in d) for j in range(len(d[0]))] for i in range(len(d[0]))]


def decompose(chars, simple):
    # Features encode values on p-regular classes in the integral basis (1, golden ratio) as needed.
    out = []
    for ch in chars:
        lim = [range(ch[0] // s[0] + 1) for s in simple]
        good = [v for v in it.product(*lim) if all(sum(m*s[j] for m, s in zip(v, simple)) == a
                                                      for j, a in enumerate(ch))]
        ck(len(good) == 1, "Brauer decomposition unique")
        out.append(good[0])
    return gram(out)


def cartan():
    # A4: Fourier characters of C3, in the basis 1,w with w*w=-1-w (one 3-class suffices).
    a = [(1, 1, 0), (1, 0, 1), (1, -1, -1)]
    A = decompose(a + [(3, 0, 0)], a)
    ck(A == [[2, 1, 1], [1, 2, 1], [1, 1, 2]], "A4 Cartan matrix")
    ck(smith(A) == [1, 1, 4], "A4 stable K0")
    b = [(1, 1), (1, -1)]
    B = decompose(b + [(2, 0)], b)
    ck(B == [[2, 1], [1, 2]], "S3 Cartan matrix")
    ck(smith(B) == [1, 3], "S3 stable K0")
    c = [(1, 1), (2, -1)]
    C = decompose([(1, 1), (1, 1), (2, -1), (3, 0), (3, 0)], c)
    ck(C == [[4, 2], [2, 3]], "S4 Cartan matrix")
    ck(smith(C) == [1, 8], "S4 stable K0")
    # A5: classes 1,3,5a,5b; the 5-class values each use two integer coordinates.
    u = (1, 1, 1, 0, 1, 0)
    v = (2, -1, -1, 1, 0, -1)
    w = (2, -1, 0, -1, -1, 1)
    q = (4, 1, -1, 0, -1, 0)
    ordinary = [u, (3, 0, 0, 1, 1, -1), (3, 0, 1, -1, 0, 1), q, (5, -1, 0, 0, 0, 0)]
    D = decompose(ordinary, [u, v, w, q])
    ck(D == [[4, 2, 2, 0], [2, 2, 1, 0], [2, 1, 2, 0], [0, 0, 0, 1]], "A5 Cartan matrix")
    ck(smith(D) == [1, 1, 1, 4], "A5 stable K0")


def rank(a, p):
    m = [[x % p for x in row] for row in a]
    r = 0
    for j in range(len(m[0])):
        k = next((i for i in range(r, len(m)) if m[i][j]), None)
        if k is None:
            continue
        m[k], m[r] = m[r], m[k]
        iv = pow(m[r][j], -1, p)
        m[r] = [(v*iv) % p for v in m[r]]
        for i in range(r + 1, len(m)):
            d = m[i][j]
            m[i] = [(x-d*y) % p for x, y in zip(m[i], m[r])]
        r += 1
    return r


def circ(a, b, p):
    return [sum(a[i]*b[(j-i) % p] for i in range(p)) % p for j in range(p)]


def periodic():
    for p in (2, 3, 5, 7, 11):
        u = [0] * p
        for a in range(1, p):
            u[a] = pow(a, -1, p)
        u[0] = -sum(u) % p
        for a in range(1, p):
            sigma = [0] * p
            for i in range(p):
                sigma[a*i % p] = u[i]
            ck(sigma == [a*x % p for x in u], "conjugation eigenparameter")
        power = [1] + [0] * (p-1)
        for j in range(p + 1):
            mat = [[power[(s-t) % p] for t in range(p)] for s in range(p)]
            ck(rank(mat, p) == p-j, "cyclic complete resolution rank")
            power = circ(power, u, p)


def times(a, b, p):
    return [[sum(x*y for x, y in zip(row, col)) % p for col in zip(*b)] for row in a]


def add(a, b, c, p):
    return [[(x+c*y) % p for x, y in zip(r, s)] for r, s in zip(a, b)]


def orbit_test():
    # F3; K=(S3 x S3):C2, Z=C3 underneath K, swap acting on Z by inversion.
    # A nonsplit three-dimensional extension with one trivial top and two-dimensional simple socle.
    I = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    r = [[1, 0, 0], [1, 1, 0], [0, 0, 1]]
    s = [[1, 0, 0], [0, 2, 0], [0, 0, 1]]
    h = [[1, 0, 0], [0, 0, 1], [0, 1, 0]]
    d = times(h, times(s, h, 3), 3)
    x = add(r, times(r, r, 3), -1, 3)
    ck(times(s, times(r, s, 3), 3) == times(r, r, 3), "dihedral relation")
    ck(times(r, times(r, r, 3), 3) == I, "unipotent order")
    e = times(add(I, s, -1, 3), add(I, d, 1, 3), 3)
    top = times(add(I, s, 1, 3), add(I, d, 1, 3), 3)
    ck(rank(e, 3) == 1 and rank(top, 3) == 1, "isotype idempotents")
    for twist in (1, -1):
        ranks = []
        for character in (1, -1):
            proj = times(top, add(I, h, twist*character, 3), 3)
            arrow = times(e, times(x, proj, 3), 3)
            ranks.append(rank(arrow, 3))
        ck(ranks == ([1, 0] if twist == 1 else [0, 1]), "unequal orbit arrow")
    # Socle irreducibility: two distinct sign eigenspaces exchanged; extension has no fixed top lift.
    aug = add(r, I, -1, 3)
    ck(all(times(aug, [[1], [i], [j]], 3) != [[0], [0], [0]] for i, j in it.product(range(3), repeat=2)),
       "nonsplit length two")


def brauer():
    count = 0
    for e in range(1, 5):
        for m in range(1, 4):
            L = e*m + 1
            for edges in ([(i, i+1) for i in range(e)], [(0, i+1) for i in range(e)]):
                for exceptional in range(e+1):
                    C = [[sum(m if v == exceptional else 1 for v in set(a) & set(b))
                          for b in edges] for a in edges]
                    ck(det(C) == L, "tree determinant")
            nodes = set(it.product(range(e), range(1, L)))
            def om(x):
                i, j = x
                return ((i+j) % e, L-j)
            for start in sorted(nodes):
                cyc = {start}
                z = om(start)
                while z not in cyc:
                    cyc.add(z)
                    z = om(z)
                ck(z == start and om(om(start)) == ((start[0]+1) % e, start[1]), "syzygy translation")
                known = set(cyc)
                while True:
                    new = set(known)
                    for i, j in known:
                        new.add(om((i, j)))
                        if ((i+1) % e, j) in known:
                            if j > 1:
                                new.add(((i+1) % e, j-1))
                            if j+1 < L:
                                new.add((i, j+1))
                    if new == known:
                        break
                    known = new
                ck(known == nodes, "AR mesh closure")
                count += 1
    ck(count == 180, "number of indecomposable seed tests")


def lattices():
    for kind, sub, wanted in (("M3", [0, 1, 2, 4, 7], False), ("N5", [0, 1, 3, 4, 7], False),
                              ("Boolean", list(range(8)), True)):
        def join(i, j):
            return min((s for s in sub if s | i | j == s), key=lambda t: bin(t).count("1"))
        triples = list(it.product(sub, repeat=3))
        failures = [(a, b, c) for a, b, c in triples if (a & join(b, c)) != join(a & b, a & c)]
        ck((not failures) == wanted, kind)
        if kind == "M3":
            ck(len(failures) == 6, "diamond count")
        if kind == "N5":
            ck(len(failures) == 2, "pentagon count")


def qrank(rows):
    m = [[Fraction(a) for a in row] for row in rows]
    r = 0
    for j in range(len(m[0])):
        k = next((i for i in range(r, len(m)) if m[i][j]), None)
        if k is None:
            continue
        m[k], m[r] = m[r], m[k]
        scale = m[r][j] ** -1
        m[r] = [v*scale for v in m[r]]
        for i in range(r+1, len(m)):
            c = m[i][j]
            m[i] = [x-c*y for x, y in zip(m[i], m[r])]
        r += 1
    return r


def commutative():
    # Explicit minimal free resolution of k over R=k+V, V^2=0: prefix letter multiplication.
    for e in (1, 2, 3):
        for n in range(1, 4):
            a, b = e**(n-1), e**n
            d = [[0] * ((e+1)*b) for _ in range((e+1)*a)]
            for j in range(b):
                d[(j//e)*(e+1)+1+j % e][j*(e+1)] = 1
            r = rank(d, 3)
            ck(qrank(d) == r, "rational Betti rank")
            ck(r == b and (e+1)*b-r == e**(n+1), "bar differential exactness")
    # Multiplication of a split length-six Gorenstein algebra with hyperbolic form.
    # Project onto 1,u,v from (1,u,v,u',v',socle).
    for p in (2, 3, 5):
        for i, j in it.product(range(6), repeat=2):
            product = j if i == 0 else i if j == 0 else 5 if {i, j} in ({1, 3}, {2, 4}) else -1
            lhs = product if product in (0, 1, 2) else -1
            rhs = j if i == 0 and j < 3 else i if j == 0 and i < 3 else -1
            ck(lhs == rhs, "algebra retraction multiplication")
            if i in (1, 2) and j in (1, 2):
                ck(product == -1, "isotropic section")
        form = [[int({i, j} in ({1, 3}, {2, 4})) for i in range(1, 5)] for j in range(1, 5)]
        ck(rank(form, p) == 4, "Gorenstein pairing")
    # Exact witness that the free graded algebra in two letters is not commutative.
    ck(len({a+b for a, b in it.product(("x", "y"), repeat=2)}) == 4, "word dimension")


def main():
    groupchecks()
    permutation_controls()
    cartan()
    periodic()
    orbit_test()
    brauer()
    lattices()
    commutative()
    print("OK groups=8 permutation_boundaries=9 Cartan=4 cyclic_primes=5 tree_mesh_seeds=180 "
          "rational_bar=9 odd_orbits=2:1 M3,N5,Boolean")

MUT = [
    ("x > y for i, x", "x == y for i, x"),
    ("len(f) == hall", "len(f) == len(h)"),
    ("if n != p:", "if n == p:"),
    ("orders[y] % p != 0", "orders[y] % p == 0"),
    ("[(4, True)] * 3,", "[(4, True)] * 2,"),
    ("[(4, True)] * 6 +", "[(4, True)] * 5 +"),
    ("[(4, True)] * 15,", "[(4, True)] * 14,"),
    ("[(3, True)] * 2,", "[(3, True)] * 3,"),
    ("[(24, False)]", "[(24, True)]"),
    ("[(48, False)], \"general", "[(48, True)], \"general"),
    ("len(products(gl, q)) == 16", "len(products(gl, q)) == 8"),
    ("(s3, 3, {6})", "(s3, 3, {3})"),
    ("(-1)**j * v * det", "1**j * v * det"),
    ("g // prev", "g + prev"),
    ("sum(r[i]*r[j] for r in d)", "sum(r[i]+r[j] for r in d)"),
    ("[(3, 0, 0)], a", "[(2, 0, 0)], a"),
    ("[(2, 0)], b", "[(4, 0)], b"),
    ("(3, 0), (3, 0)], c", "(3, 0), (1, 1)], c"),
    ("(5, -1, 0, 0, 0, 0)]", "(4, 1, -1, 0, -1, 0)]"),
    ("b[(j-i) % p]", "b[j % p]"),
    ("u[a] = pow(a, -1, p)", "u[a] = a"),
    ("u[0] = -sum(u) % p", "u[0] = 1"),
    ("a*x % p for x in u", "x % p for x in u"),
    ("p-j, \"cyclic", "p-j+1, \"cyclic"),
    ("times(s, times(r, s, 3), 3) ==", "times(s, times(r, r, 3), 3) =="),
    ("e = times(add(I, s, -1, 3)", "e = times(add(I, s, 1, 3)"),
    ("x = add(r, times(r, r, 3), -1, 3)", "x = add(r, times(r, r, 3), 1, 3)"),
    ("twist*character, 3)", "character, 3)"),
    ("L = e*m + 1", "L = e*m + 2"),
    ("(i+j) % e, L-j", "(i+j+1) % e, L-j"),
    ("if ((i+1) % e, j) in known:", "if ((i+1) % e, j) not in nodes:"),
    ("return min((s for s in sub", "return max((s for s in sub"),
    ("len(failures) == 6", "len(failures) == 5"),
    ("len(failures) == 2", "len(failures) == 3"),
    ("(j//e)*(e+1)+1+j % e", "(j//e)*(e+1)+1"),
    ("else 5 if {i, j}", "else 2 if {i, j}"),
    ("rank(form, p) == 4", "rank(form, p) == 3"),
    ("qrank(d) == r", "qrank(d) != r"),
    ("7, True, 3, 2, 3, 9, True", "7, True, 3, 2, 3, 18, True"),
    ("4*((x >> 2) if fixed else wt(x >> 2))", "4*wt(x >> 2)"),
]


def mutations():
    with open(__file__, "rb") as fp:
        whole = fp.read()
    original = whole.decode("ascii")
    src, tail = original.split("\nMUT = [", 1)
    check = []
    with tempfile.TemporaryDirectory(prefix="thick-") as tmp:
        name = os.path.join(tmp, "altered.py")
        for idx, (a, b) in enumerate(MUT):
            ck(src.count(a) == 1 and "\n" not in a+b, "mutation site " + str(idx))
            patched = (src.replace(a, b) + "\nMUT = [" + tail).encode("ascii")
            ck(sum(x != y for x, y in zip(whole.splitlines(), patched.splitlines())) == 1, "physical edit")
            with open(name, "wb") as out:
                out.write(patched)
            for flag in ([], ["-O"]):
                proc = subprocess.run([sys.executable, "-B", "-S"] + flag + [name], capture_output=True)
                ck(proc.returncode == 23 and proc.stdout.startswith(b"REJECT ") and not proc.stderr,
                   "surviving or uncontrolled mutation " + str(idx))
            check.append(idx)
    print("OK physical_single_line_mutations=%d dual_mode_rejections=%d" % (len(check), 2*len(check)))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutations"]:
            mutations()
        elif not sys.argv[1:]:
            main()
        else:
            raise Rejected("arguments")
    except Rejected as exc:
        print("REJECT " + str(exc))
        sys.exit(23)

