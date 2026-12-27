import sys
sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

from fractions import Fraction
from itertools import combinations, product
from math import factorial, gcd, prod
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory


def ck(condition, label):
    if not condition:
        raise ValueError("CHECK: " + label)


def bracket(x, y, b):
    m = len(x)
    return tuple(b * sum((k - 2*i) * x[i-1] * y[k-i-1] for i in range(1, k))
                 for k in range(1, m+1))


def e(m, i, coeff=1):
    return tuple(coeff if s == i else 0 for s in range(1, m+1))


def scale(x, c):
    return tuple(c * a for a in x)


def add(*xs):
    return tuple(map(sum, zip(*xs)))


def matprod(a, b):
    z = list(zip(*b))
    return [[sum(s*t for s, t in zip(row, col)) for col in z] for row in a]


def matmap(a, b, scalar):
    return [[x + scalar * y for x, y in zip(u, v)] for u, v in zip(a, b)]


def matrix(x, b):
    n = len(x) + 1
    return [[b * (j+1) * x[i-j-1] if i > j else 0 for j in range(n)] for i in range(n)]


def unit(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def expm(a):
    ident = unit(len(a))
    out, power = ident, ident
    for k in range(1, len(a)):
        power = matprod(power, a)
        out = matmap(out, power, Fraction(1, factorial(k)))
    return out


def logm(a):
    n = len(a)
    ident = unit(n)
    base = matmap(a, ident, -1)
    out = [[0]*n for _ in range(n)]
    power = ident
    for k in range(1, n):
        power = matprod(power, base)
        out = matmap(out, power, Fraction((-1)**(k-1), k))
    return out


def law(x, y, b):
    z = logm(matprod(expm(matrix(x, b)), expm(matrix(y, b))))
    coords = tuple(Fraction(row[0], b) for row in z[1:])
    ck(all(a.denominator == 1 for a in coords), "integral BCH")
    ck(z == matrix(coords, b), "closed vector field")
    return tuple(map(int, coords))


def bch4(x, y, b):
    v = bracket(x, y, b)
    u, t = bracket(x, v, b), bracket(y, v, b)
    return add(x, y, scale(v, Fraction(1, 2)), scale(add(u, scale(t, -1)), Fraction(1, 12)),
               scale(bracket(y, u, b), Fraction(-1, 24)))


def bscale(m):
    return factorial(m)**2


def leading(m, j, b, vals):
    out = e(m, 2, vals[-1])
    for v in vals[:-1]:
        out = bracket(e(m, 1, v), out, b)
    return out


def block(d, q, b):
    l = d - 1
    return [[b*q*(d-i) if k == i else -b*(d+1-i) if k == i+1 else 0
             for i in range(1, l+1)] for k in range(1, l+1)]


def det(a):
    n = len(a)
    if not n:
        return 1
    mat = [r[:] for r in a]
    s, prev = 1, 1
    for k in range(n-1):
        u = next((j for j in range(k, n) if mat[j][k]), None)
        if u is None:
            return 0
        if k != u:
            mat[k], mat[u] = mat[u], mat[k]
            s = -s
        pivot = mat[k][k]
        for i in range(k+1, n):
            for j in range(k+1, n):
                v = mat[i][j] * pivot - mat[i][k] * mat[k][j]
                ck(not v % prev, "Bareiss divisibility")
                mat[i][j] = v // prev
        prev = pivot
    return s * mat[-1][-1]


def sub(a, rr, cc):
    return [[a[i][j] for j in cc] for i in rr]


def smith(a):
    n, last, diag = len(a), 1, []
    for k in range(1, n+1):
        sets = tuple(combinations(range(n), k))
        g = 0
        for rows, cols in product(sets, repeat=2):
            g = gcd(g, det(sub(a, rows, cols)))
        ck(g > 0 and not g % last, "determinantal divisors")
        diag.append(g // last)
        last = g
    return diag


def valuation(x, p):
    ck(x != 0, "valuation nonzero input")
    n = 0
    while x % p == 0:
        x //= p
        n += 1
    return n


def poly(d, j, i, b):
    return b**(d-j+1) * (i-j) * prod(i+j+s-1 for s in range(d-j))


def adjoint_column(d, i, j, b):
    m = 2*d-1
    z = bracket(e(m, j), e(m, i), b)
    for _ in range(d-j):
        z = bracket(e(m, 1), z, b)
    return z


def degrees(d):
    return ((d-1)*(d-2)*(d-3)//2, (2*d-1)*(2*d-3)**2)


def charnum(d, q, i):
    return (d+1-i) * q**(i-1)


def order(a, modulus):
    return modulus // gcd(a, modulus)


def small_law(x, y, p, b):
    return ((x[0]+y[0]) % p, (x[1]+y[1]) % p,
            (x[2]+y[2]+(b//2)*(x[0]*y[1]-x[1]*y[0])) % p)


def normal_kernels(table, inv):
    # Breadth-first search in the full normal subgroup lattice.
    n = len(table)
    start = frozenset([0])
    layers, seen = [start], {start}
    conj = [{table[table[t][g]][inv[t]] for t in range(n)} for g in range(n)]
    for h in layers:
        done = set(h)
        for g in range(n):
            if g in done:
                continue
            gn = {table[u][g] for u in h}
            done.update(gn)
            gens = conj[g]
            u, fringe = set(h), list(h)
            for v in fringe:
                for t in gens:
                    w = table[v][t]
                    if w not in u:
                        u.add(w)
                        fringe.append(w)
            z = frozenset(u)
            if z not in seen:
                seen.add(z)
                layers.append(z)
    return layers, conj


def finite_min(p, b):
    xs = list(product(range(p), repeat=3))
    ids = {x: i for i, x in enumerate(xs)}
    table = [[ids[small_law(x, y, p, b)] for y in xs] for x in xs]
    inv = [ids[tuple(-t % p for t in x)] for x in xs]
    ck(all(table[i][inv[i]] == 0 for i in range(len(xs))), "finite inverse")
    if p == 3:
        ck(all(table[table[i][j]][k] == table[i][table[j][k]]
               for i, j, k in product(range(len(xs)), repeat=3)), "finite associativity")
    a, c = ids[(0, 0, -1 % p)], ids[(0, 0, b % p)]
    target = table[a][c]
    kernels, conj = normal_kernels(table, inv)
    sizes = [len(xs)//len(h) for h in kernels if all(table[inv[y]][target] not in h for y in conj[a])]
    ck(sorted(map(len, kernels)) == [1, p] + [p*p]*(p+1) + [p**3], "all normal kernel sizes")
    return min(sizes), len(kernels)


def finite_class_three():
    # All subspaces, not just homogeneous or coordinate subspaces; RREF over F_5.
    n, p, b = 4, 5, bscale(4)
    checks = ideals = 0
    orders = []
    for r in range(n+1):
        for piv in combinations(range(n), r):
            free = [(i, j) for i, u in enumerate(piv) for j in range(u+1, n) if j not in piv]
            for digits in product(range(p), repeat=len(free)):
                rows = [list(e(n, u+1)) for u in piv]
                for (i, j), t in zip(free, digits):
                    rows[i][j] = t

                def inside(x):
                    v = list(x)
                    for u, row in zip(piv, rows):
                        c = v[u] % p
                        v = [(a-c*t) % p for a, t in zip(v, row)]
                    return not any(a % p for a in v)

                checks += 1
                if all(inside(bracket(row, e(n, j), b)) for row in rows for j in range(1, n+1)):
                    ideals += 1
                    if not inside(e(n, n, 2*b)):
                        orders.append(p**(n-r))
    x = add(e(n, 3, p), e(n, 4, -1))
    ck(bracket(e(n, 1), x, b) == e(n, 4, 2*b*p), "class three prime-to-p conjugator")
    ck(bracket(e(n, 1), bracket(e(n, 1), e(n, 2), b), b) == e(n, 4, 2*b*b), "third layer")
    ck(all(not any(z % p for z in bracket(e(n, j), x, b)) for j in range(1, n+1)), "central mod p")
    ck(checks == 1120 and orders == [625], "class three normal ideals")
    return checks, ideals, min(orders)


def check():
    rng = Random(912072)
    trials = 0
    for m in (3, 4, 5, 7):
        b = bscale(m)
        ck(b == factorial(m)*factorial(m), "integral scale")
        for _ in range(3):
            x, y, z = [tuple(rng.randint(-3, 3) for _ in range(m)) for _ in range(3)]
            a, c = matrix(x, b), matrix(y, b)
            ck(matmap(matprod(a, c), matprod(c, a), -1) == matrix(bracket(x, y, b), b), "derivations")
            zero = (0,)*m
            ck(add(bracket(x, bracket(y, z, b), b), bracket(y, bracket(z, x, b), b),
                   bracket(z, bracket(x, y, b), b)) == zero, "Jacobi")
            xy = law(x, y, b)
            ck(law(xy, z, b) == law(x, law(y, z, b), b), "BCH associativity")
            ck(law(x, scale(x, -1), b) == zero and law(x, x, b) == scale(x, 2), "BCH powers")
            if m <= 5:
                ck(xy == bch4(x, y, b), "independent BCH formula through degree four")
            for j in range(2, m+1):
                vals = tuple(rng.randint(1, 3) for _ in range(j-1))
                v = b**(j-2)*factorial(j-2)*prod(vals)
                ck(leading(m, j, b, vals) == e(m, j, v), "graded commutator leading term")
            trials += 1
    ck(det([[0, 2], [3, 4]]) == -6 and det([[1, 4], [2, 8]]) == 0, "det pivot and rank")
    ck(smith([[6, 0], [0, 10]]) == [2, 30], "mixed Smith factors")
    snfs = 0
    for d in range(3, 8):
        p, b, m, l = 17, 2, 2*d-1, d-1
        for v in (1, 2):
            u = (d-1)*v
            q = p**u
            a = add(e(m, d, q), e(m, d+1, -1))
            c = e(m, m, b)
            aa = block(d, q, b)
            cols = [bracket(e(m, i), a, b) for i in range(1, m+1)]
            ck(aa == [[col[d+j] for col in cols[:l]] for j in range(l)], "bidiagonal adjoint")
            ck(cols[l-1] == scale(c, q) and not any(any(z) for z in cols[l:]), "last central bracket")
            ck(det(aa) == (b*q)**l*factorial(l), "adjoint determinant")
            diag = smith(aa)
            ck(all(y % x == 0 for x, y in zip(diag, diag[1:])), "Smith divisibilities")
            ck([valuation(x, p) for x in diag] == [0]*(l-1)+[u*l], "cyclic p-primary Smith part")
            mod = p**(1+u*(l-1))
            zs = [charnum(d, q, i) % mod for i in range(1, l+1)]
            ck(all(sum(z*y for z, y in zip(zs, col)) % mod == 0 for col in zip(*aa)), "character kills")
            ck(b*zs[-1] % mod != 0, "character sees central element")
            ck([order(z, mod) for z in zs] == [p**(1+u*(l-i)) for i in range(1, l+1)], "orders")
            snfs += 1
    ranks = 0
    for d in range(4, 17):
        l, r, b = d-1, d-2, 2
        js = list(range(d-r+1, d+1))
        arr = [[poly(d, j, i, b) for i in range(1, l+1)] for j in js]
        for j, row in zip(js, arr):
            for i, val in enumerate(row, 1):
                ck(adjoint_column(d, i, j, b) == e(2*d-1, d+i, val), "iterated adjoint")
        minors = [det(sub(arr, range(r), cc)) for cc in combinations(range(l), r)]
        ck(any(minors), "interpolation minor")
        ck(min(sum(l-i for i in cc) for cc in combinations(range(1, l+1), r))*(d-1) == degrees(d)[0],
           "minimum volume exponent")
        ranks += 1
    # Independently enumerate the image of a joint character for a small prime-power instance.
    d, p, q, modulus = 4, 11, 11, 11**3
    cols = (1, 3)
    h = [[poly(d, j, i, 1) for i in cols] for j in (3, 4)]
    zz = [charnum(d, q, i) for i in cols]
    ck(det(h) % p and len(set(zz)) == 2, "small character minor")
    # Invert the minor, then enumerate the full joint image independently.
    adj = [[h[1][1], -h[0][1]], [-h[1][0], h[0][0]]]
    ck(matprod(adj, h) == [[det(h), 0], [0, det(h)]], "adjugate separation")
    volume = prod(len({k*z % modulus for k in range(modulus)}) for z in zz)
    ranges = [range(order(z, modulus)) for z in zz]
    image = {tuple(sum(a*t*z for a, t, z in zip(row, ts, zz)) % modulus for row in h)
             for ts in product(*ranges)}
    ck(volume == len(image) == 11**4, "different-order volume")
    ck([degrees(d) for d in (4, 8, 16, 32, 64)] ==
       [(3, 175), (105, 2535), (1365, 26071), (13485, 234423), (119133, 1984375)], "degree table")
    cls = finite_class_three()
    mins = [finite_min(3, 2), finite_min(5, bscale(3))]
    ck(mins == [(27, 7), (125, 9)], "minimal separating order")
    # Check the finite multiplication is the actual reduction of the integral BCH law.
    for x, y in [((1, 0, 0), (0, 1, 0)), ((2, 1, 2), (1, 0, 2))]:
        ck(tuple(a % 3 for a in law(x, y, 2)) == small_law(x, y, 3, 2), "integral reduction")
    print("PASS matrix_trials=%d smith_blocks=%d rank_windows=%d" % (trials, snfs, ranks))
    print("class_three_subspaces=%d ideals=%d minimum=%d" % cls)
    print("normal_kernels=7,9 minimum_orders=27,125 joint_character_volume=14641")


# Mutation specifications are outside the source prefix being physically changed.
MUTATIONS = (
    ("(k - 2*i)", "(k - i)"),
    ("b * (j+1) *", "b * (j+2) *"),
    ("b * (j+1) *", "(j+1) *"),
    ("Fraction(1, factorial(k))", "Fraction(1, factorial(k+1))"),
    ("Fraction((-1)**(k-1), k)", "Fraction(1, k)"),
    ("Fraction(row[0], b)", "Fraction(row[0], b+1)"),
    ("scale(v, Fraction(1, 2))", "scale(v, Fraction(-1, 2))"),
    ("scale(t, -1)", "scale(t, 1)"),
    ("Fraction(-1, 24)", "Fraction(1, 24)"),
    ("return factorial(m)**2", "return factorial(m)"),
    ("vals[-1])", "vals[0])"),
    ("for v in vals[:-1]:", "for v in vals[1:]:"),
    ("b*q*(d-i) if", "b*q*(d+i) if"),
    ("-b*(d+1-i) if", "-b*(d-i) if"),
    ("k == i+1 else", "k == i-1 else"),
    ("s = -s", "s = s"),
    ("gcd(g, det(sub(a, rows, cols)))", "max(g, abs(det(sub(a, rows, cols))))"),
    ("diag.append(g // last)", "diag.append(g)"),
    ("n += 1", "n += 2"),
    ("b**(d-j+1) * (i-j)", "b**(d-j) * (i-j)"),
    ("prod(i+j+s-1 for", "prod(i+j+s for"),
    ("range(d-j))", "range(d-j+1))"),
    ("range(d-j):", "range(max(0, d-j-1)):"),
    ("(d-2)*(d-3)//2", "(d-2)*(d-2)//2"),
    ("(2*d-3)**2", "(2*d-2)**2"),
    ("(d+1-i) * q**(i-1)", "(d-i) * q**(i-1)"),
    ("return modulus // gcd(a, modulus)", "return modulus // gcd(a+1, modulus)"),
    ("x[0]*y[1]-x[1]*y[0]", "x[0]*y[1]+x[1]*y[0]"),
    ("gens = conj[g]", "gens = {g}"),
    ("return min(sizes), len(kernels)", "return min(sizes)-1, len(kernels)"),
)


def mutate():
    src = Path(__file__).read_text(encoding="ascii")
    hdr, sep, suffix = src.partition("# Mutation specifications")
    killed, survived = [], []
    with TemporaryDirectory() as tmp:
        for j, (a, b) in enumerate(MUTATIONS, 1):
            ck(hdr.count(a) == 1, "unique mutation anchor %d" % j)
            path = Path(tmp, "variant_%02d.py" % j)
            path.write_bytes((hdr.replace(a, b, 1)+sep+suffix).encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            child = run([sys.executable]+flags+[str(path)], capture_output=True, timeout=120)
            if child.returncode and b"CHECK:" in child.stderr:
                killed.append(j)
            else:
                survived.append((j, child.returncode, child.stderr.decode("utf-8")[-120:]))
    ck(not survived, "survivors %r" % (survived,))
    print("physical_mutants=%d killed=%d survivors=0" % (len(MUTATIONS), len(killed)))


if __name__ == "__main__":
    check()
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    elif sys.argv[1:]:
        raise SystemExit("usage: verifier.py [--mutate]")
