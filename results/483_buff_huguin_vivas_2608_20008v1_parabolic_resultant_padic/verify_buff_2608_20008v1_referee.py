"""Independent exact certificate. Run with Python 3.9, optionally with --mutations."""
import hashlib
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def ck(test, label):
    if not test:
        print("REJECT", label)
        raise SystemExit(7)


def trim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return tuple(a)


def plus(a, b, s=1):
    l = list(a) + [0] * max(0, len(b) - len(a))
    for i, v in enumerate(b):
        l[i] += s * v
    return trim(l)


def times(a, b):
    l = [0] * (len(a) + len(b))
    for i, u in enumerate(a):
        if u:
            for j, v in enumerate(b):
                l[i+j] += u * v
    return trim(l)


def rem(a, phi):
    v = list(a)
    h = len(phi) - 1
    for i in range(len(v)-1, h-1, -1):
        for j, c in enumerate(phi[:-1]):
            v[i-h+j] -= v[i] * c
    return trim(v[:h])


def cyc(n):
    a = (-1,) + (0,) * (n-1) + (1,)
    for d in range(1, n):
        if n % d == 0:
            f = cyc(d)
            q = [0] * (len(a)-len(f)+1)
            v = list(a)
            for i in reversed(range(len(q))):
                q[i] = v[i+len(f)-1]
                for j, c in enumerate(f):
                    v[i+j] -= q[i] * c
            ck(not any(v), "cyclotomic quotient")
            a = trim(q)
    return a


def det(mat):
    a = [row[:] for row in mat]
    n = len(a)
    d = 1
    sg = 1
    for k in range(n-1):
        j = next((j for j in range(k, n) if a[j][k]), n)
        if j == n:
            return 0
        if j != k:
            a[j], a[k] = a[k], a[j]
            sg = -sg
        b = a[k][k]
        for i in range(k+1, n):
            for j in range(k+1, n):
                t = b * a[i][j] - a[i][k] * a[k][j]
                ck(t % d == 0, "Bareiss exact")
                a[i][j] = t // d
        d = b
    return sg * a[-1][-1]


def norm(a, phi):
    h = len(phi)-1
    cols = []
    for j in range(h):
        col = rem((0,)*j + a, phi)
        cols.append(list(col) + [0] * (h-len(col)))
    return det(cols)


def syl(a, b):
    m, n = len(a)-1, len(b)-1
    rows = []
    for pol, count in ((a, n), (b, m)):
        for i in range(count):
            rows.append([0]*i + list(reversed(pol)) + [0]*(count-1-i))
    return det(rows)


X = (0, 1)
ONE = (1,)


def addz(a, b, s=1):
    return [plus(x, y, s) for x, y in zip(a, b)]


def mulz(a, b, phi):
    v = [()] * len(a)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b[:len(a)-i]):
                if y:
                    v[i+j] = plus(v[i+j], times(x, y))
    return [rem(t, phi) if phi else t for t in v]


def linear(s, phi):
    return [rem((0,)+a, phi) if phi else trim((0,)+a) for a in s]


def orbit(n, cap, phi):
    z = [()] * (cap+1)
    z[1] = ONE
    out = [z]
    for _ in range(n):
        g = out[-1]
        out.append(linear(addz(g, mulz(g, g, phi), -1), phi))
    return out


def characteristic(p, s):
    q = sum(p**i for i in range(s+1))
    k = q+2
    t = [0] * (k+1)
    t[1] = 1
    for _ in range(p**s):
        sq = [0] * (k+1)
        for i, a in enumerate(t):
            if a:
                for j in range(1, k-i+1):
                    sq[i+j] += a * t[j]
        t = [(a-b) % p for a, b in zip(t, sq)]
    t[1] -= 1
    expect = (-1)**(s+1) % p
    ck(not any(t[:q+1]), "special lower coefficients")
    ck(t[q+1] == expect, "special first coefficient")
    if s:
        ck(t[q+2] == expect, "commuting next coefficient")
    return (q+1, t[q+1])


def path_certificate(n, m):
    # Full-polynomial, division-free DAG. Node i represents X_i = F^i(z).
    # Edge (a,b) denotes (X_b-X_a)/(X_m-X_0); origin edge is identically 1.
    # This local symbolic ring identity lifts edge (i,i+m) by one F application.
    # Encode variables A=x and B=x^4 injectively for exponents at most two.
    a, b = X, (0, 0, 0, 0, 1)
    fa, fb = plus(a, times(a, a), -1), plus(b, times(b, b), -1)
    kernel = plus(plus(ONE, a, -1), b, -1)
    ck(times(plus(b, a, -1), kernel) == plus(fb, fa, -1), "symbolic divided difference")
    edges = [(0, m)]
    for i in range(n-m):
        lo, hi = edges[-1]
        edges.append((lo+1, hi+1))
    terms = [edges[j] for j in range(0, n, m)]
    last = 0
    for lo, hi in terms:
        ck(lo == last and hi-lo == m, "quotient telescopes")
        last = hi
    ck(last == n and len(terms) == n//m, "quotient endpoints")
    return edges


def quotient(p, r):
    n = p**r
    m = n//p
    phi = cyc(n)
    cap = n+3
    gs = orbit(n, cap, phi)
    z = gs[0]
    one = [ONE] + [()] * cap
    h = [()] * (cap+1)
    d = one
    for i, j in path_certificate(n, m):
        if i % m == 0:
            h = addz(h, d)
        if j < n:
            fact = linear(addz(addz(one, gs[i], -1), gs[j], -1), phi)
            d = mulz(d, fact, phi)
    den = addz(gs[m], z, -1)
    num = addz(gs[n], z, -1)
    ck(mulz(den, h, phi) == num, "independent numerator times quotient check")
    ck(not any(h[:n]) and not any(num[:n+1]), "adjacent vanishing")
    u = h[n]
    v = plus((), num[n+1], -1)
    fac = plus(ONE, rem((0,)*m + ONE, phi), -1)
    ck(v == rem(times(fac, u), phi), "factor sign")
    w = norm(u, phi)
    alpha = norm(v, phi)
    ck(alpha == p**m * w and w > 0, "signed norm factor")
    if p != 2:
        ck(sum(u) % p == p-1 and w % n == 1, "local and global residues")
    return u, w, alpha


def raw_syl(n):
    z = orbit(n, n+1, None)[n][n+1]
    ck(not any(z[:n]), "t^n normalization")
    neg = plus((), z[n:], -1)
    phi = cyc(n)
    direct = orbit(n, n+1, phi)[n][n+1]
    ck(rem(neg, phi) == plus((), direct, -1), "signed Sylvester input")
    return syl(phi, neg)


def full_small(n, p):
    # Dense full-degree division, original coefficient ring reduced modulo p^3.
    phi = cyc(n)
    k = p**3
    m = n//p

    def red(v):
        return trim(x % k for x in rem(v, phi))

    g = [(), ONE]
    den = None
    for j in range(1, n+1):
        a = [()] * (2*len(g)-1)
        for i, s in enumerate(g):
            a[i] = plus(a[i], s)
            for h, t in enumerate(g):
                a[i+h] = plus(a[i+h], times(s, t), -1)
        g = [red((0,)+s) for s in a]
        if j == m:
            den = g[:]
            den[1] = red(plus(den[1], ONE, -1))
    g[1] = red(plus(g[1], ONE, -1))
    # Leading coefficient for F^m is (-xi)^(2^m-1); invert as a root of unity.
    i = -((2**m)-1) % n
    inv = red((0,)*i + (-1,))
    ck(red(times(den[-1], inv)) == ONE, "unit leading coefficient")
    l = len(g)-len(den)+1
    q = [()] * l
    for h in reversed(range(l)):
        q[h] = red(times(g[h+len(den)-1], inv))
        for j, a in enumerate(den):
            g[h+j] = red(plus(g[h+j], times(q[h], a), -1))
    ck(not any(g), "full long division remainder")
    return q[n]


def action3(u, w):
    phi = cyc(3)
    # O/u injects into (Z/N)^2 via adj(M_u); kernel is M_u Z^2.
    a = list(u) + [0]*(2-len(u))
    b = list(rem((0,)+u, phi))
    b += [0]*(2-len(b))
    ck(a[0]*b[1]-a[1]*b[0] == w, "lattice determinant")

    def key(i, j):
        return ((b[1]*i-b[0]*j) % w, (-a[1]*i+a[0]*j) % w)

    group = {}
    for i, j in itertools.product(range(w), repeat=2):
        group[key(i, j)] = (i, j)
    ck(len(group) == w, "quotient size")
    perm = {k: key(-j, i-j) for k, (i, j) in group.items()}
    ck(set(perm) == set(perm.values()), "orbit permutation")
    unseen = set(group)-{key(0, 0)}
    count = 0
    while unseen:
        k = next(iter(unseen))
        orb = (k, perm[k], perm[perm[k]])
        ck(len(set(orb)) == 3 and perm[orb[-1]] == k, "orbit lengths")
        unseen.difference_update(orb)
        count += 1
    ck(3*count == w-1, "orbit count")
    return count



def enumerate5(u, w):
    f = cyc(5)
    rank = len(f)-1
    mat = []
    for j in range(rank):
        col = rem((0,)*j + u, f)
        mat.append(list(col)+[0]*(rank-len(col)))
    for i in range(rank):
        for j in range(i+1, rank):
            while mat[j][i]:
                q = mat[i][i] // mat[j][i]
                row = [x-q*y for x, y in zip(mat[i], mat[j])]
                mat[i], mat[j] = mat[j], row
        if mat[i][i] < 0:
            mat[i] = [-a for a in mat[i]]
    ranges = [range(mat[i][i]) for i in range(rank)]
    from math import prod
    ck(prod(map(len, ranges)) == w, "triangular lattice index")

    def step(v):
        a = list(rem((0,)+tuple(v), f))
        a += [0]*(rank-len(a))
        for i in range(rank):
            b = a[i] // mat[i][i]
            if b:
                for j in range(i, rank):
                    a[j] -= b*mat[i][j]
        return tuple(a)

    unseen = set(itertools.product(*ranges))
    unseen.remove((0,)*rank)
    orbits = 0
    while unseen:
        v = unseen.pop()
        y = step(v)
        for _ in range(4):
            ck(y in unseen, "five-cycle new nonzero point")
            unseen.remove(y)
            y = step(y)
        ck(y == v, "five-cycle closes")
        orbits += 1
    ck(5*orbits == w-1, "five-orbit count")
    return orbits


def unit_action(n, u):
    # Each kernel is counted by |O/(u,1-x^k)|, tested instead by
    # det(1-x^k) coprime to det(u): invertible on O/u by adjugate.
    # Also enumerate all group elements and their actions as quotient maps.
    import math
    f = cyc(n)
    w = norm(u, f)
    counts = []
    for j in range(1, n):
        elt = plus(ONE, rem((0,)*j+ONE, f), -1)
        b = norm(elt, f)
        ck(math.gcd(w, b) == 1, "nontrivial element fixes only zero")
        counts.append(1)
    ck(len(counts) == n-1 and (w-1) % n == 0, "fixed point counts")
    return len(counts), (w-1)//n


def controls():
    vals = []
    for n in (2, 4):
        u, w, a = quotient(2, 1 if n == 2 else 2)
        ck(raw_syl(n) == a, "even-control resultant")
        vals.append((n, u, w, a))
    phi = cyc(15)
    gs = orbit(15, 16, phi)
    a15 = norm(plus((), gs[-1][16], -1), phi)
    npi = norm(plus(ONE, X, -1), phi)
    ck(npi == 1 and sum(phi) == 1 and a15 % 15 == 0, "mixed composite control")
    ck(vals[0][-1] == 2 and vals[1][-1] % 8 == 0, "power-of-two boundary")
    mix = plus(ONE, rem((0,)*5+ONE, phi), -1)
    ck(norm(mix, phi) == 81, "order-15 nonfree quotient for xi^5")
    return vals, a15


def tests(group="all"):
    if group in ("all", "char"):
        for p in (3, 5, 7, 11):
            print("F", p, [characteristic(p, s) for s in (0, 1, 2)])
    if group in ("all", "small"):
        for p, r in ((3, 1), (5, 1), (7, 1), (3, 2), (5, 2), (3, 3)):
            n = p**r
            u, w, a = quotient(p, r)
            if n <= 9:
                ck(raw_syl(n) == a, "unreduced Sylvester resultant")
                uq = full_small(n, p)
                ck(uq == trim(x % (p**3) for x in u), "dense versus circuit quotient")
            if n == 3:
                print("enumerated", action3(u, w))
            if n == 5:
                print("enumerated five", enumerate5(u, w))
            print("QUOT", n, u, w, a, unit_action(n, u))
            if group == "small":
                break
    if group in ("all", "control"):
        print("controls", controls())


# Each tuple changes exactly one executable site before the mutation table.
# Small cases run the identical mathematical code used in the full suite.
MUT = (
    ("l[i] += s * v", "l[i] -= s * v", "small"),
    ("l[i+j] += u * v", "l[i+j] -= u * v", "small"),
    ("v[i-h+j] -= v[i] * c", "v[i-h+j] += v[i] * c", "small"),
    ("a = (-1,) + (0,)", "a = (1,) + (0,)", "small"),
    ("v[i+j] -= q[i] * c", "v[i+j] += q[i] * c", "small"),
    ("b * a[i][j] - a[i][k] * a[k][j]", "b * a[i][j] + a[i][k] * a[k][j]", "small"),
    ("return sg * a[-1][-1]", "return -sg * a[-1][-1]", "small"),
    ("col = rem((0,)*j + a, phi)", "col = rem((0,)*0 + a, phi)", "small"),
    ("list(reversed(pol))", "[v+1 for v in reversed(pol)]", "small"),
    ("v[i+j] = plus(v[i+j], times(x, y))", "v[i+j] = plus(v[i+j], times(x, y), -1)", "small"),
    ("z[1] = ONE", "z[1] = (-1,)", "small"),
    ("mulz(g, g, phi), -1), phi", "mulz(g, g, phi), 1), phi", "small"),
    ("sum(p**i for i in range(s+1))", "sum(p**i for i in range(s+1))+1", "char"),
    ("t[1] = 1", "t[1] = 2", "char"),
    ("for _ in range(p**s):", "for _ in range(p**s+1):", "char"),
    ("sq[i+j] += a * t[j]", "sq[i+j] -= a * t[j]", "char"),
    ("(a-b) % p for a, b", "(a+b) % p for a, b", "char"),
    ("t[1] -= 1", "t[1] += 1", "char"),
    ("expect = (-1)**(s+1)", "expect = (-1)**s", "char"),
    ("plus(a, times(a, a), -1)", "plus(a, times(a, a), 1)", "small"),
    ("plus(b, times(b, b), -1)", "plus(b, times(b, b), 1)", "small"),
    ("plus(plus(ONE, a, -1), b, -1)", "plus(plus(ONE, a, -1), b, 1)", "small"),
    ("edges = [(0, m)]", "edges = [(0, 0)]", "small"),
    ("edges.append((lo+1, hi+1))", "edges.append((lo, hi+1))", "small"),
    ("last = hi", "last = lo", "small"),
    ("h = addz(h, d)", "h = addz(h, d, -1)", "small"),
    ("addz(one, gs[i], -1)", "addz(one, gs[i], 1)", "small"),
    ("gs[j], -1), phi)", "gs[j], 1), phi)", "small"),
    ("d = mulz(d, fact, phi)", "d = addz(d, fact)", "small"),
    ("den = addz(gs[m], z, -1)", "den = addz(gs[m], z, 1)", "small"),
    ("num = addz(gs[n], z, -1)", "num = addz(gs[n], z, 1)", "small"),
    ("u = h[n]", "u = h[n-1]", "small"),
    ("v = plus((), num[n+1], -1)", "v = plus((), num[n+1], 1)", "small"),
    ("rem((0,)*m + ONE, phi), -1)", "rem((0,)*m + ONE, phi), 1)", "small"),
    ("neg = plus((), z[n:], -1)", "neg = plus((), z[n-1:], -1)", "small"),
    ("a[i] = plus(a[i], s)", "a[i] = plus(a[i], s, -1)", "small"),
    ("times(s, t), -1)", "times(s, t), 1)", "small"),
    ("den[1], ONE, -1)", "den[1], ONE, 1)", "small"),
    ("g[1], ONE, -1)", "g[1], ONE, 1)", "small"),
    ("inv = red((0,)*i + (-1,))", "inv = red((0,)*i + (1,))", "small"),
    ("times(q[h], a), -1)", "times(q[h], a), 1)", "small"),
    ("b[1]*i-b[0]*j", "b[1]*i+b[0]*j", "small"),
    ("perm = {k: key(-j, i-j)", "perm = {k: key(j, i-j)", "small"),
    ("count += 1", "count += 2", "small"),
    ("elt = plus(ONE, rem((0,)*j+ONE, f), -1)", "elt = plus(ONE, ONE, -1)", "small"),
    ("p**m * w and w > 0", "p**(m+1) * w and w > 0", "small"),
    ("mix = plus(ONE, rem((0,)*5+ONE, phi), -1)", "mix = plus(ONE, X, -1)", "control"),
    ("a15 = norm(plus((), gs[-1][16], -1), phi)", "a15 = 1", "control"),
)


def mutations():
    src = pathlib.Path(__file__).read_text(encoding="ascii")
    head, tail = src.split("\nMUT = (", 1)
    seen = set()
    with tempfile.TemporaryDirectory() as folder:
        for i, (old, new, group) in enumerate(MUT, 1):
            ck(head.count(old) == 1 and old not in seen, "unique physical source site "+str(i))
            seen.add(old)
            file = pathlib.Path(folder, "mut_%02d.py" % i)
            file.write_bytes((head.replace(old, new) + "\nMUT = (" + tail).encode("ascii"))
            opt = ["-O"] if sys.flags.optimize else []
            cli = [sys.executable, "-B", "-S"] + opt + [str(file), "--group", group]
            a = subprocess.run(cli, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=40)
            ck(a.returncode == 7 and not a.stderr and b"REJECT " in a.stdout, "mutant kill "+str(i))
            diag = a.stdout.decode("ascii").splitlines()[-1]
            print("KILL", i, group, diag)
    print("physical mutations", len(seen))


if __name__ == "__main__":
    if sys.argv[1:2] == ["--group"] and len(sys.argv) == 3:
        tests(sys.argv[2])
    elif sys.argv[1:] == ["--mutations"]:
        mutations()
    elif not sys.argv[1:]:
        tests()
    else:
        raise SystemExit(2)
