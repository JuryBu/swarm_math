"""Exact finite certificates. Run normally or with --mutate; standard library only."""
import ast
import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def check(ok, msg):
    if not ok:
        raise ValueError("invariant: " + msg)


# Sparse polynomials in six variables over the prime field of order two.
ONE = frozenset({(0,) * 6})
ZERO = frozenset()


def var(i):
    return frozenset({tuple(int(j == i) for j in range(6))})


def mul(f, g):
    h = set()
    for m in f:
        for n in g:
            z = tuple(i + j for i, j in zip(m, n))
            h.symmetric_difference_update([z])
    return frozenset(h)


def power(f, n):
    v = ONE
    for _ in range(n):
        v = mul(v, f)
    return v


def unshift(f, i, n):
    check(all(m[i] >= n for m in f), "exact monomial division")
    return frozenset(tuple(x - n if j == i else x for j, x in enumerate(m)) for m in f)


def pp(t, a, b):
    return power(t, 5) ^ mul(a, power(t, 6)) ^ mul(b, power(t, 8))


def disg(f):
    # Polynomial division by x^2*y + x*y^2.
    r, q = set(f), set()
    while True:
        candidates = [m for m in r if m[0] >= 2 and m[1] >= 1]
        if not candidates:
            break
        x, y, *rest = max(candidates)
        r.remove((x, y, *rest))
        r.symmetric_difference_update([(x - 1, y + 1, *rest)])
        q.symmetric_difference_update([(x - 2, y - 1, *rest)])
    return frozenset(q), frozenset(r)


def symbolic():
    x, y, a, b, c, d = map(var, range(6))
    s = a ^ c
    v = y ^ mul(mul(s, y), x ^ y)
    g = mul(mul(x, y), x ^ y)
    u = mul(ONE ^ mul(s, x ^ y), ONE ^ mul(s, y))
    check(mul(mul(x, v), x ^ v) == mul(u, g), "second generator unit")
    rd = unshift(pp(y, c, d), 1, 5)
    rn = unshift(pp(y ^ mul(s, power(y, 2)), a, b), 1, 5)
    wd = ONE ^ unshift(pp(y, c, d), 1, 3)
    wn = ONE ^ unshift(pp(y, a, b), 1, 3)
    den = mul(rd, wd)
    hg = mul(mul(y, x ^ y), mul(unshift(rn ^ rd, 1, 2), wd))
    hh = mul(mul(x, y), mul(unshift(wn ^ wd, 1, 2), rd))
    hn = den ^ hg ^ hh
    f0 = power(x, 3) ^ pp(v, a, b)
    f1 = power(x, 3) ^ pp(y, c, d)
    q, rem = disg(mul(den, f0) ^ mul(hn, f1))
    check(not rem and mul(den, f0) == mul(hn, f1) ^ mul(q, g), "full symbolic row equality")
    for h in (rd, wd, u, hn):
        check({m for m in h if m[:2] == (0, 0)} == set(ONE), "invertible symbol")
    return len(q), len(hn)


def zzadd(*terms):
    z = {}
    for scalar, f in terms:
        for m, k in f.items():
            z[m] = z.get(m, 0) + scalar * k
    return {m: k for m, k in z.items() if k}


def zzmul(*factors):
    p = {next(iter(ONE)): 1}
    for f in factors:
        q = {}
        for m, a in p.items():
            for n, b in f.items():
                w = tuple(i + j for i, j in zip(m, n))
                q[w] = q.get(w, 0) + a * b
        p = {m: k for m, k in q.items() if k}
    return p


def companion_symbolic():
    # Polynomial identities over Z specialize in all characteristics.
    x, y, L, rho, k, H = [{next(iter(var(i))): 1} for i in range(6)]
    yy = zzmul(y, y)
    z = zzadd((1, yy), (1, zzmul(x, L)))
    raw = zzmul(L, L, zzadd((1, zzmul(x, x)), (1, zzmul(yy, yy))))
    norm = zzadd((1, zzmul(z, z)), (-2, zzmul(yy, z)), (1, zzmul(yy, yy)), (1, zzmul(yy, yy, L, L)))
    check(raw == norm, "universal companion row normalization")
    v = zzadd((1, zzmul(rho, rho)), (1, zzmul(y, k)))
    vz = zzmul(v, z)
    image = zzadd((1, zzmul(vz, vz)), (-2, zzmul(rho, rho, yy, vz)), (1, zzmul(v, v, H)))
    target = zzmul(v, v, zzadd((1, zzmul(z, z)), (-2, zzmul(yy, z)), (1, H)))
    row = zzmul(v, k, z, y, yy)
    check(image == zzadd((1, target), (2, row)), "universal odd-characteristic row lift")


def fm(a, b):
    # The polynomial T^2+T+1, bits in increasing order of degree.
    r = (a if b & 1 else 0) ^ (a << 1 if b & 2 else 0)
    return r ^ (7 if r & 4 else 0)


def finv(v):
    return next(w for w in range(1, 4) if fm(v, w) == 1)


def axpy(vec, w, scalar):
    for i, v in w.items():
        val = vec.get(i, 0) ^ fm(scalar, v)
        if val:
            vec[i] = val
        else:
            vec.pop(i, None)


def reduced(v, pc):
    v = dict(v)
    for k in sorted(pc, reverse=True):
        if k in v:
            axpy(v, pc[k], v[k])
    return v


def insert(v, pc):
    w = reduced(v, pc)
    if w:
        k = max(w)
        s = finv(w[k])
        pc[k] = {j: fm(c, s) for j, c in w.items()}


BAS = [(0, j) for j in range(7)] + [(1, j) for j in range(3)] + [(2, 0)]
MON = [(i, d - i) for d in range(9) for i in range(d + 1)]


def nf(i, j, a):
    if i + j >= 7:
        return {}
    if (i, j) in BAS:
        return {BAS.index((i, j)): 1}
    if i >= 3:
        w = nf(i - 3, j + 5, a)
        axpy(w, nf(i - 3, j + 6, a), a)
        return w
    if i == 2:
        return nf(1, j + 1, a)
    return nf(0, j + 3, a)


def prod(x, y, a):
    v = {}
    for i, s in x.items():
        for j, t in y.items():
            u, w = BAS[i]
            h, k = BAS[j]
            axpy(v, nf(u + h, w + k, a), fm(s, t))
    return v


def pw(x, n, a):
    z = {0: 1}
    for _ in range(n):
        z = prod(z, x, a)
    return z


def alg(a, b):
    gens = [[(3, 0, 1), (0, 5, 1), (0, 6, a), (0, 8, b)], [(2, 1, 1), (1, 2, 1)]]
    rows = {}
    for gen in gens:
        for i, j in MON:
            v = {MON.index((i + u, j + w)): s for u, w, s in gen if s and i + j + u + w < 9}
            insert(v, rows)
    check(len(MON) - len(rows) == 11, "Macaulay colength")
    for i, j in MON:
        v = {MON.index((i, j)): 1}
        axpy(v, {MON.index(BAS[k]): c for k, c in nf(i, j, a).items()}, 1)
        check(not reduced(v, rows), "independent normal form")
    td = {}
    col = set()
    for i, j in BAS:
        r = nf(i + 2, j, a)
        r.update({k + 11: s for k, s in nf(i, j + 2, a).items()})
        insert(r, td)
        r = nf(i, j + 4, a)
        r.update({k + 11: s for k, s in nf(i + 2, j, a).items()})
        insert(r, td)
    check(22 - len(td) == 14, "Tjurina dimension")
    for i, j in BAS:
        r = nf(i + 1, j, a)
        r.update({k + 11: s for k, s in nf(i, j + 1, a).items()})
        col.add(tuple(sorted(r.items())))
    pc = {}
    for r in col:
        insert(dict(r), pc)
    check(len(pc) == 10 and not nf(1, 6, a) and not nf(0, 7, a), "socle kernel")
    dims = []
    for e in range(8):
        pc = {}
        for i, j in MON:
            if i + j >= e:
                insert(nf(i, j, a), pc)
        dims.append(len(pc))
    check([k - n for k, n in zip(dims, dims[1:])] == [1, 2, 3, 2, 1, 1, 1], "Hilbert function")
    # Independently compare every table entry including products of degree > 8 (zero by seventh power).
    for i, j in itertools.product(range(11), repeat=2):
        u, w = BAS[i]
        h, k = BAS[j]
        v = prod({i: 1}, {j: 1}, a)
        exp = {MON.index(BAS[n]): s for n, s in v.items()}
        if u + w + h + k <= 8:
            axpy(exp, {MON.index((u + h, w + k)): 1}, 1)
        check(not reduced(exp, rows), "table against ideal row space")


def image_witness(a, b, c, d):
    x, y = nf(1, 0, c), nf(0, 1, c)
    z = dict(y)
    axpy(z, nf(1, 1, c), a ^ c)
    axpy(z, nf(0, 2, c), a ^ c)
    r = pw(x, 3, c)
    for n, t in ((5, 1), (6, a), (8, b)):
        axpy(r, pw(z, n, c), t)
    check(not r, "finite-field first relation")
    check(prod(pw(x, 2, c), z, c) == prod(x, pw(z, 2, c), c), "finite-field triple relation")
    pc = {}
    for i, j in BAS:
        insert(prod(pw(x, i, c), pw(z, j, c), c), pc)
    check(len(pc) == 11, "finite-field substitution isomorphism")


def addp(x, y, p):
    return [(a + b) % p for a, b in zip(x, y)]


def series(n, terms, p):
    s = [0] * n
    for k, v in terms:
        if k < n:
            s[k] = (s[k] + v) % p
    return s


def pmul(x, y, p):
    n = len(x)
    z = [0] * n
    for i, a in enumerate(x):
        if a:
            for j in range(n - i):
                z[i + j] = (z[i + j] + a * y[j]) % p
    return z


def hfun(p, l, a, b, n, rho):
    L = series(n, [(0, l), (p, a), (p + 1, 1), (2 * p, b)], p)
    h = addp(series(n, [(0, 1)], p), pmul(L, L, p), p)
    z = ([0] * 4 + h)[:n]
    return [v * pow(rho, i, p) % p for i, v in enumerate(z)]


def divunit(f, d, p):
    q = [0] * len(f)
    for i, v in enumerate(f):
        s = sum(d[j] * q[i - j] for j in range(1, i + 1))
        q[i] = (v - s) * pow(d[0], -1, p) % p
    return q


def length_comp(p, h, m):
    # Independent multiplication matrix of z*y^3 on 1,z over Fp[y]/y^n.
    n = m + 5
    piv = {}
    for i in range(n):
        for z in (False, True):
            if z:
                row = {i + 3 + k: -v % p for k, v in enumerate(h) if v and i + 3 + k < n}
                if i + 5 < n and p != 2:
                    row[n + i + 5] = 2
            else:
                row = {n + i + 3: 1} if i + 3 < n else {}
            while row:
                col = max(row)
                a = row[col]
                if col not in piv:
                    piv[col] = {j: u * pow(a, -1, p) % p for j, u in row.items()}
                    break
                for j, u in piv[col].items():
                    b = (row.get(j, 0) - a * u) % p
                    if b:
                        row[j] = b
                    else:
                        row.pop(j, None)
    check(2 * n - len(piv) == m + 6, "independent companion quotient length")


def comp(p, l, a, b, c, d):
    res = (1 + l * l) % p == 0
    if res and bool(a) != bool(c):
        return 0
    rho = (c * pow(a, -1, p)) % p if res and a and p != 2 else 1
    n = 4 * p + 18
    h = hfun(p, l, a, b, n, rho)
    k = hfun(p, l, c, d, n, 1)
    coeff = [(0, l), (p, c), (p + 1, 1), (2 * p, d)]
    independent = [(4, 1)] + [(4 + i + j, u * v) for i, u in coeff for j, v in coeff]
    check(k == series(n, independent, p), "original companion expansion")
    m = next(i for i, v in enumerate(k) if v)
    r = (p if a else p + 1) if res else 0
    check(m == 4 + (2 * r if p == 2 else r), "companion contact order")
    length_comp(p, k, m)
    check(not any(h[:m]), "matching valuation")
    q = divunit(h[m:], k[m:], p)
    if p != 2:
        v = [rho * rho % p] + [0] * (len(q) - 1)
        inv = pow(2 * v[0], -1, p)
        for i in range(1, len(q)):
            v[i] = (q[i] - sum(v[j] * v[i - j] for j in range(1, i))) * inv % p
        check(v[0] == rho * rho % p, "mixed term divisible by zy^3")
    else:
        v = [q[2 * i] if 2 * i < len(q) else 0 for i in range(len(q))]
    check(pmul(v, v, p) == q, "unit square root")
    check(pmul(pmul(v, v, p), k[m:], p) == h[m:], "pure coefficient identity")
    return 1


def quadratic_checks():
    # A finite ICIS competitor of identical fourth jet and different length.
    rows = {}
    for gen in ([(3, 0), (0, 6)], [(2, 1), (1, 2)]):
        for i, j in MON:
            row = {MON.index((i + u, j + w)): 1 for u, w in gen if i + j + u + w <= 8}
            insert(row, rows)
    check(len(MON) - len(rows) == 12, "fourth-jet inequivalence witness")
    # Direct low-order coefficient laws over F4 in the (c,m)=(4,2) case.
    for a, b, s, v in itertools.product(range(4), repeat=4):
        sq = fm(v, v)
        # z -> (1+v*y) z: inverse square = 1+v^2*y^2 modulo y^4.
        # Inserting a subsequent y^2 translation when A=a*y^3 gives B+A*s*y^2+s^2*y^4.
        B = {2: 1, 3: b}
        invsq = {0: 1, 2: sq}
        terms = {}
        for i, l in B.items():
            for j, h in invsq.items():
                if i + j < 6:
                    axpy(terms, {i + j: 1}, fm(l, h))
        axpy(terms, {4: 1}, fm(s, s))
        axpy(terms, {5: 1}, fm(a, s))
        check(terms.get(4, 0) == fm(s ^ v, s ^ v), "quartic spoke")
        check(terms.get(5, 0) == fm(b, sq) ^ fm(a, s), "quintic spoke")
    patterns = sorted({tuple(sorted(n)) for n in itertools.product(range(3, 6), repeat=3) if sum(n) <= 11})
    check(patterns == [(3, 3, 3), (3, 3, 4), (3, 3, 5), (3, 4, 4)], "branch order strata")
    check([(c, m) for c in (4, 5) for m in range(2, 12) if 2 * c + m <= 11] == [(4, 2), (4, 3)],
          "quadratic extremal strata")


def main():
    q, h = symbolic()
    companion_symbolic()
    for a, b in itertools.product(range(4), repeat=2):
        alg(a, b)
    for a, b, c, d in itertools.product(range(4), repeat=4):
        image_witness(a, b, c, d)
    cnt = 0
    for p, l in ((2, 1), (3, 1), (5, 2), (5, 1), (7, 1), (13, 5)):
        vals = list(range(min(4, p)))
        for a, c, b, d in itertools.product(vals, vals, vals[:2], vals[:2]):
            cnt += comp(p, l, a, b, c, d)
    quadratic_checks()
    print("Exact characteristic-two row certificate: H numerator %d terms, quotient %d terms." % (h, q))
    print("16 Macaulay quotients; 1936 table products; length 11, Tjurina 14, socle degree 6.")
    print("256 invertible GF(4) substitutions; %d companion truncated unit-square witnesses." % cnt)
    print("Ambient stratum arithmetic and 256 exceptional quartic/quintic coefficient checks passed.")


MUT = [
    ("raw = zzmul(L, L, zzadd", "raw = zzmul(L, zzadd"),
    ("row = zzmul(v, k, z, y, yy)", "row = zzmul(v, k, z, yy)"),
    ("(1, target), (2, row)", "(1, target), (-2, row)"),
    ("s = a ^ c", "s = a ^ b"),
    ("return power(t, 5) ^", "return power(t, 4) ^"),
    ("x - 1, y + 1, *rest", "x - 1, y + 2, *rest"),
    ("x - 2, y - 1, *rest", "x - 2, y, *rest"),
    ("hg = mul(mul(y, x ^ y)", "hg = mul(mul(x, x ^ y)"),
    ("hh = mul(mul(x, y)", "hh = mul(mul(y, y)"),
    ("if i + j >= 7:", "if i + j >= 6:"),
    ("j + 5, a)", "j + 4, a)"),
    ("j + 6, a), a)", "j + 5, a), a)"),
    ("return nf(1, j + 1, a)", "return nf(1, j, a)"),
    ("return nf(0, j + 3, a)", "return nf(0, j + 2, a)"),
    ("(0, 6, a), (0, 8, b)", "(0, 5, a), (0, 8, b)"),
    ("r = nf(i, j + 4, a)", "r = nf(i, j + 3, a)"),
    ("(0, 2, c), a ^ c", "(0, 2, c), b ^ c"),
    ("2 * p, b", "2 * p - 1, b"),
    ("[0] * 4 + h", "[0] * 3 + h"),
    ("rho = (c * pow(a, -1, p))", "rho = (a * pow(c, -1, p))"),
    ("inv = pow(2 * v[0], -1, p)", "inv = pow(v[0], -1, p)"),
    ("v[j] * v[i - j]", "v[j] + v[i - j]"),
    ("row = {n + i + 3: 1} if i + 3 < n", "row = {n + i + 4: 1} if i + 4 < n"),
    ("axpy(terms, {5: 1}, fm(a, s))", "axpy(terms, {5: 1}, fm(b, s))"),
]


def mutations():
    src = Path(__file__).read_bytes()
    check(src.isascii() and b"\r" not in src and max(map(len, src.splitlines())) <= 115, "source format")
    tree = ast.parse(src)
    check(all(type(x).__name__ not in ("As" + "sert", "D" + "iv") for x in ast.walk(tree)), "source operations")
    check(not any(isinstance(x, ast.Constant) and type(x.value).__name__ == "fl" + "oat" for x in ast.walk(tree)),
          "integer arithmetic")
    check(src.endswith(b"\n") and not src.startswith(b"#!"), "source envelope")
    pieces = src.split(b"MUT = [", 1)
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    mode = str((sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize))
    with tempfile.TemporaryDirectory() as td:
        for i, (a, b) in enumerate(MUT, 1):
            orig, new = a.encode("ascii"), b.encode("ascii")
            check(pieces[0].count(orig) == 1, "unique physical line %d" % i)
            v = pieces[0].replace(orig, new) + b"MUT = [" + pieces[1]
            check(sum(x != y for x, y in zip(src.splitlines(), v.splitlines())) == 1, "physical delta")
            path = Path(td, "m%d.py" % i)
            path.write_bytes(v)
            cp = subprocess.run([sys.executable] + flags + [os.fspath(path), "--child", mode], capture_output=True)
            check(cp.returncode == 1 and b"invariant:" in cp.stderr and b"MODE_MISMATCH" not in cp.stderr,
                  "mutation survived or wrong failure %d" % i)
    print("Physical single-line mathematical mutations rejected: %d/%d." % (len(MUT), len(MUT)))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if "--child" in sys.argv:
        md = str((sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize))
        if md != sys.argv[-1]:
            raise RuntimeError("MODE_MISMATCH")
    main()
    if "--mutate" in sys.argv:
        mutations()
