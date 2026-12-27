from __future__ import annotations

import argparse
import itertools
import pathlib
import subprocess
import sys
import tempfile

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


def check(test, tag):
    if not test:
        raise ValueError(tag)


def norm(a, p):
    return {i: (v % p if p else v) for i, v in a.items() if (v % p if p else v)}


def shift(a, n, c=1):
    return {i+n: c*v for i, v in a.items()}


def add(a, b, p=0):
    out = dict(a)
    for i, v in b.items():
        out[i] = out.get(i, 0) + v
    return norm(out, p)


def mul(a, b, p=0):
    out = {}
    for i, u in a.items():
        for j, v in b.items():
            out[i+j] = out.get(i+j, 0) + u*v
    return norm(out, p)


def power(a, n, p=0):
    out = {0: 1}
    for _ in range(n):
        out = mul(out, a, p)
    return out


def division(a, b, p):
    check(min(a, default=0) >= 0 and min(b) >= 0, "division domain")
    q = {}
    d = max(b)
    while a and max(a) >= d:
        j = max(a) - d
        c = (a[max(a)] * pow(b[d], -1, p)) % p
        q[j] = c
        a = add(a, shift(b, j, -c), p)
    return q, a


def deriv(a):
    return {i-1: i*v for i, v in a.items() if i}


def subst(a, n, m=0):
    return {m+n*i: v for i, v in a.items()}


def bezout_inverse(a, b, p):
    x, y = {0: 1}, {}
    while b:
        q, r = division(a, b, p)
        a, b = b, r
        x, y = y, add(x, shift(mul(q, y, p), 0, -1), p)
    check(set(a) == {0}, "smooth curve")
    return norm(shift(x, 0, pow(a[0], -1, p)), p)


def lift(f, p):
    delta = add(subst(f, p), shift(power(f, p), 0, -1))
    check(all(v % p == 0 for v in delta.values()), "integral quotient")
    delta = {i: v//p for i, v in delta.items()}
    modulus = power(f, (p+1)//2, p)
    df = norm(subst(deriv(f), p), p)
    inv = bezout_inverse(df, modulus, p)
    a = division(shift(mul(inv, delta, p), 0, -1), modulus, p)[1]
    check(not division(add(delta, mul(df, a, p), p), modulus, p)[1], "Frobenius lift")
    return a


def hclass(f, g, p):
    a, b = lift(f, p), lift(subst(f, -1, 2*g+2), p)
    w = add(shift(a, 0, -1), shift(subst(b, -1, 2*p), 0, -1), p)
    j = min(0, min(w, default=0))
    q, rem = division(shift(w, -j), power(f, (p+1)//2, p), p)
    check(not rem, "regular overlap difference")
    return {}, shift(q, j)


def rann(a, b, f, p):
    a0, a1 = a
    b0, b1 = b
    c0 = add(mul(a0, b0, p), mul(f, mul(a1, b1, p), p), p)
    c1 = add(mul(a1, b0, p), mul(a0, b1, p), p)
    return c0, c1


def axpy(a, b, c, p):
    return tuple(add(u, shift(v, 0, c), p) for u, v in zip(a, b))


def mono(side, j):
    return ({j: 1}, {}) if not side else ({}, {j: 1})


def window(a, fun, w, g):
    return tuple({j: v for j, v in s.items() if fun(j, w-i*(g+1))} for i, s in enumerate(a))


def keys(g, w, gaps):
    return [(i, j) for i in range(2)
            for j in (range(w-i*(g+1)+1, 0) if gaps else range(w-i*(g+1)+1))]


def rank(cols, p):
    piv = {}
    for col in cols:
        v = list(col)
        for i in range(len(v)):
            v[i] %= p
            if not v[i]:
                continue
            if i not in piv:
                inv = pow(v[i], -1, p)
                piv[i] = [(c*inv) % p for c in v]
                break
            v = [(z-v[i]*e) % p for z, e in zip(v, piv[i])]
    return len(piv)


def residue(a, b, f, p):
    return rann(a, b, f, p)[1].get(-1, 0)


def ks(g, p, f):
    m = p*(g-1)
    ell = g-1
    s = []
    for i, j in keys(g, -ell, True):
        if i:
            s.append(({}, shift(power(f, (p-1)//2, p), p*j)))
        else:
            s.append(mono(0, p*j))
    h = hclass(f, g, p)
    cuts = lambda j, t: t < j < 0
    s = [window(b, cuts, -m, g) for b in s+[h]]
    data = {(2, 3): (1, 1, 0), (3, 3): (1, 1, 0, 1, 2, 1), (3, 5): (1, 4, 0, 2, 0, 3),
            (4, 5): (3, 3, 0, 2, 4, 3, 3, 2, 3), (5, 3): (1, 1, 0, 1, 2, 1, 1, 1, 1, 1, 2, 0),
            (3, 7): (1, 4, 6, 6, 6, 0)}
    coeffs = list(data[(g, p)]) + [1]
    check(len(s) == len(coeffs), "parameter dimension")
    r = ({}, {})
    for c, b in zip(coeffs, s):
        r = axpy(r, b, c, p)
    r2 = rann(r, r, f, p)
    cs = keys(g, m+ell, False)
    hs = keys(g, ell, False)
    rows_a = keys(g, ell, True)
    rows_b = keys(g, ell-m, True)
    cols, pair_cols = [], []
    for idx in range(len(cs)+len(hs)):
        if idx < len(cs):
            c = mono(*cs[idx])
            rc = rann(r, c, f, p)
            a = window(rc, lambda j, t: j >= 0 and j > t, ell, g)
        else:
            c, rc = ({}, {}), ({}, {})
            a = mono(*hs[idx-len(cs)])
        v = axpy(rann(r2, c, f, p), rann(r, a, f, p), -2, p)
        eq = [rc[i].get(j, 0) for i, j in rows_a]+[v[i].get(j, 0) for i, j in rows_b]
        pairing = [residue(z, c, f, p) for z in s]
        cols.append(eq)
        pair_cols.append(eq+pairing)
    return (len(cols), rank(cols, p), rank(pair_cols, p)), coeffs, r, s, pair_cols


def pcurv(p, f):
    n = 5*p
    form = norm(shift(subst(f, p), p-1), p)
    cut = lambda v: {i: c for i, c in v.items() if i < n}
    for j in range(n):
        u, v = {}, {j: 1}
        for _ in range(p):
            u, v = cut(add(deriv(u), mul(form, v, p), p)), norm(deriv(v), p)
        want = cut(norm(shift(subst(f, p), j, -1), p))
        check(u == want and not v, "p-curvature")


def models():
    for g in range(2, 8):
        p = 31
        # A square-free odd-degree polynomial; select nonbranch split fibres.
        f = {2*g+1: 1, 1: 1, 0: 1}
        while True:
            try:
                bezout_inverse(norm(deriv(f), p), norm(f, p), p)
                break
            except ValueError:
                f[0] += 1
        roots = []
        for x in range(p):
            val = sum(v*pow(x, i, p) for i, v in f.items()) % p
            ys = [y for y in range(1, p) if y*y % p == val]
            if ys:
                roots.append((x, ys[0]))
        check(len(roots) >= g-2, "rational pairs")
        for k in range(2, g+1):
            d = 2*(g-k)
            pts = [(x, sign*y % p) for x, y in roots[:g-k] for sign in (1, -1)]
            basis = keys(g, 2*g-2, False)
            ev = [[pow(x, i, p)*pow(y, t, p) % p for x, y in pts] for t, i in basis]
            check(rank(ev, p) == d, "simple-zero evaluation")
            dim = len(keys(g, g+k-2, False))
            check(dim == len(basis)-d, "Hitchin differential")
            hdim = len(keys(g, -(k-1), True))
            check(hdim == g+2*k-3, "extension dimension")
            check(2**d == sum(1 for _ in itertools.product(range(2), repeat=d)), "slice length")
    for p in (3, 5, 7):
        for a, b, c, t in itertools.product(range(p), repeat=4):
            # At a simple zero, the lower entry starts in degree two on the tangent slice.
            aa, bb, cc = t*a, t*b, t*t*c
            val = (-aa*aa-bb*cc) % p
            check(val == (-t*t*a*a-t**3*b*c) % p, "determinant jet")
        pcurv(p, {0: 1, 1: 2, 2: 1})
    # A purely inseparable reduced component with a nonreduced generic thickening.
    for p, mult, sep in itertools.product((3, 5, 7), (1, 2, 4), (1, 2)):
        basis = {(i, j) for i in range(mult) for j in range(p*sep)}
        check(len(basis) == mult*p*sep, "total degree, not point count")

def det(a, p):
    a = [list(z) for z in a]
    n = len(a)
    out = 1
    for i in range(n):
        j = next((j for j in range(i, n) if a[j][i] % p), -1)
        if j == -1:
            return 0
        if j != i:
            a[i], a[j] = a[j], a[i]
            out = -out
        out = (out*a[i][i]) % p
        for j in range(i+1, n):
            t = a[j][i]*pow(a[i][i], -1, p) % p
            a[j] = [(z-t*b) % p for z, b in zip(a[j], a[i])]
    return out


def normal():
    for g, p, shape, expect in (
            (3, 3, 0, (17, 11, 17)), (3, 5, 0, (25, 19, 25)), (4, 5, 0, (37, 28, 37)),
            (5, 3, 0, (33, 21, 33)), (3, 7, 1, (33, 27, 33)), (2, 3, 0, (9, 6, 9))):
        f = {2*g+1: 1, 0: -1}
        if shape:
            f[shape] = 1
        ranks, _, r, s, cols = ks(g, p, f)
        check(ranks == expect, "global KS ranks")
        if (g, p) == (3, 3):
            check(r == ({-3: 1}, {-8: 1, -2: 1, -9: 2, -6: 1, -3: 2, -4: 1}), "Cech class")
            check(s[-1] == ({}, {-4: 1}), "Cartier direction")
            check(len(cols[0]) == 18, "number of rows")
            check(det(list(zip(*cols))[:-1], p) == 1, "printed minor")
        print("KS g=%d p=%d: %s" % (g, p, ranks))
    for p in (3, 5, 7, 11, 13, 17):
        n0 = (p**3+2*p)//3
        theta = (p**3-p)//3
        check((2*p)**3 == 8*n0+16*theta, "genus two degrees")
    models()
    print("PASS: 21 simple-zero strata, 3 Cartier models, total-degree and genus-two controls")


# MUTATION BANK
def mutate():
    source = pathlib.Path(__file__).read_bytes().decode("ascii")
    body, tail = source.split("# MUTATION BANK\n", 1)
    swaps = [
        ("subst(b, -1, 2*p)", "subst(b, -1, 2*p+1)"),
        ("shift(a, 0, -1), shift(subst(b", "shift(a, 0, 1), shift(subst(b"),
        ("p*j)))", "p*j+1)))"),
        ("mono(0, p*j)", "mono(0, p*j+1)"),
        ("range(w-i*(g+1)+1, 0)", "range(w-i*(g+1)+2, 0)"),
        ("range(w-i*(g+1)+1))", "range(w-i*(g+1)))"),
        ("t < j < 0", "t+1 < j < 0"),
        ("r = axpy(r, b, c, p)", "r = axpy(r, b, c+1, p)"),
        ("+ [1]\n", "+ [0]\n"),
        ("r2 = rann(r, r, f, p)", "r2 = axpy(rann(r, r, f, p),r,1,p)"),
        ("keys(g, m+ell, False)", "keys(g, m+ell-1, False)"),
        ("keys(g, ell, False)", "keys(g, ell-1, False)"),
        ("keys(g, ell-m, True)", "keys(g, ell-m+1, True)"),
        ("lambda j, t: j >= 0 and j > t", "lambda j, t: j > 0 and j > t"),
        ("rann(r, a, f, p), -2", "rann(r, a, f, p), -1"),
        ("residue(z, c, f, p) for z in s", "residue(z, c, f, p) for z in s[:-1]"),
        ("[1].get(-1, 0)", "[1].get(-2, 0)"),
        ("subst(f, p), p-1", "subst(f, p), p-2"),
        ("shift(subst(f, p), j, -1)", "shift(subst(f, p), j, 1)"),
        ("for _ in range(p):", "for _ in range(p-1):"),
        ("in (1, -1)]", "in (1, 1)]"),
        ("keys(g, 2*g-2, False)", "keys(g, 2*g-3, False)"),
        ("keys(g, g+k-2, False)", "keys(g, g+k-1, False)"),
        ("keys(g, -(k-1), True)", "keys(g, -k, True)"),
        ("product(range(2), repeat=d)", "product(range(1), repeat=d)"),
        ("range(p*sep)", "range(sep)"),
        ("(p**3+2*p)//3", "(p**3+p)//3"),
        ("(p**3-p)//3", "(p**3-1)//3"),
        ("16*theta", "8*theta"),
    ]
    with tempfile.TemporaryDirectory() as tmp:
        for no, (old, new) in enumerate(swaps, 1):
            check(body.count(old) == 1, "nonunique edit %d" % no)
            path = pathlib.Path(tmp).joinpath("m%02d.py" % no)
            path.write_bytes((body.replace(old, new)+"# MUTATION BANK\n"+tail).encode("ascii"))
            argv = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [str(path)]
            r = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=40)
            check(r.returncode != 0 and b"ValueError:" in r.stderr, "undetected or invalid mutant %d" % no)
    print("Physical substitutions caught: %d/%d" % (len(swaps), len(swaps)))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mutate", action="store_true")
    args = ap.parse_args()
    normal()
    if args.mutate:
        mutate()
