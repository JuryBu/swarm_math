"""Independent finite tests. Formal arbitrary-field conclusions require the arguments in the report."""
import hashlib
import itertools
import os
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def same(x, y, label):
    if x != y:
        raise Mismatch(label)


def bits(v):
    while v:
        b = v & -v
        yield b.bit_length() - 1
        v ^= b


def reduce_row(x, piv):
    for j in sorted(piv, reverse=True):
        if (x >> j) & 1:
            x ^= piv[j]
    return x


def echelon(rows):
    piv = {}
    for row in rows:
        r = reduce_row(row, piv)
        if r:
            piv[r.bit_length() - 1] = r
    return piv


def artin(d, n, a=0):
    mons = [(i, k-i) for k in range(d+1) for i in range(k+1)]
    index = dict(zip(mons, range(len(mons))))
    size = len(mons)

    def tr(poly, u, v):
        result = 0
        for i, j in poly:
            if (i+u, j+v) in index:
                result ^= 1 << index[i+u, j+v]
        return result

    f = [(3, 0), (0, n)] + ([(0, 6)] if a else [])
    g = [(2, 1), (1, 2)]
    piv = echelon(tr(h, i, j) for h in (f, g) for i, j in mons)
    free = [mon for i, mon in enumerate(mons) if i not in piv]

    def normal(poly, u=0, v=0):
        return reduce_row(tr(poly, u, v), piv)

    def columns(i, j):
        return normal([(2, 0)], i, j) ^ (normal([(0, 2)], i, j) << size)

    def column_t(i, j):
        return normal([(0, 4)], i, j) ^ (normal([(2, 0)], i, j) << size)

    derivs = echelon(h(i, j) for h in (columns, column_t) for i, j in mons)
    xy = echelon(normal([q], 1, 0) ^ (normal([q], 0, 1) << size) for q in free)
    basis = [(0, j) for j in range(7)] + [(1, j) for j in range(3)] + [(2, 0)]
    if n == 5 and d >= 7:
        same(len(echelon(normal([q]) for q in basis)), 11, "displayed basis")
        same(bool(normal([(0, 6)])), True, "socle generator not zero")
        same(normal([(0, 6)], 1, 0) | normal([(0, 6)], 0, 1), 0, "socle annihilated")
        named = [columns(0, j) for j in range(5)] + [column_t(0, j) for j in range(3)]
        same(len(echelon(named)), 8, "Jacobian proposed basis")
    return len(free), 2*len(free)-len(derivs), len(free)-len(xy)


def algebra():
    for a in (0, 1):
        dims = [artin(k, 5, a)[0] for k in range(10)]
        hf = [dims[0]] + [v-u for u, v in zip(dims, dims[1:])]
        same(hf, [1, 2, 3, 2, 1, 1, 1, 0, 0, 0], "Hilbert via ranks modulo m powers")
        same(artin(9, 5, a), (11, 14, 1), "length tau socle")
    same(artin(9, 6)[0], 12, "four jet competitor")


def cmul(a, b):
    c = 0
    while b:
        if b & 1:
            c ^= a
        b >>= 1
        a <<= 1
        if a & 16:
            a ^= 19
    return c


F = tuple(range(16))
FM = [[cmul(a, b) for b in F] for a in F]
K = tuple(t for t in F if FM[FM[t][t]][FM[t][t]] == t)


def mul(x, y):
    return FM[x][y]


def cv(a, b):
    return next(t for t in F if mul(t, b) == a)


def add(*ps):
    out = {}
    for p in ps:
        for j, v in p.items():
            out[j] = out.get(j, 0) ^ v
    return {j: v for j, v in out.items() if v}


def prod(a, b, lim=24):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            if i+j <= lim:
                out[i+j] = out.get(i+j, 0) ^ mul(x, y)
    return add(out)


def pw(p, n):
    out = {0: 1}
    for unused in range(n):
        out = prod(out, p)
    return out


def scale(p, c):
    return prod({0: c}, p)


def fun(x, y, a, b):
    return add(pw(x, 3), pw(y, 5), scale(pw(y, 6), a), scale(pw(y, 8), b))


def branch_ratio(numer, denom, upto):
    order = min(denom)
    rem = dict(numer)
    co = {}
    for k in range(upto+1):
        v = cv(rem.get(order+k, 0), denom[order])
        if v:
            co[k] = v
            rem = add(rem, prod({k: v}, denom))
    same(all(j > order+upto for j in rem), True, "series division residual")
    return co


def branches():
    same(K, (0, 1, 6, 7), "finite field arithmetic")
    one = {0: 1}
    t = {1: 1}
    cases = 0
    for a, b, c, d in itertools.product(K, repeat=4):
        s = a ^ c
        ratios = []
        for x, y in ((t, {}), ({}, t), (t, t)):
            Y = add(y, scale(prod(y, add(x, y)), s))
            f0 = fun(x, y, c, d)
            r = branch_ratio(fun(x, Y, a, b), f0, 12)
            same((r.get(0), r.get(1, 0)), (1, 0), "unit derivative compatibility")
            ratios.append(r)
        same(ratios[0], one, "x axis unchanged")
        h1, h2 = [{j-2: v for j, v in r.items() if j >= 2} for r in ratios[1:]]
        for i, (x, y) in enumerate(((t, {}), ({}, t), (t, t))):
            h = add(one, prod(prod(y, add(x, y)), h1), prod(prod(x, y), h2))
            if not y:
                h = one
            same(h, ratios[i], "explicit lift on branches")
        for x, y in ((t, {1: 6, 2: 1}), ({1: 7, 3: 1}, t)):
            Y = add(y, scale(prod(y, add(x, y)), s))
            u = prod(add(one, scale(add(x, y), s)), add(one, scale(y, s)))
            old = prod(prod(x, y), add(x, y))
            new = prod(prod(x, Y), add(x, Y))
            same(new, prod(old, u), "second row ambient identity")
        cases += 1
    return cases


def quadratic():
    # Work in (F[y]/y^6)[z]/(z^2+A*z+B,z*y^4), with B of order two.
    # For z'=U*z+T compute z'^2+A'*z'+B' in the original module.
    cases = 0
    for a2, a3, b3, b4, b5 in itertools.product(K, repeat=5):
        A = add({2: a2, 3: a3})
        B = add({2: 1, 3: b3, 4: b4, 5: b5})
        if a2:
            v = cv(a3, a2)
            b4a = b4 ^ mul(v, v)
            b5a = b5 ^ mul(b3, mul(v, v))
            s = next(i for i in F if mul(i, i) ^ mul(a2, i) == b4a)
            t = cv(b5a, a2)
        elif a3 or b3:
            root = next(i for i in F if mul(i, i) == b4)
            v = next(i for i in F if mul(b3, mul(i, i)) ^ mul(a3, i ^ root) == b5)
            s, t = v ^ root, 0
        else:
            v, t = 0, 0
            s = next(i for i in F if mul(i, i) == b4)
        U, T = add({0: 1, 1: v}), add({2: s, 3: t})
        aa = {i: x for i, x in prod(A, U).items() if i < 4}
        bb = add(prod(pw(U, 2), B), prod(aa, T), pw(T, 2))
        bb = {i: x for i, x in bb.items() if i < 6}
        expected = add({2: 1, 3: b3, 5: b5 if not (a2 or a3 or b3) else 0})
        same(bb, expected, "hard quadratic constants")
        same(aa, add({2: a2, 3: 0 if a2 else a3}), "hard quadratic z coefficient")
        r0 = add(prod(pw(U, 2), B), pw(T, 2), prod(aa, T), bb)
        r1 = add(prod(pw(U, 2), A), prod(aa, U))
        same(([i for i in r0 if i < 6], [i for i in r1 if i < 4]), ([], []), "quotient substitution")
        cases += 1
    # c<=3: the odd coefficient m+1 need not vanish to kill the m+2 coefficient.
    for c in (1, 2, 3):
        for m in range(2, 12-2*c):
            for a, b in itertools.product(K, repeat=2):
                B = add({m: 1, m+1: a, m+2: b})
                v = next(t for t in F if mul(t, t) == b)
                bnew = prod(pw(add({0: 1, 1: v}), 2), B)
                same(all(i <= m+1 or i >= m+c for i in bnew), True, "short c cutoff")
    return cases


def pencil():
    # Independent discriminant test against simultaneous vanishing of both partials.
    points = [(1, t) for t in K] + [(0, 1)]
    cs = list(itertools.product(range(2), repeat=4))
    n = 0
    for h, k in itertools.product(cs, repeat=2):
        if not any(h) or not any(k) or h == k:
            continue
        repeated = False
        for u, v in points:
            a, b, c, d = [mul(u, hi) ^ mul(v, ki) for hi, ki in zip(h, k)]
            disc = mul(a, d) ^ mul(b, c)
            found = any(mul(a, mul(x, x)) == mul(c, mul(y, y))
                        and mul(b, mul(x, x)) == mul(d, mul(y, y)) for x, y in points)
            same(found, not disc, "characteristic two homogeneous discriminant")
            repeated = repeated or found
        same(repeated, True, "binary cubic pencil has repeated member")
        n += 1
    return n


def conv(p, q, mod, n):
    out = [0]*n
    for i, a in enumerate(p[:n]):
        if a:
            for j, b in enumerate(q[:n-i]):
                out[i+j] = (out[i+j]+a*b) % mod
    return out


def companion(p, lam, a, b, n):
    L = [0]*n
    L[0], L[p], L[p+1], L[2*p] = lam, a, 1, b
    sq = conv(L, L, p, n)
    sq[0] = (1+sq[0]) % p
    return [0]*4 + sq[:n-4]


def odd_cases():
    cnt = 0
    for p, lam in ((3, 1), (5, 1), (5, 2), (13, 5)):
        n = 2*p+13
        for a, b, c, d in itertools.product((0, 1, 2), repeat=4):
            S, T = (companion(p, lam, i, j, n) for i, j in ((a, b), (c, d)))
            m, k = (next(i for i, x in enumerate(h) if x) for h in (S, T))
            res = (1+lam*lam) % p == 0
            same(m, p+5-int(a != 0) if res else 4, "resonant valuation")
            if m != k:
                continue
            rho = (c*pow(a, -1, p)) % p if res and a else 1
            S = [x*pow(rho, i, p) % p for i, x in enumerate(S)]
            v = [rho*rho % p]
            same((v[0]*v[0]*T[k]) % p, S[k], "leading square root")
            inv = pow(2*v[0]*T[k], -1, p)
            for j in range(1, n-k):
                coeff = conv(conv(v, v, p, j+1), T[k:], p, j+1)[j]
                v.append((S[k+j]-coeff)*inv % p)
            same(conv(conv(v, v, p, n), T, p, n), S, "odd square root identity")
            same((2*(v[0]-rho*rho)) % p, 0, "mixed coefficient modulo zy^3")
            cnt += 1
    return cnt


def even_cases():
    t = {1: 1}
    n = 0
    for lam, a, b, c, d in itertools.product(K, repeat=5):
        if not lam:
            continue
        def root(i, j):
            return prod(pw(t, 2), add({0: 1 ^ lam, 2: i, 3: 1, 4: j}))
        h, k = root(a, b), root(c, d)
        ordh = min(pw(h, 2))
        same(ordh, (8 if a else 10) if lam == 1 else 4, "even H order")
        if min(h) != min(k):
            continue
        v = branch_ratio(h, k, 8)
        same(min(v), 0, "even root quotient unit")
        dh = add(pw(h, 2), prod(pw(k, 2), pw(v, 2)))
        same(all(i > ordh+8 for i in dh), True, "even root quotient")
        n += 1
    return n


def straightening():
    # Independent homogeneous substitutions in F2[x,y], represented by sets of monomials.
    def bm(a, b):
        r = set()
        for i, j in a:
            for u, v in b:
                m = (i+u, j+v)
                r.symmetric_difference_update({m})
        return r

    def bp(p, n):
        val = {(0, 0)}
        for k in range(n):
            val = bm(val, p)
        return val

    x, y = {(1, 0)}, {(0, 1)}
    g = {(2, 1), (1, 2)}
    n = 0
    for k in range(4, 10):
        for i in range(k+1):
            j = k-i
            A = {(i, j-2)} if j >= 2 else set()
            B = set() if j >= 2 else {(i-2, j)}
            X, Y = x ^ A, y ^ B
            val = bm(bm(X, Y), X ^ Y) ^ bm(bp(X, i), bp(Y, j)) ^ g
            same(all(u+v > k for u, v in val), True, "straightening leading error")
            if k >= 6:
                df = bp(X, 3) ^ bp(Y, 5) ^ bp(x, 3) ^ bp(y, 5)
                same(all(u+v >= 6 for u, v in df), True, "first row respects five jet")
            n += 1
    return n


def other_quadratics():
    # Monic Weierstrass with a pure second generator y^d, d<=5.
    for a2, a3, b3, b4 in itertools.product(K, repeat=4):
        A, B = add({2: a2, 3: a3}), add({3: b3, 4: b4})
        if A:
            i = min(A)
            h = branch_ratio({i: 1}, A, 4)
            A, B = prod(A, h), prod(B, pw(h, 2))
            same({i: 1}, {j: v for j, v in A.items() if j < 5}, "primitive A normalization")
        w, b = A.get(2, 0), B.get(4, 0)
        s = next(z for z in F if mul(z, z) ^ mul(w, z) == b)
        T = add({2: s})
        B = add(B, prod(A, T), pw(T, 2))
        same(all(j == 3 or j >= 5 for j in B), True, "d at most five")
    # c=4,m=3: build Y of unit leading coefficient satisfying Y^3=B mod y^7.
    for b4, b5, b6 in itertools.product(K, repeat=3):
        B = add({3: 1, 4: b4, 5: b5, 6: b6})
        Y = {1: 1}
        for j in range(4, 7):
            diff = pw(Y, 3).get(j, 0) ^ B.get(j, 0)
            Y = add(Y, {j-2: diff})
        same({i: v for i, v in pw(Y, 3).items() if i < 7}, B, "cubic-root change of base")
    # Colength read from ranks of all multiples in a plain two-variable jet algebra over F2.
    for c in range(1, 5):
        for m in range(2, 12-2*c):
            bound = 12
            ix = {(i, n-i): n*(n+1)//2+i for n in range(bound) for i in range(n+1)}
            for h in ([], [(1, 2)], [(1, 3)]):
                pol = [[(2, 0), (0, m)]+h, [(1, c)]]
                rows = []
                for f, (i, j) in itertools.product(pol, ix):
                    row = 0
                    for u, v in f:
                        if (i+u, j+v) in ix:
                            row ^= 1 << ix[i+u, j+v]
                    rows.append(row)
                same(len(ix)-len(echelon(rows)), 2*c+m, "determinant length via plain ranks")
    return 256+64


def verify():
    algebra()
    B, Q, P = branches(), quadratic(), pencil()
    O, E = odd_cases(), even_cases()
    S, W = straightening(), other_quadratics()
    return "PASS length=11 HF=1,2,3,2,1,1,1 tau=14 socle=1 alternate=12 B=%d Q=%d P=%d O=%d E=%d S=%d W=%d" % (
        B, Q, P, O, E, S, W)


# Each marker denotes a unique whole source line, outside this table.
# For a physical mutant to count, it must reach a mathematical discrepancy (exit 31).
MUT = [
    ("g = [(2, 1), (1, 2)]", "g = [(2, 1), (2, 1)]"),
    ("f = [(3, 0), (0, n)]", "f = [(2, 0), (0, n)]"),
    ("return normal([(2, 0)], i, j)", "return normal([(1, 0)], i, j)"),
    ("return normal([(0, 4)], i, j)", "return normal([(0, 3)], i, j)"),
    ("[(1, j) for j in range(3)] + [(2, 0)]", "[(1, j) for j in range(3)] + [(1, 1)]"),
    ("s = a ^ c", "s = a"),
    ("scale(pw(y, 6), a)", "scale(pw(y, 7), a)"),
    ("Y = add(y, scale(prod(y, add(x, y)), s))", "Y = add(y, scale(prod(x, add(x, y)), s))"),
    ("add(one, scale(y, s)))", "add(one, scale(x, s)))"),
    ("prod(prod(x, y), h2)", "prod(prod(y, y), h2)"),
    ("v = cv(a3, a2)", "v = cv(a3, 1)"),
    ("b4a = b4 ^ mul(v, v)", "b4a = b4"),
    ("b5a = b5 ^ mul(b3, mul(v, v))", "b5a = b5"),
    ("t = cv(b5a, a2)", "t = b5a"),
    ("s, t = v ^ root, 0", "s, t = root, 0"),
    ("bb = add(prod(pw(U, 2), B), prod(aa, T), pw(T, 2))", "bb = add(prod(pw(U, 2), B), pw(T, 2))"),
    ("disc = mul(a, d) ^ mul(b, c)", "disc = mul(a, c) ^ mul(b, d)"),
    ("L[0], L[p], L[p+1], L[2*p]", "L[0], L[p+1], L[p], L[2*p]"),
    ("return [0]*4 + sq[:n-4]", "return [0]*3 + sq[:n-3]"),
    ("rho = (c*pow(a, -1, p))", "rho = (a*pow(c, -1, p))"),
    ("v = [rho*rho % p]", "v = [rho % p]"),
    ("inv = pow(2*v[0]*T[k], -1, p)", "inv = pow(v[0]*T[k], -1, p)"),
    ("A = {(i, j-2)} if j >= 2", "A = {(i, j-1)} if j >= 2"),
    ("B = set() if j >= 2 else {(i-2, j)}", "B = set() if j >= 2 else {(i-1, j)}"),
    ("Y = add(Y, {j-2: diff})", "Y = add(Y, {j-1: diff})"),
    ("pol = [[(2, 0), (0, m)]+h", "pol = [[(2, 0), (0, m+1)]+h"),
    ("2: i, 3: 1, 4: j", "2: 1, 3: i, 4: j"),
]


def modes():
    return (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)


def child(path, flags, mode):
    env = os.environ.copy()
    env["R26_CHILD_MODE"] = ",".join(str(n) for n in mode)
    return subprocess.run([sys.executable]+flags+[path, "--child"], env=env,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=120)


def mutate():
    mode = modes()
    flags = (["-B"] if mode[0] else []) + (["-S"] if mode[1] else []) + ["-O"]*mode[2]
    with open(__file__, "rb") as f:
        source = f.read().decode("ascii")
    head, sep, rest = source.partition("# Each marker denotes")
    same(bool(sep), True, "mutation boundary")
    labels = []
    with tempfile.TemporaryDirectory(prefix="r26_eb135003_") as tmp:
        for i, (old, new) in enumerate(MUT):
            lines = head.splitlines(True)
            idx = [j for j, line in enumerate(lines) if old in line]
            # The substitution Y is repeated in two independent tests. Mutate its first use only.
            same(len(idx), 2 if old.startswith("Y = add(y,") else 1, "mutation site: "+old)
            j = idx[0]
            lines[j] = lines[j].replace(old, new, 1)
            alt = "".join(lines)+sep+rest
            same(sum(u != v for u, v in zip(source.splitlines(), alt.splitlines())), 1, "one physical line")
            path = os.path.join(tmp, "mut_%02d.py" % i)
            with open(path, "wb") as f:
                f.write(alt.encode("ascii"))
            run = child(path, flags, mode)
            if run.returncode != 31 or run.stderr or not run.stdout.startswith(b"MATH_MISMATCH "):
                raise RuntimeError("mutant %d failed gate: %r %r" % (i+1, run.stdout, run.stderr))
            labels.append(run.stdout)
    return "MUTANTS %d/%d physical math mismatches; receipts=%s" % (
        len(labels), len(MUT), hashlib.sha256(b"".join(labels)).hexdigest())


def main():
    if sys.argv[1:] == ["--child"]:
        expected = tuple(map(int, os.environ["R26_CHILD_MODE"].split(",")))
        if modes() != expected:
            raise RuntimeError("child flags lost")
    elif sys.argv[1:] not in ([], ["--mutate"]):
        raise SystemExit("use no option, or --mutate")
    try:
        print(verify())
    except Mismatch as e:
        print("MATH_MISMATCH "+str(e))
        return 31
    if sys.argv[1:] == ["--mutate"]:
        print(mutate())
    return 0


if __name__ == "__main__":
    sys.exit(main())
