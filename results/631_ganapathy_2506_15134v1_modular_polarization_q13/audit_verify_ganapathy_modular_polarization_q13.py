"""Offline arithmetic witnesses. All polynomial identities use formal coefficients unless marked point tests."""
import sys

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

from functools import lru_cache
from itertools import permutations, product
from math import comb
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory


class Failed(Exception):
    pass


def need(ok, label):
    if not ok:
        raise Failed(label)


def fold(items, p):
    out = {}
    for key, value in items:
        out[key] = (out.get(key, 0) + value) % p
    return {k: v for k, v in out.items() if v}


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def multiply(f, h, p):
    return fold(((plus(a, b), x * y) for a, x in f.items() for b, y in h.items()), p)


def power(f, e, m, p):
    result = {(0,) * m: 1}
    for _ in range(e):
        result = multiply(result, f, p)
    return result


def elementary(m, j):
    return {e: 1 for e in product((0, 1), repeat=m) if sum(e) == j}


@lru_cache(None)
def normal(e, m, p):
    # Last slot in each key is the exponent of the distinguished variable.
    state = {(0,) * (m + 1): 1}
    for _ in range(e):
        terms = []
        for key, c in state.items():
            z, d = key[:-1], key[-1] + 1
            if d < m:
                terms.append((z + (d,), c))
            else:
                for j in range(1, m + 1):
                    zz = list(z)
                    zz[j - 1] += 1
                    sign = (-1) ** (j + 1)
                    terms.append((tuple(zz) + (m - j,), sign * c))
        state = fold(terms, p)
    return state


def unit(m, i, d):
    return tuple(d if h == i else 0 for h in range(m))


def specialize(m, p, idx, form):
    out = []
    for key, c in form.items():
        mon = {unit(m, idx, key[-1]): c}
        for j, e in enumerate(key[:-1], 1):
            mon = multiply(mon, power(elementary(m, j), e, m, p), p)
        out.extend(mon.items())
    return fold(out, p)


def normal_many(exps, m, p, order):
    state = {((0,) * m, (0,) * m): 1}
    for i in order:
        data = normal(exps[i], m, p)
        out = []
        for (z, b), c in state.items():
            for key, v in data.items():
                zz = plus(z, key[:-1])
                last = plus(b, unit(m, i, key[-1]))
                out.append(((zz, last), c * v))
        state = fold(out, p)
    return state


def rotate(v):
    return v[-1:] + v[:-1]


def check_normal():
    single = multi = 0
    for m, p in ((1, 2), (2, 2), (2, 3), (3, 2), (3, 3), (3, 5)):
        for e, i in product(range(9), range(m)):
            f = normal(e, m, p)
            need(all(k[-1] < m and sum((j + 1) * x for j, x in enumerate(k[:-1])) + k[-1] == e
                     for k in f), "remainder-degree")
            want = {unit(m, i, e): 1}
            need(specialize(m, p, i, f) == want, "specialization")
            single += 1
        for e in product(range(m + 2), repeat=m):
            r = normal_many(e, m, p, range(m))
            rev = normal_many(e, m, p, reversed(range(m)))
            need(r == rev, "independent-order")
            rr = normal_many(rotate(e), m, p, range(m))
            need(rr == {(z, rotate(b)): v for (z, b), v in r.items()}, "permutation-normal")
            need(all(max(b) < m for z, b in r), "tensor-basis")
            if max(e) < m:
                need(r == {((0,) * m, e): 1}, "normal-identity")
            terms = []
            for (z, b), coeff in r.items():
                term = {b: coeff}
                for j, d in enumerate(z, 1):
                    term = multiply(term, power(elementary(m, j), d, m, p), p)
                terms.extend(term.items())
            need(fold(terms, p) == {e: 1}, "multi-specialization")
            multi += 1
    return single, multi


def zslice(exps, ell, p):
    # Binomial theorem before invoking any Frobenius simplification.
    found = {}
    for k in product(*(range(min(e, ell) + 1) for e in exps)):
        if sum(k) != ell:
            continue
        value = 1
        for e, d in zip(exps, k):
            value *= comb(e, d)
        if value % p:
            y = tuple(e - d for e, d in zip(exps, k))
            found[y, k] = value % p
    return found


def check_split():
    count = 0
    for p, q in ((2, 2), (2, 4), (2, 8), (3, 3), (3, 9), (5, 5)):
        for m in (1, 2, 3):
            for a in product(range(2), repeat=m):
                for b in product(range(min(3, q)), repeat=m):
                    ell = sum(b)
                    if ell >= q:
                        continue
                    big = tuple(q * i + j for i, j in zip(a, b))
                    expect = tuple(q * i for i in a)
                    need(zslice(big, ell, p) == {(expect, b): 1}, "split")
                    count += 1
    need(len(zslice((2, 2), 2, 2)) == 2, "strict-bound")
    return count


def next_q(p, r, m):
    q = 1
    cap = r * m * (m - 1)
    while q <= cap:
        q *= p
    return q


def lift_index(m, p):
    t = 1
    while m % (p * t) == 0:
        t *= p
    return t, (m // t) % p


def check_lift():
    count = 0
    for p, r, m in product((2, 3, 5, 7), range(4), range(1, 41)):
        q = next_q(p, r, m)
        cap = r * (m * m - m)
        need(q > cap and (q == 1 or q // p <= cap), "minimal-q")
        t, u = lift_index(m, p)
        first = next(i for i in range(1, m + 1) if comb(m, i) % p)
        need(t == first and u == comb(m, first) % p, "orbit-lift")
        need(u and u * pow(u, p - 2, p) % p == 1, "unit")
        count += 1
    return count


def matmul(a, b):
    w, x, y, z = a
    h, i, j, k = b
    return tuple(v % 3 for v in (w*h + x*j, w*i + x*k, y*h + z*j, y*i + z*k))


def inverse(g):
    a, b, c, d = g
    det = (a*d - b*c) % 3
    return tuple(t * pow(det, 1, 3) % 3 for t in (d, -b, -c, a))


def act(g, ell):
    a, b, c, d = inverse(g)
    x, y = ell
    return (x*a + y*c) % 3, (x*b + y*d) % 3


def check_dual():
    group = [g for g in product(range(3), repeat=4) if (g[0]*g[3] - g[1]*g[2]) % 3]
    count = 0
    for g, h in product(group, repeat=2):
        gh = matmul(g, h)
        need(matmul(g, inverse(g)) == (1, 0, 0, 1), "inverse")
        for ell in ((1, 0), (0, 1)):
            need(act(gh, ell) == act(g, act(h, ell)), "dual-regular-cover")
            a, b = act(g, ell)
            need(((a*g[0]+b*g[2]) % 3, (a*g[1]+b*g[3]) % 3) == ell, "dual-pairing")
            count += 1
    return count


def binarymul(a, b):
    # Arithmetic of F_2[s], integral domain inside the imperfect F_2(s).
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def binarypow(a, n):
    x = 1
    for _ in range(n):
        x = binarymul(x, a)
    return x


def vandermonde():
    grid = (0, 1, 2, 3)
    det = 0
    for pi in permutations(range(4)):
        val = 1
        for a, j in zip(grid, pi):
            val = binarymul(val, binarypow(a, j))
        det ^= val
    want = 1
    for i in range(4):
        for j in range(i):
            want = binarymul(want, grid[i] ^ grid[j])
    need(det != 0 and det == want and det == 20, "vandermonde")
    # Do not extract square roots of s. This projection includes the coefficient s.
    need(binarymul(2, binarypow(2, 2)) == 8, "imperfect-scalar")
    terms = {i for i in range(5) if comb(4, i) % 3}
    need(terms == {0, 1, 3, 4} and (2*3, 2*1+4) == (6, 6), "tame-example")
    return det


def digits(x, n, p):
    out = []
    for _ in range(n):
        out.append(x % p)
        x //= p
    return out


def number(v, p):
    r = 0
    for x in reversed(v):
        r = r * p + x % p
    return r


def field(p, modulus):
    n = len(modulus)
    size = p ** n
    vec = [digits(i, n, p) for i in range(size)]
    add, mul = [], []
    for a in vec:
        row, prodrow = [], []
        for b in vec:
            row.append(number([i + j for i, j in zip(a, b)], p))
            c = [0] * (2*n - 1)
            for i, x in enumerate(a):
                for j, y in enumerate(b):
                    c[i+j] += x * y
            for i in reversed(range(n, len(c))):
                for j, v in enumerate(modulus):
                    c[i-n+j] -= c[i] * v
            prodrow.append(number(c[:n], p))
        add.append(row)
        mul.append(prodrow)
    return add, mul


def fpow(a, e, mul):
    v = 1
    for _ in range(e):
        v = mul[v][a]
    return v


def check_fields():
    counts = []
    for p, q, mod in ((2, 2, (1, 1)), (3, 3, (1, 0)), (2, 4, (1, 1, 0, 0)), (5, 5, (2, 0))):
        add, mul = field(p, mod)
        n = len(mul)
        need(n == q*q and all(len(set(row)) == n for row in mul[1:]), "extension-field")
        sub = [a for a in range(n) if fpow(a, q, mul) == a]
        need(len(sub) == q, "scalar-field")
        u = next(i for i in range(n) if i not in sub)
        v = add[u][1]
        lam = {add[a][mul[b][u]]: a for a, b in product(sub, repeat=2)}
        need(len(lam) == n and lam[1] == 1, "coordinate-projection")
        need(all(lam[add[x][y]] == add[lam[x]][lam[y]] for x, y in product(range(n), repeat=2)), "linear")
        need(all(lam[mul[a][x]] == mul[a][lam[x]] for a in sub for x in range(n)), "linear-scalars")
        for a, b in product(sub, repeat=2):
            if a or b:
                need(add[a][mul[b][u]] != 0 and add[a][mul[b][v]] != 0, "substitution-orbits")
        inv = [fpow(x, q*q - 2, mul) for x in range(n)]
        f = [[lam[mul[inv[x]][y]] for y in range(n)] for x in range(n)]
        need(f[1][v] == add[f[1][u]][1], "difference-one")
        for i in range(5):
            need(fpow(f[1][u], p**i, mul) != fpow(f[1][v], p**i, mul), "frobenius-distinct")
        for g in range(1, n):
            need(fpow(g, n-1, mul) == 1, "constant-group")
            for x, y in product(range(n), repeat=2):
                need(f[mul[g][x]][mul[g][y]] == f[x][y], "diagonal-invariance")
        counts.append((q, (n-1)*n*n))
    return counts


def swap_rows(e):
    return tuple(e[i ^ 1] for i in range(len(e)))


def recon(f, n, calls):
    # Complete induction on the regular module for C_2, not just tests of its isolated steps.
    calls[n] += 1
    p, q = 2, 4
    need(all(f.get(swap_rows(e), 0) == c for e, c in f.items()), "diagonal-symmetry")
    need(all(all(i % q == 0 for i in e[:-2]) for e in f), "prefix-divisibility")
    if n == 1:
        return f
    pieces = {}
    for e, c in f.items():
        for (z, b), w in normal_many(e[-2:], 2, p, range(2)).items():
            pieces.setdefault((z, sum(b)), []).append((e[:-2] + b, w*c))
    builds = []
    for (z, ell), terms in pieces.items():
        h = fold(terms, p)
        if not h:
            continue
        glued = fold(((e[:-4] + plus(e[-4:-2], e[-2:]), c) for e, c in h.items()), p)
        old = recon(glued, n-1, calls)
        sep = []
        for e, c in old.items():
            for (a, b), v in zslice(e[-2:], ell, p).items():
                sep.append((e[:-2] + a + b, c*v))
        got = fold(sep, p)
        need(got == h, "full-unglue")
        for j, d in enumerate(z, 1):
            sym = power(elementary(2, j), d, 2, p)
            pad = {(0,) * (2*n-2) + b: v for b, v in sym.items()}
            got = multiply(got, pad, p)
        builds.extend(got.items())
    out = fold(builds, p)
    need(out == f, "full-reconstruction")
    return out


def reconstruction():
    calls = [0, 0, 0, 0]
    for n in (2, 3):
        for a, b in product(((4, 0), (0, 0), (8, 4)), ((0, 0), (2, 0), (2, 1), (3, 5))):
            e = ((0, 4) if n == 3 else ()) + a + b
            f = {e: 1, swap_rows(e): 1}
            recon(f, n, calls)
    return tuple(calls[1:])


def checks():
    sig = [check_lift(), check_split(), check_normal(), check_dual(),
           vandermonde(), check_fields(), reconstruction()]
    return repr(sig)


# Each entry replaces exactly one full source line. Crashes are never counted as mathematical kills.
EDITS = [
    ("cap = r * m * (m - 1)", "cap = r * (m - 1)"),
    ("while q <= cap:", "while q < cap:"),
    ("q *= p", "q *= p*p"),
    ("t *= p", "t += 1"),
    ("return t, (m // t) % p", "return t, m % p"),
    ("if sum(k) != ell:", "if sum(k) == ell:"),
    ("value *= comb(e, d)", "value *= 1"),
    ("y = tuple(e - d for e, d in zip(exps, k))", "y = tuple(e for e, d in zip(exps, k))"),
    ("found[y, k] = value % p", "found[k, y] = value % p"),
    ("big = tuple(q * i + j for i, j in zip(a, b))", "big = tuple(i + j for i, j in zip(a, b))"),
    ("z, d = key[:-1], key[-1] + 1", "z, d = key[:-1], key[-1]"),
    ("if d < m:", "if d <= m:"),
    ("for j in range(1, m + 1):", "for j in range(1, m):"),
    ("zz[j - 1] += 1", "zz[j - 1] += 2"),
    ("sign = (-1) ** (j + 1)", "sign = 1"),
    ("terms.append((tuple(zz) + (m - j,), sign * c))", "terms.append((tuple(zz) + (j - 1,), sign * c))"),
    ("if sum(e) == j}", "if sum(e) != j}"),
    ("mon = {unit(m, idx, key[-1]): c}", "mon = {unit(m, idx, 0): c}"),
    ("zz = plus(z, key[:-1])", "zz = plus(z, key[:-1][::-1])"),
    ("last = plus(b, unit(m, i, key[-1]))", "last = plus(b, unit(m, 0, key[-1]))"),
    ("det = (a*d - b*c) % 3", "det = (a*d + b*c) % 3"),
    ("for t in (d, -b, -c, a))", "for t in (d, b, c, a))"),
    ("return (x*a + y*c) % 3, (x*b + y*d) % 3", "return (x*a + y*b) % 3, (x*c + y*d) % 3"),
    ("a <<= 1", "a <<= 2"),
    ("out ^= a", "out += a"),
    ("det ^= val", "det |= val"),
    ("if comb(4, i) % 3}", "if comb(4, i) % 2}"),
    ("r = r * p + x % p", "r = r + x % p"),
    ("c[i+j] += x * y", "c[i+j] += x + y"),
    ("c[i-n+j] -= c[i] * v", "c[i-n+j] += c[i] * v"),
    ("v = mul[v][a]", "v = mul[v][v]"),
    ("v = add[u][1]", "v = u"),
    ("lam = {add[a][mul[b][u]]: a", "lam = {add[a][mul[b][u]]: b"),
    ("e[:-4] + plus(e[-4:-2], e[-2:])", "e[:-4] + e[-2:]"),
    ("e[:-2] + a + b, c*v", "e[:-2] + b + a, c*v"),
    ("inv = [fpow(x, q*q - 2, mul)", "inv = [fpow(x, q*q - 1, mul)"),
]


def flags():
    args = []
    if sys.flags.dont_write_bytecode:
        args.append("-B")
    if sys.flags.no_site:
        args.append("-S")
    args.extend(["-O"] * sys.flags.optimize)
    return args


def mutate():
    original = Path(__file__).read_bytes()
    lines = original.decode("ascii").splitlines(True)
    allowed = lines.index("EDITS = [\n")
    locations = set()
    with TemporaryDirectory() as td:
        path = Path(td).joinpath("mutant.py")
        for before, after in EDITS:
            hits = [i for i, line in enumerate(lines[:allowed]) if before in line]
            need(len(hits) == 1, "ambiguous-mutation " + before)
            i = hits[0]
            need(i not in locations, "duplicate-line")
            locations.add(i)
            copy = lines[:]
            copy[i] = copy[i].replace(before, after, 1)
            data = "".join(copy).encode("ascii")
            need(data != original and sum(a != b for a, b in zip(copy, lines)) == 1, "edit")
            path.write_bytes(data)
            actual = (int(sys.flags.dont_write_bytecode), int(sys.flags.no_site), sys.flags.optimize)
            arg = ":".join(str(a) for a in actual)
            res = run([sys.executable] + flags() + [str(path), "--trial", arg], capture_output=True, timeout=45)
            need(res.returncode == 17 and res.stdout.startswith(b"MATH-FAIL ") and not res.stderr,
                 "survived-or-crashed: " + before + " " + repr((res.returncode, res.stdout, res.stderr)))
    return len(locations)


def main():
    args = sys.argv[1:]
    trial = len(args) == 2 and args[0] == "--trial"
    if trial:
        actual = (int(sys.flags.dont_write_bytecode), int(sys.flags.no_site), sys.flags.optimize)
        if tuple(map(int, args[1].split(":"))) != actual:
            return 23
    if not trial and args not in ([], ["--mutate"]):
        return 2
    try:
        sig = checks()
    except Failed as ex:
        print("MATH-FAIL " + str(ex))
        return 17
    if not trial:
        print("lift split normal dual determinant field-tests recursion-calls")
        print(sig)
        if args:
            print("distinct single-line mathematical kills:", mutate())
    return 0


if __name__ == "__main__":
    sys.exit(main())
