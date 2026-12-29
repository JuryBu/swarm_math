"""Offline PBW certificate. Indices of permutations, strands and simple reflections start at zero."""
import itertools
import os
import subprocess
import sys
import tempfile
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
cache = lru_cache(maxsize=None)
ID = tuple(range(5))
O = {(ID, 0, 0): 1}
B = {(ID, 0, 1): 1}
mod = 0
count = 0


def ck(label, left, right):
    global count
    count += 1
    if left != right:
        print("FAIL " + label)
        raise SystemExit(13)


def put(out, w, m, e, v):
    if mod:
        e = 0
    k = (w, m, e)
    z = out.get(k, 0) + v
    if mod:
        z %= mod
    if z:
        out[k] = z
    else:
        out.pop(k, None)


def lin(*pairs):
    out = {}
    for coeff, arg in pairs:
        for (w, m, e), v in arg.items():
            put(out, w, m, e, coeff * v)
    return out


def add(*args):
    return lin(*((1, el) for el in args))


def neg(arg):
    return lin((-1, arg))


def sub(x, y):
    return add(x, neg(y))


def swap(w, i):
    return w[:i] + (w[i + 1], w[i]) + w[i + 2:]


def T(i):
    return {(swap(ID, i), 0, 0): 1}


def x(i):
    return {(ID, 1 << i, 0): 1}


@cache
def word(w):
    if w == ID:
        return ()
    i = next(k for k in range(4) if w[k] > w[k + 1])
    return word(swap(w, i)) + (i,)


def size(m):
    return bin(m).count("1")


@cache
def wedge(m, l):
    if m & l:
        return 0
    inversions = sum(size(m >> (j + 1)) for j in range(5) if l & (1 << j))
    return (-1) ** inversions


def rt(arg, i):
    """Right action of T_i. The exterior two-position problem has only four input masks."""
    out = {}
    for (w, m, e), v in arg.items():
        lo, hi = 1 << i, 2 << i
        pair = m & (lo | hi)
        s = m ^ (lo | hi) if pair in (lo, hi) else m
        sign = -1 if pair == lo | hi else 1
        put(out, swap(w, i), s, e, sign * v)
        if w[i] > w[i + 1]:
            put(out, w, s, e + 1, sign * v)
        if pair & hi:
            put(out, w, m, e + 1, v)
            if not pair & lo:
                put(out, w, s, e + 1, -v)
    return out


def rx(arg, l):
    out = {}
    for (w, m, e), v in arg.items():
        k = wedge(m, l)
        if k:
            put(out, w, m | l, e, v * k)
    return out


@cache
def pair_product(w, m, y, l):
    tmp = {(w, m, 0): 1}
    for i in word(y):
        tmp = rt(tmp, i)
    return rx(tmp, l)


def mul(a, b):
    out = {}
    for (w, m, e), v in a.items():
        for (y, l, f), u in b.items():
            for (z, k, g), c in pair_product(w, m, y, l).items():
                put(out, z, k, e + f + g, c * v * u)
    return out


def prod(*a):
    z = O
    for y in a:
        z = mul(z, y)
    return z


def anti(a, b):
    return add(mul(a, b), mul(b, a))


def delta(i):
    return sub(x(i), x(i + 1))


@cache
def dbasis(w, m):
    value, deriv = O, {}
    for i in word(w):
        deriv = add(rt(deriv, i), mul(value, delta(i)))
        value = rt(value, i)
    return rx(deriv, m)


def d(a):
    z = {}
    for (w, m, e), v in a.items():
        for (y, l, f), u in dbasis(w, m).items():
            put(z, y, l, e + f, v * u)
    return z


def perms(n):
    return (tuple(p) + ID[n:] for p in itertools.permutations(ID[:n]))


def algebra(n):
    # Two independent checks: all defining relations as operators on every PBW state;
    # compatibility of d with appending each generator (so differentiated relations hold as well).
    for w in perms(n):
        for m in range(1 << n):
            z = {(w, m, 0): 1}
            der = d(z)
            ck("d squared", d(der), {})
            sign = (-1) ** size(m)
            for j in range(n):
                l = 1 << j
                zj = rx(z, l)
                ck("Leibniz dot", d(zj), rx(der, l))
                ck("dot square", rx(zj, l), {})
                for k in range(j):
                    ck("dot skew", rx(zj, 1 << k), neg(rx(rx(z, 1 << k), l)))
            for i in range(n - 1):
                st = rt(z, i)
                ck("Leibniz crossing", d(st), lin((1, rt(der, i)), (sign, mul(z, delta(i)))))
                ck("quadratic", rt(st, i), add(z, mul(B, st)))
                ck("mixed lower", rt(rx(z, 1 << i), i), rx(st, 2 << i))
                upper = sub(rx(z, 2 << i), rx(z, 1 << i))
                ck("mixed upper", rt(rx(z, 2 << i), i), add(rx(st, 1 << i), mul(B, upper)))
                for j in range(n):
                    if j not in (i, i + 1):
                        ck("mixed distant", rt(rx(z, 1 << j), i), rx(st, 1 << j))
                for j in range(i):
                    if j + 1 == i:
                        ck("braid", rt(rt(st, j), i), rt(rt(rt(z, j), i), j))
                    else:
                        ck("cross distant", rt(st, j), rt(rt(z, j), i))


# Polynomials in (t,u); coefficients in the noncommutative PBW algebra.
def pc(z, t=0, u=0):
    return {(t, u): z} if z else {}


def ps(*args):
    out = {}
    for a in args:
        for k, z in a.items():
            v = add(out.get(k, {}), z)
            if v:
                out[k] = v
            else:
                out.pop(k, None)
    return out


def pm(a, b):
    out = {}
    for (i, j), x0 in a.items():
        for (k, l), y in b.items():
            index = (i + k, j + l)
            out[index] = add(out.get(index, {}), mul(x0, y))
    return {k: v for k, v in out.items() if v}


def pp(*args):
    z = pc(O)
    for a in args:
        z = pm(z, a)
    return z


def pn(z):
    return {k: neg(v) for k, v in z.items()}


def pd(z):
    return {k: d(v) for k, v in z.items() if d(v)}


def cross(i, par):
    return ps(pc(O), pm(par, pc(T(i))))


def invnum(i, par):
    return ps(pc(O), pn(pm(par, pc(sub(T(i), B)))))


def boundary(P, Q):
    return ps(pm(P, Q), pm(Q, P))


def revvars(poly):
    return {(j, i): v for (i, j), v in poly.items()}


def trunc(poly, power):
    return {k: v for k, v in poly.items() if k[0] < power}


def poly_tests(n, h, previous, stable):
    t, u = pc(O, 1), pc(O, 0, 1)
    C = ps(pc(O), pc(B, 1), pc(neg(O), 2))
    cp = pp(*(C for _ in range(n - 1)))
    H = ps(*(pc(v, j) for j, v in enumerate(h)))
    row = pp(*(cross(i, t) for i in range(n - 1)))
    adj = pp(*(invnum(i, t) for i in reversed(range(n - 1))))
    ck("row inverse", pm(row, adj), cp)
    ck("eq2 cleared", H, pp(adj, pc(x(0)), row))
    ck("eq2 degree", h[-1], lin(((-1) ** (n - 1), x(n - 1))))
    ck("eq3 row", pd(row), pm(t, ps(pm(pc(x(0)), row), pn(pm(row, pc(x(n - 1)))))))
    ck("eq3 conjugate", pd(H), pm(t, boundary(pc(x(n - 1)), H)))
    # Find X coefficients independently by solving P X = x_1 P, with constant coefficient 1.
    co = []
    for r in range(n + 2):
        v = mul(x(0), row.get((r, 0), {}))
        for k in range(1, r + 1):
            v = sub(v, mul(row.get((k, 0), {}), co[r - k]))
        co.append(v)
        if r < n:
            if r < len(stable):
                ck("normalized stabilization", v, stable[r])
            else:
                stable.append(v)
            ck("stable support", all(w[r + 1:] == ID[r + 1:] and m < 2 ** (r + 1) for w, m, e in v), True)
    series = ps(*(pc(v, r) for r, v in enumerate(co)))
    ck("eq2 normalized", trunc(pm(cp, series), len(co)), trunc(H, len(co)))
    ck("eq3 normalized", pd(series), trunc(pm(t, boundary(pc(x(n - 1)), series)), len(co)))
    # Exact bivariate polynomial identities, not tests at finitely many parameter values.
    if n >= 2:
        a = t
        law = ps(a, u, pp(pc(B), a, u))
        j = n - 2
        lhs = pp(cross(j, a), cross(j + 1, law), cross(j, u))
        rhs = pp(cross(j + 1, u), cross(j, law), cross(j + 1, a))
        ck("eq4", lhs, rhs)
    den = ps(pc(O), pc(B, 0, 1))
    num = ps(t, pn(u))
    dz = lambda i: ps(den, pm(num, pc(T(i))))
    iz = lambda i: ps(den, pn(pm(num, pc(sub(T(i), B)))))
    Q = pp(*(cross(i, t) for i in range(1, n)))
    ck("eq5", pp(dz(0), Q, revvars(row)), pp(revvars(Q), row, dz(n - 1)))
    ck("eq6", boundary(pc(x(0)), pp(iz(0), pc(x(0)), dz(0))), {})
    ck("eq7", boundary(revvars(H), pp(iz(n - 1), H, dz(n - 1))), {})
    for r in range(n):
        ck("closed", d(h[r]), {})
        ck("strict square", mul(h[r], h[r]), {})
        for s in range(r):
            ck("strict anticommutator", anti(h[r], h[s]), {})
    if n >= 2:
        for r in range(n - 1):
            z = mul(B, previous[r - 1]) if r >= 1 else {}
            y = previous[r - 2] if r >= 2 else {}
            ck("eq8", h[r], sub(add(previous[r], z), y))
        ap = prod(*(T(i) for i in reversed(range(n - 1))))
        onecol = {k: v for k, v in h[n - 1].items() if k[0][0] == n - 1}
        ck("eq9", onecol, lin(((-1) ** (n - 1), mul(ap, delta(0)))))
    if n == 3:
        ck("literal nonstabilization", sub(h[1], previous[1]), mul(B, x(0)))


def recurse(old, i):
    st = T(i)
    inv = sub(st, B)
    def coeff(j):
        return old[j] if 0 <= j < len(old) else {}
    answer = []
    for j in range(len(old) + 2):
        keep = coeff(j)
        left = neg(mul(inv, coeff(j - 1)))
        right = mul(coeff(j - 1), st)
        both = neg(prod(inv, coeff(j - 2), st))
        answer.append(add(keep, left, right, both))
    return answer


def cohort(n, h, prime, bval):
    def vector(z):
        o = {}
        for (w, m, exp), c in z.items():
            key = (w, m)
            o[key] = (o.get(key, 0) + c * pow(bval, exp, prime)) % prime
        return {k: v for k, v in o.items() if v}
    echelon = {}
    def insert(z):
        v = vector(z)
        while v:
            k = min(v)
            c = v[k]
            if k not in echelon:
                inv = pow(c, -1, prime)
                echelon[k] = {i: y * inv % prime for i, y in v.items()}
                return
            for i, y in echelon[k].items():
                v[i] = (v.get(i, 0) - c * y) % prime
                if not v[i]:
                    del v[i]
    dim = 0
    for w in perms(n):
        for m in range(1 << n):
            insert(dbasis(w, m))
            dim += 1
    rank = len(echelon)
    ck("homology rank", dim - 2 * rank, 1 << n)
    for mask in range(1 << n):
        z = prod(*(h[i] for i in range(n) if mask & (1 << i)))
        ck("ordered product cycle", d(z), {})
        insert(z)
        ck("independence mod boundaries", len(echelon), rank + mask + 1)
    return dim, rank, len(echelon) - rank


def certify():
    global mod
    for mod in (0, 2):
        pair_product.cache_clear()
        dbasis.cache_clear()
        stable, h = [], []
        for n in range(1, 5):
            previous = h
            h = recurse(previous, n - 2) if n >= 2 else [x(0)]
            poly_tests(n, h, previous, stable)
            algebra(n)
            if not mod and n <= 3:
                for p, bval in ((2, 1), (3, 1), (3, 2)):
                    print("complex n=%d F%d b=%d dim/rank_d/rank_H=%s" % (n, p, bval, cohort(n, h, p, bval)))
            print("PASS n=%d ring=%s" % (n, "F2(b=1)" if mod else "Z[b]"))
    print("PASS equalities=%d" % count)


# Mutate an entire unique physical source line in the computational engine, never the acceptance criterion.
MUT = [
    ("wedge repeat", "if m & l:", "if False and m & l:"),
    ("wedge parity", "return (-1) ** inversions", "return 1 ** inversions"),
    ("exterior swap", "s = m ^ (lo | hi) if pair in (lo, hi) else m", "s = m"),
    ("double dot parity", "sign = -1 if pair == lo | hi else 1", "sign = 1"),
    ("Hecke top sign", "put(out, swap(w, i), s, e, sign * v)", "put(out, swap(w, i), s, e, -sign * v)"),
    ("descent test", "if w[i] > w[i + 1]:", "if w[i] < w[i + 1]:"),
    ("descent scalar", "put(out, w, s, e + 1, sign * v)", "put(out, w, s, e, sign * v)"),
    ("upper trigger", "if pair & hi:", "if pair & lo:"),
    ("upper correction", "put(out, w, m, e + 1, v)", "put(out, w, m, e + 1, -v)"),
    ("subtraction", "put(out, w, s, e + 1, -v)", "put(out, w, s, e + 1, v)"),
    ("append sign", "put(out, w, m | l, e, v * k)", "put(out, w, m | l, e, v)"),
    ("PBW order", "for i in word(y):", "for i in reversed(word(y)):"),
    ("PBW remove right dot", "return rx(tmp, l)", "return tmp"),
    ("d adjacent relative sign", "return sub(x(i), x(i + 1))", "return add(x(i), x(i + 1))"),
    ("d crossing prefix", "value = rt(value, i)", "value = value"),
    ("d prefix", "deriv = add(rt(deriv, i), mul(value, delta(i)))", "deriv = mul(value, delta(i))"),
    ("d retains no exterior factor", "return rx(deriv, m)", "return deriv"),
    ("series normalization sign", "v = sub(v, mul(row.get((k, 0), {}), co[r - k]))",
     "v = add(v, mul(row.get((k, 0), {}), co[r - k]))"),
    ("series coefficient order", "v = sub(v, mul(row.get((k, 0), {}), co[r - k]))",
     "v = sub(v, mul(co[r - k], row.get((k, 0), {})))"),
    ("normalizing scalar", "C = ps(pc(O), pc(B, 1), pc(neg(O), 2))", "C = ps(pc(O), pc(B, 1), pc(O, 2))"),
    ("Hecke formal group", "law = ps(a, u, pp(pc(B), a, u))", "law = ps(a, u)"),
    ("boundary denominator", "den = ps(pc(O), pc(B, 0, 1))", "den = ps(pc(O), pc(neg(B), 0, 1))"),
    ("boundary numerator", "num = ps(t, pn(u))", "num = ps(t, u)"),
    ("left row order", "row = pp(*(cross(i, t) for i in range(n - 1)))",
     "row = pp(*(cross(i, t) for i in reversed(range(n - 1))))"),
    ("upper row range", "Q = pp(*(cross(i, t) for i in range(1, n)))", "Q = pp(*(cross(i, t) for i in range(n)))"),
    ("linear inverse", "inv = sub(st, B)", "inv = add(st, B)"),
    ("recursion leading term", "keep = coeff(j)", "keep = neg(coeff(j))"),
    ("recursion left sign", "left = neg(mul(inv, coeff(j - 1)))", "left = mul(inv, coeff(j - 1))"),
    ("recursion right sign", "right = mul(coeff(j - 1), st)", "right = neg(mul(coeff(j - 1), st))"),
    ("recursion far offset", "both = neg(prod(inv, coeff(j - 2), st))", "both = neg(prod(inv, coeff(j - 1), st))"),
    ("endpoint orientation", "ap = prod(*(T(i) for i in reversed(range(n - 1))))",
     "ap = prod(*(T(i) for i in range(n - 1)))"),
    ("anti wrong bracket", "return add(mul(a, b), mul(b, a))", "return sub(mul(a, b), mul(b, a))"),
    ("product representatives", "z = prod(*(h[i] for i in range(n) if mask & (1 << i)))",
     "z = prod(*(h[0] for i in range(n) if mask & (1 << i)))"),
]


def mutants():
    src = Path(__file__).read_bytes()
    lines = src.decode("ascii").splitlines(keepends=True)
    flags = []
    if sys.flags.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    flags.extend(["-O"] * sys.flags.optimize)
    with tempfile.TemporaryDirectory() as folder:
        for j, (name, old, new) in enumerate(MUT, 1):
            hits = [k for k, s in enumerate(lines) if s.strip() == old]
            ck("unique mutation source " + name, len(hits), 1)
            copy = lines[:]
            k = hits[0]
            copy[k] = copy[k].replace(old, new)
            dest = Path(folder, "physical_%02d.py" % j)
            dest.write_bytes("".join(copy).encode("ascii"))
            cmd = [sys.executable] + flags + [os.fspath(dest), "--child"]
            p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            words = p.stdout.decode("ascii").splitlines()
            ck("child flags " + name, words[:1], [mode()])
            diag = len(words) > 1 and words[-1].startswith("FAIL ")
            ck("math diagnostic " + name, (p.returncode, diag, p.stderr), (13, True, b""))
            print("KILL %02d %s -> %s" % (j, name, words[-1]))
    print("PASS physical mutants %d/%d" % (len(MUT), len(MUT)))


def mode():
    f = sys.flags
    return "child flags %d %d %d" % (f.dont_write_bytecode, f.no_site, f.optimize)


if __name__ == "__main__":
    if sys.argv[1:] == ["--child"]:
        print(mode())
        certify()
    elif sys.argv[1:] == ["--mutate"]:
        certify()
        mutants()
    elif not sys.argv[1:]:
        certify()
    else:
        raise SystemExit("usage: python -B -S [-O] verifier.py [--mutate]")
