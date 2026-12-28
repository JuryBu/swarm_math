"""Independent finite falsification suite. No manuscript code or external packages."""
import ast
import itertools as it
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def need(x, label):
    if not x:
        raise Mismatch(label)


def subsets(n):
    return [frozenset(j for j in range(n) if (bits >> j) & 1) for bits in range(1 << n)]


def span(T, X):
    H = set(X) | {0}
    while True:
        nxt = {T[i][j] for i in H for j in H} | H
        if H == nxt:
            return H
        H = nxt


def closure(T, H):
    return {z for z in range(len(T)) if any(T[h][z] in H for h in H)}


def cancellative(T, D):
    return all(len({T[d][z] for z in D}) == len(D) for d in D)


def almost(T, H):
    return all(sum(T[a][z] == b for z in range(len(T))) <= 1 for a in H for b in H)


def finite():
    count = ub = trials = 0
    for n in range(1, 5):
        E = tuple(range(n))
        S = subsets(n)
        slots = list(it.combinations_with_replacement(E[1:], 2))
        for vals in it.product(E, repeat=len(slots)):
            T = [[0] * n for _ in E]
            for i in E:
                T[i][0] = T[0][i] = i
            for (i, j), v in zip(slots, vals):
                T[i][j] = T[j][i] = v
            if any(T[T[i][j]][k] != T[i][T[j][k]] for i, j, k in it.product(E, repeat=3)):
                continue
            count += 1
            bounded = all(i == j or j not in T[i] or i not in T[j] for i in E for j in E)
            ub += bounded
            M = [Y for Y in S if 0 in Y and all(T[a][b] in Y for a in Y for b in Y)]
            good = [Y for Y in M if not any(i != j and T[a][i] == T[a][j] and T[a][i] in Y
                    for a in Y for i, j in it.product(E, repeat=2))]
            maxs = [Y for Y in good if not any(Y < Z for Z in good)]
            sub = [Y for Y in M if all(z in Y or T[y][z] not in Y for y in Y for z in E)]
            need(all(Y in sub for Y in maxs), "maximal/subtractive")
            need(not bounded or maxs == [frozenset({0})], "finite UB")
            for X in S:
                H = span(T, X)
                D = closure(T, H)
                h0 = set.intersection(*(set(Y) for Y in M if X <= Y))
                d0 = set.intersection(*(set(Y) for Y in sub if X <= Y))
                need(H == h0 and D == d0, "closures")
                exp = any(X <= Y for Y in maxs)
                need(almost(T, H) == cancellative(T, D) == exp, "compatibility")
                if exp:
                    need(almost(T, D) and D in sub, "bridge endpoints")
                trials += 1
    return "finite tables=%d UB=%d subset_tests=%d" % (count, ub, trials)


# Colors use bit 0 = e, bit 1 = g. Raw oracle retains actual multiplicities.
Z = (0, 0)
E1 = (1, 1)
G1 = (1, 2)


def compress(pair):
    a, b = pair
    return a + b, int(a > 0) + 2 * int(b > 0)


def plus(x, y):
    return x[0] + y[0], x[1] | y[1]


def times(x, y):
    colors = 0
    for i, j in it.product(range(2), repeat=2):
        if (x[1] >> i) & (y[1] >> j) & 1:
            colors |= 1 << (i ^ j)
    return x[0] * y[0], colors


def raw_times(x, y):
    a, b = x
    d, e = y
    return a*d + b*e, a*e + b*d


def poly(d):
    return tuple(sorted((i, v) for i, v in d.items() if v[0]))


def add(P, Q):
    d = dict(P)
    for j, v in Q:
        d[j] = plus(d.get(j, Z), v)
    return poly(d)


def mul(P, Q):
    d = {}
    for i, u in P:
        for j, v in Q:
            k = i + j
            d[k] = plus(d.get(k, Z), times(u, v))
    return poly(d)


def shift(P, n):
    return tuple((j + n, v) for j, v in P)


def mass(P):
    return sum(v[0] for _, v in P)


def mono(i, x):
    return poly({i: x})


def palette(i):
    return 1 if i >= 0 else 2


def allowed(P, fn):
    return all(x[1] == fn(i) for i, x in P)


def witness(P):
    d = dict(P)
    for j, (m, s) in P:
        if s == 3:
            d[j] = (m, 1)
            return poly(d)
    return None


def palette_audit():
    raw = list(it.product(range(4), repeat=2))
    cs = {compress(a) for a in raw}
    for x, y in it.product(raw, repeat=2):
        X, Y = compress(x), compress(y)
        need(plus(X, Y) == compress((x[0]+y[0], x[1]+y[1])), "raw sum")
        need(times(X, Y) == compress(raw_times(x, y)), "raw convolution")
    for x, y, z in it.product(cs, repeat=3):
        need(plus(plus(x, y), z) == plus(x, plus(y, z)), "C additive assoc")
        need(times(times(x, y), z) == times(x, times(y, z)), "C multiplicative assoc")
        need(times(x, plus(y, z)) == plus(times(x, y), times(x, z)), "C distributive")
        need(plus(x, y) == plus(y, x) and times(x, y) == times(y, x), "C commutative")
        need(plus(x, Z) == x and times(x, E1) == x and times(x, Z) == Z, "C units")
        need((times(x, y) == Z) == (x == Z or y == Z), "C domain")
        need(not y[0] or plus(x, y)[0] > x[0], "C positive weight")
    four = [Z, E1, G1, (2, 3)]
    ps = [poly(dict(zip((-1, 1), z))) for z in it.product(four, repeat=2)]
    for P, Q, V in it.product(ps, repeat=3):
        need(add(add(P, Q), V) == add(P, add(Q, V)), "L additive assoc")
        need(mul(mul(P, Q), V) == mul(P, mul(Q, V)), "L multiplicative assoc")
        need(mul(P, add(Q, V)) == add(mul(P, Q), mul(P, V)), "L distributive")
        need(add(P, Q) == add(Q, P) and mul(P, Q) == mul(Q, P), "L commutative")
        need(mul(P, mono(0, E1)) == P and add(P, ()) == P, "L units")
        need((not mul(P, Q)) == (not P or not Q), "L domain")
        need(mass(add(P, Q)) == mass(P) + mass(Q), "L positive weight")
    for P, Q in it.product(ps, repeat=2):
        for a, b in it.product(range(1, 4), repeat=2):
            f, h = shift(P, a), shift(Q, b)
            need(all(j >= 0 for j, _ in f + h), "denominator clearing")
            need((shift(f, b) == shift(h, a)) == (P == Q), "fraction equality")
            need(mul(P, mono(a, E1)) == f and shift(f, -a) == P, "shift localization")
    need(palette(-1) == 2 and palette(0) == palette(1) == 1, "degree convention")
    p0 = mono(-1, E1)
    p1 = mono(-1, G1)
    mixed = add(p0, p1)
    need(allowed(p1, palette) and not allowed(p0, palette), "U prime")
    need(allowed(shift(p0, 1), palette) and not allowed(shift(p1, 1), palette), "contraction")
    need(p0 != p1 and add(mixed, p0) == add(mixed, p1), "two increments")
    # For each Laurent numerator all large clearing shifts give polynomial numerators.
    for P in ps:
        wh = all(v[1] == 1 for _, v in P)
        for den in range(1, 4):
            f = shift(P, den)
            need(allowed(f, palette) == wh, "contracted fraction membership")
        if P and all(j >= 0 for j, _ in P):
            need(allowed(P, palette) == wh, "polynomial contraction")
    need(times((2, 3), E1) == times((2, 3), G1) and E1 != G1, "nonfaithful localization")
    need(len(add(mono(0, E1), p0)) == 2, "raw fractions of constants not closed")
    # Complete low-mass coefficient box; compare endpoint uniqueness and outsiders.
    low = sorted({compress((a, b)) for a in range(3) for b in range(3 - a)})
    test = [poly(dict(zip((-1, 0), z))) for z in it.product(low, repeat=2)]
    for c, d in it.product((1, 2), repeat=2):
        def pat(j):
            return {-1: c, 0: d}[j]
        ins = [p for p in test if allowed(p, pat)]
        for p, q in it.product(ins, repeat=2):
            vals = [v for v in test if add(p, v) == q]
            need(len(vals) <= 1 and all(v in ins for v in vals), "monochrome endpoints")
        for p in test:
            if p not in ins:
                v = p
                if all(x[1] != 3 for _, x in v):
                    j = next(i for i, x in p if x[1] != pat(i))
                    v = add(p, mono(j, (1, pat(j))))
                w = witness(v)
                need(w is not None and w != v and add(v, w) == add(v, v), "maximal outsider")
    return "colors raw_reps=%d coeffs=%d Laurent_triples=%d two_degree_box=%d" % (
        len(raw), len(cs), len(ps)**3, len(test))


def points(bits, dual):
    out = [(0, 0)]
    for letter in bits:
        a, b = out[-1]
        north = bool(letter) != dual
        out.append((a + int(north), b + int(not north)))
    return out


def prefixes(seq):
    out = [0]
    g = math.gcd(*seq)
    for x in seq:
        out.append(out[-1] + x // g)
    return out


def normalize(gaps, reps, rel_mod):
    # Bezout via the extended Euclidean algorithm. Two components: Z and Z/m.
    d, coeff = 0, []
    for n in gaps:
        p, q, a, b = d, n, 1, 0
        while q:
            k, rem = divmod(p, q)
            p, q, a, b = q, rem, b, a - k*b
        coef = (p - a*d) // n
        coeff = [a*z for z in coeff] + [coef]
        d = p
    need(sum(x*y for x, y in zip(coeff, gaps)) == d, "signed Bezout")
    h = sum(c*v[0] for c, v in zip(coeff, reps))
    tag = sum(c*v[1] for c, v in zip(coeff, reps)) % rel_mod
    return h, tag


def key(x, y, K):
    if K is None:
        return (x, y)
    r, t = K
    return t*x + r*y, x % r


def encounter(a, b, refined):
    stop = -1 if refined else None
    return bool(set(a[1:stop]) & set(b[1:stop]))


def direct(a, b, refined):
    return any(v == w and i*j and (not refined or (i+1 < len(a) and j+1 < len(b)))
               for i, v in enumerate(a) for j, w in enumerate(b))


def boxed(xmax, ymax, eq):
    for x in range(1, xmax + 1):
        for y in range(1, ymax + 1):
            if eq(x, y):
                return x, y
    return None


def walks():
    # A,B in Z x C_m; m=0 is the separate free model Z^2.
    trials = laws = 0
    for v, w, m in [(1, 1, 0), (2, 3, 1), (1, 1, 2), (2, 3, 3), (3, 2, 4), (4, 6, 5)]:
        def actual(i, j):
            if not m:
                return i, j
            return v*i + w*j, j % m
        for vv, ww in [((1,)*5, (1,)*5), ((8, 12, 20, 12, 8), (18, 6, 12, 18, 24))]:
            xx, yy = prefixes(vv), prefixes(ww)
            gx, gy = math.gcd(*vv), math.gcd(*ww)
            need(xx == [sum(vv[:i]) // gx for i in range(6)], "vertical Bezout normalization")
            need(yy == [sum(ww[:i]) // gy for i in range(6)], "horizontal Bezout normalization")
            K = boxed(xx[-1], yy[-1], lambda x, y: actual(gx*x, 0) == actual(0, gy*y))
            for i, j, a, b in it.product(range(6), repeat=4):
                truth = actual(sum(vv[:i]), sum(ww[:j])) == actual(sum(vv[:a]), sum(ww[:b]))
                need((key(xx[i], yy[j], K) == key(xx[a], yy[b], K)) == truth, "lattice fibers")
                laws += 1
            for d in range(6):
                for bits in it.product((0, 1), repeat=d):
                    P, Q = points(bits, False), points(bits, True)
                    need(Q == [(y, x) for x, y in P], "reflection")
                    p0 = [actual(sum(vv[:x]), sum(ww[:y])) for x, y in P]
                    q0 = [actual(sum(vv[:x]), sum(ww[:y])) for x, y in Q]
                    pk = [key(xx[x], yy[y], K) for x, y in P]
                    qk = [key(xx[x], yy[y], K) for x, y in Q]
                    for ref in (False, True):
                        bal = any(2*sum(bits[:j]) == j for j in range(1, d+1-int(ref)))
                        need(encounter(P, Q, ref) == direct(P, Q, ref) == bal, "formal prefixes")
                        need(encounter(pk, qk, ref) == direct(p0, q0, ref), "grid values")
                        trials += 1
    # No division of a group element; order-two torsion survives odd scalar factors.
    for gaps in [(6, 10, 15), (18, 30, 42), (21, 35), (12,), (20, 30, 50)]:
        for m, h, tag in it.product((2, 4, 5), (1, 3), (0, 1, 2)):
            reps = [(s*h, (s*tag) % m) for s in gaps]
            g = math.gcd(*gaps)
            need(normalize(gaps, reps, m) == (g*h, (g*tag) % m), "Bezout group image")
            need(normalize(gaps[::-1], reps[::-1], m) == (g*h, (g*tag) % m), "Bezout independence")
    need(boxed(3, 2, lambda x, y: 2*x == 3*y) == (3, 2), "edge of box")
    need(boxed(2, 2, lambda x, y: 2*x == 3*y) is None, "empty box")
    need(boxed(4, 4, lambda x, y: x == y and y % 2 == 0) == (2, 2), "nonprimitive")
    v = [4, 6, 8, 10, 12]
    w = [4, 7, 10, 13, 16]
    need(encounter(v, w, True) and not any(a == b for a, b in zip(v[1:], w[1:])), "asynchronous")
    need(encounter(v[:4], w[:4], False) and not encounter(v[:4], w[:4], True), "one terminal")
    return "walk position_and_value_tests=%d cell_pair_tests=%d" % (trials, laws)

# Mutation catalog: these change mathematics in the executable implementation above.
MUT = [
    ("F", "set(X) | {0}", "set(X)"),
    ("F", "return H\n", "return set(X) | {0}\n"),
    ("F", "if any(T[h][z] in H", "if all(T[h][z] in H"),
    ("F", "z for z in range(len(T)) if any", "z for z in H if any"),
    ("F", "== len(D) for d in D", "== len(D) for d in {0}"),
    ("F", "<= 1 for a in H for b in H", "<= 1 for a in H for b in H if a != b"),
    ("C", "a + b, int(a > 0)", "a + b, int(a == 0)"),
    ("C", "2 * int(b > 0)", "int(b > 0)"),
    ("C", "x[0] + y[0], x[1]", "max(x[0], y[0]), x[1]"),
    ("C", "x[1] | y[1]", "x[1] ^ y[1]"),
    ("C", "1 << (i ^ j)", "1 << (i | j)"),
    ("C", "x[0] * y[0], colors", "x[0] + y[0], colors"),
    ("C", "d[j] = plus(d.get(j, Z), v)", "d[j] = v"),
    ("C", "k = i + j", "k = i - j"),
    ("C", "plus(d.get(k, Z), times(u, v))", "times(u, v)"),
    ("C", "if v[0]))", "if v[0] > 1))"),
    ("C", "(j + n, v) for j, v", "(j - n, v) for j, v"),
    ("C", "sum(v[0] for _, v in P)", "len(P)"),
    ("C", "1 if i >= 0 else 2", "1 if i > 0 else 2"),
    ("C", "x[1] == fn(i)", "bool(x[1] & fn(i))"),
    ("C", "d[j] = (m, 1)", "d[j] = (m + 1, 1)"),
    ("C", "if s == 3:", "if s == 2:"),
    ("W", "bool(letter) != dual", "bool(letter)"),
    ("W", "b + int(not north)", "b + int(north)"),
    ("W", "g = math.gcd(*seq)", "g = 1"),
    ("W", "out[-1] + x // g", "x // g"),
    ("W", "p, q, a, b = q, rem, b, a - k*b", "p, q, a, b = q, rem, b, a + k*b"),
    ("W", "a*z for z in coeff", "z for z in coeff"),
    ("W", "return h, tag", "return h, 0"),
    ("W", "return (x, y)", "return (x + y, 0)"),
    ("W", "t*x + r*y, x % r", "r*x + t*y, x % r"),
    ("W", "x % r", "x % (r // math.gcd(r, t))"),
    ("W", "-1 if refined else None", "None if refined else -1"),
    ("W", "set(a[1:stop]) & set(b[1:stop])", "set(a[:stop]) & set(b[:stop])"),
    ("W", "set(b[1:stop])", "set(b[1:])"),
    ("W", "range(1, xmax + 1)", "range(1, xmax)"),
    ("W", "range(1, ymax + 1)", "range(1, ymax)"),
    ("W", "return x, y\n    return None", "return x // math.gcd(x, y), y // math.gcd(x, y)\n    return None"),
]

SUITES = {"F": finite, "C": palette_audit, "W": walks}


def source_checks(raw):
    s = raw.decode("ascii")
    need(b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"), "file format")
    need(max(map(len, raw.splitlines())) <= 115, "line width")
    tree = ast.parse(s)
    for n in ast.walk(tree):
        need(not isinstance(n, (ast.Div, ast.Assert)), "restricted AST")
        need(not isinstance(n, ast.Constant) or type(n.value) is not float, "float literal")
    return s


def mutants(s):
    head, sep, tail = s.partition("# Mutation catalog:")
    need(bool(sep) and len(MUT) >= 28, "mutation catalog")
    env = dict(os.environ)
    with tempfile.TemporaryDirectory() as d:
        path = Path(d, "changed.py")
        for k, (test, old, new) in enumerate(MUT, 1):
            need(head.count(old) == 1 and old != new, "invalid mutation %d" % k)
            candidate = head.replace(old, new) + sep + tail
            path.write_bytes(candidate.encode("ascii"))
            compile(path.read_bytes(), str(path), "exec")
            for flags in ([], ["-O"]):
                argv = [sys.executable, "-B", "-S"] + flags + [str(path), "--probe", test]
                proc = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env, timeout=60)
                ok = proc.returncode == 23 and proc.stdout.startswith(b"REJECT ") and not proc.stderr
                need(ok, "survived/crashed mutation %d %s %r %r" % (k, test, proc.stdout, proc.stderr))
    return "physical mutants: normal=%d/%d optimized=%d/%d" % ((len(MUT),)*4)


def main():
    if sys.argv[1:2] == ["--probe"]:
        try:
            print(SUITES[sys.argv[2]]())
        except Mismatch as err:
            print("REJECT " + str(err))
            return 23
        return 0
    s = source_checks(Path(__file__).read_bytes())
    for f in SUITES.values():
        print(f(), flush=True)
    print(mutants(s))
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
