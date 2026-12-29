import itertools
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def check(ok, label):
    if not ok:
        raise Mismatch(label)


def coefficient_vector(values, p):
    c = [1]
    for x in values:
        c.append(0)
        for j in range(len(c) - 1, 0, -1):
            c[j] = (c[j] + x * c[j - 1]) % p
    return c


def remainder(m, d, p):
    # Keys record the residual T power and multiplicities of independent coefficients.
    terms = {(d, (0,) * m): 1}
    out = {}
    while terms:
        pending = {}
        for (e, z), v in terms.items():
            if e < m:
                key = (e, z)
                out[key] = (out.get(key, 0) + v) % p
                continue
            for j in range(1, m + 1):
                zz = list(z)
                zz[j - 1] += 1
                key = (e - j, tuple(zz))
                sign = 1 if j % 2 else -1
                pending[key] = (pending.get(key, 0) + sign * v) % p
        terms = {key: v for key, v in pending.items() if v}
    return {key: v for key, v in out.items() if v}


def mono(base, exp, p):
    y = 1
    for x, i in zip(base, exp):
        y = y * pow(x, i, p) % p
    return y


def eval_rem(poly, t, z, p):
    return sum(v * pow(t, e, p) * mono(z, zz, p) for (e, zz), v in poly.items()) % p


def check_rem():
    count = 0
    for p, m in ((2, 2), (3, 3), (5, 2), (5, 4)):
        for d in range(2 * m + 2):
            poly = remainder(m, d, p)
            for e, zz in poly:
                check(e < m and e + sum((j + 1) * t for j, t in enumerate(zz)) == d, "weight")
            for xs in itertools.product(range(p), repeat=m):
                z = coefficient_vector(xs, p)[1:]
                for t in set(xs):
                    check(eval_rem(poly, t, z, p) == pow(t, d, p), "root specialization")
                    count += 1
    # Formal coefficients remain independent prior to specialization.
    check(remainder(3, 3, 5) == {(2, (1, 0, 0)): 1, (1, (0, 1, 0)): 4, (0, (0, 0, 1)): 1}, "formal")
    return count


def convolution(a, b, p):
    c = [0] * (len(a) + len(b) - 1)
    for i, v in enumerate(a):
        for j, w in enumerate(b):
            c[i + j] = (c[i + j] + v * w) % p
    return c


def linear_power(x, y, e, p):
    return [math.comb(e, j) * pow(x, e - j, p) * pow(y, j, p) % p for j in range(e + 1)]


def flatten(p, q, aa, bb, x, y):
    poly = [1]
    for i in range(len(x)):
        degree = q * aa[i] + bb[i]
        poly = convolution(poly, linear_power(x[i], y[i], degree, p), p)
    return poly[sum(bb)]


def check_gap():
    ct = 0
    for p, q in ((2, 2), (2, 4), (3, 3), (5, 5)):
        for last in itertools.product(range(q), repeat=2):
            if sum(last) >= q:
                continue
            for old in ((1, 0), (0, 2), (1, 1)):
                for xs, ys in (((0, 1), (1, 0)), ((1, 2), (2, 1)), ((2, 3), (3, 4))):
                    lhs = flatten(p, q, old, last, xs, ys)
                    rhs = mono(xs, tuple(q * e for e in old), p) * mono(ys, last, p) % p
                    check(lhs == rhs, "merge-split coefficient")
                    ct += 1
        check(flatten(p, q, (1, 0), (0, q), (0, 1), (1, 0)) == 1, "endpoint contamination")
    return ct


def matmul(a, b, p):
    n = len(a)
    return tuple(tuple(sum(a[i][t] * b[t][j] for t in range(n)) % p for j in range(n)) for i in range(n))


def group(gens, p):
    n = len(gens[0])
    one = tuple(tuple(int(i == j) for j in range(n)) for i in range(n))
    known, work = {one}, [one]
    while work:
        a = work.pop()
        for b in gens:
            c = matmul(a, b, p)
            if c not in known:
                known.add(c)
                work.append(c)
        check(len(known) < 100, "group ceiling")
    return sorted(known)


def jordan(n):
    return tuple(tuple(int(i == j or j == i + 1) for j in range(n)) for i in range(n))


def sym_second(h, p):
    (a, b), (c, d) = h
    rows = ((a * a, 2 * a * b, b * b), (a * c, a * d + b * c, b * d), (c * c, 2 * c * d, d * d))
    return tuple(tuple(v % p for v in row) for row in rows)


def exponent_data(p, m, r):
    a = 0
    q = 1
    while q <= r * m * (m - 1):
        q *= p
        a += 1
    u, h = m, 1
    while u % p == 0:
        u //= p
        h *= p
    return a, q, h, u


def check_groups():
    s = ((0, 1), (1, 0))
    low = ((1, 0), (1, 1))
    swap = ((0, 1, 0), (1, 0, 0), (0, 0, 1))
    rot = ((0, 1, 0), (0, 0, 1), (1, 0, 0))
    e = ((1, 1, 0), (0, 1, 0), (0, 0, 1))
    h = ((1, 0, 1), (0, 1, 0), (0, 0, 1))
    cases = [(3, [jordan(2)], 3), (3, [jordan(3)], 3), (2, [jordan(4)], 4),
             (2, [e, h], 4), (2, [s, jordan(2)], 6), (3, [swap, rot], 6),
             (3, [jordan(2), low], 24), (3, [sym_second(jordan(2), 3), sym_second(low, 3)], 12)]
    check(sym_second(((1, 1), (1, 2)), 3) == ((1, 2, 1), (1, 0, 2), (1, 1, 1)), "symmetric square")
    for p, gens, m in cases:
        gg = group(gens, p)
        check(len(gg) == m, "explicit group order")
        n = len(gens[0])
        a, q, h, u = exponent_data(p, m, n)
        check(q == p ** a and q > n * m * (m - 1) and q // p <= n * m * (m - 1), "gap bound")
        check(h * u == m and u % p and math.comb(m, h) % p == u % p, "orbit lift unit")
        for z in range(p):
            cc = coefficient_vector([z] * m, p)
            check(cc[h] == u * pow(z, h, p) % p, "lift coefficient")
        # For each matrix, the orbit product of a linear form agrees before and after every generator.
        v = tuple((i + 1) % p for i in range(n))
        def linear_values(vv):
            return sorted(sum(row[0][i] * vv[i] for i in range(n)) % p for row in gg)
        for b in gens:
            bv = tuple(sum(x * y for x, y in zip(row, v)) % p for row in b)
            check(linear_values(bv) == linear_values(v), "single-copy coefficient invariance")
    return len(cases)


def mul(x, y, p, t, c):
    a, b = x
    d, e = y
    real = (a * d + c * b * e) % p
    imag = (a * e + b * d + t * b * e) % p
    return (real, imag)


def fpow(x, n, p, t, c):
    y = (1, 0)
    while n:
        if n % 2:
            y = mul(y, x, p, t, c)
        x = mul(x, x, p, t, c)
        n //= 2
    return y


def separator(x, y, p, t, c):
    return mul(fpow(x, p * p - 2, p, t, c), y, p, t, c)[0]


def check_finite():
    total = 0
    for p, t, c in ((2, 1, 1), (3, 0, 2), (5, 0, 2)):
        pts = list(itertools.product(range(p), repeat=2))
        units = pts[1:]
        y, z = (0, 1), (1, 1)
        for a, b in units:
            v = (a, b)
            w = ((a + b) % p, b)
            check(w in {mul(v, g, p, t, c) for g in units}, "rational substitution")
        for x, v in itertools.product(pts, repeat=2):
            val = separator(x, v, p, t, c)
            for g in units:
                gx = mul(g, x, p, t, c)
                gv = mul(g, v, p, t, c)
                check(separator(gx, gv, p, t, c) == val, "separator invariance")
                total += 1
        check(separator((1, 0), z, p, t, c) - separator((1, 0), y, p, t, c) == 1, "pair separated")
        check(mul((0, 1), (0, 1), p, t, c) == (c, t), "extension relation")
    return total


def permute(exp, perm):
    out = [0] * len(exp)
    for i, j in enumerate(perm):
        out[j] = exp[i]
    return tuple(out)


def cover_case(p, permutations, old, last):
    m = len(old)
    orbit = {(permute(old, g), permute(last, g)) for g in permutations}
    q = exponent_data(p, m, 1)[1]
    blocks = {}
    for aa, bb in orbit:
        parts = [remainder(m, d, p).items() for d in bb]
        for selection in itertools.product(*parts):
            residual = tuple(k[0] for k, val in selection)
            zz = tuple(sum(k[1][j] for k, val in selection) for j in range(m))
            weight = math.prod(val for k, val in selection)
            bucket = blocks.setdefault((zz, sum(residual)), {})
            key = (aa, residual)
            bucket[key] = (bucket.get(key, 0) + weight) % p
    for poly in blocks.values():
        for (aa, bb), value in poly.items():
            for g in permutations:
                check(poly.get((permute(aa, g), permute(bb, g)), 0) == value, "equivariant remainder")
    tested = 0
    for x, y in [((1, 2, 3), (2, 1, 4)), ((0, 1, 1), (1, 0, 1)), ((2, 2, 1), (0, 2, 1))]:
        z = coefficient_vector(y, p)[1:]
        left = sum(mono(x, tuple(q * u for u in aa), p) * mono(y, bb, p) for aa, bb in orbit) % p
        right = 0
        for (zz, degree), poly in blocks.items():
            check(degree < q, "column degree")
            packet = sum(c * flatten(p, q, aa, bb, x, y) for (aa, bb), c in poly.items() if c)
            right = (right + mono(z, zz, p) * packet) % p
        check(left == right, "full column reconstruction")
        tested += 1
    return tested


def check_cover():
    perms = list(itertools.permutations(range(3)))
    total = 0
    for p in (2, 3):
        total += cover_case(p, perms, (1, 0, 0), (4, 3, 3))
        total += cover_case(p, perms, (1, 0, 2), (1, 3, 0))
    return total


def verify():
    return check_rem(), check_gap(), check_groups(), check_finite(), check_cover()


# Exact textual changes to the mathematical implementation above, one source line per child.
CHANGES = (
    ("c = [1]", "c = [0]"),
    ("c.append(0)", "c.append(1)"),
    ("x * c[j - 1]", "x * c[j]"),
    ("terms = {(d, (0,) * m): 1}", "terms = {(d, (0,) * m): 2}"),
    ("zz[j - 1] += 1", "zz[j - 1] += 2"),
    ("key = (e - j, tuple(zz))", "key = (e - j, tuple(reversed(zz)))"),
    ("sign = 1 if j % 2 else -1", "sign = -1 if j % 2 else 1"),
    ("pending.get(key, 0) + sign * v", "pending.get(key, 0) - sign * v"),
    ("out.get(key, 0) + v", "out.get(key, 0) - v"),
    ("y * pow(x, i, p)", "y * pow(x, i + 1, p)"),
    ("pow(t, e, p) * mono", "pow(t, e + 1, p) * mono"),
    ("c[i + j] + v * w", "c[i + j] - v * w"),
    ("math.comb(e, j) * pow", "1 * pow"),
    ("pow(y, j, p) % p for j", "pow(y, j + 1, p) % p for j"),
    ("degree = q * aa[i] + bb[i]", "degree = aa[i] + bb[i]"),
    ("return poly[sum(bb)]", "return poly[0]"),
    ("a[i][t] * b[t][j]", "a[i][t] * b[j][t]"),
    ("int(i == j or j == i + 1)", "int(i == j)"),
    ("a * d + b * c, b * d", "a * d - b * c, b * d"),
    ("a * a, 2 * a * b, b * b", "a * a, a * b, b * b"),
    ("c * c, 2 * c * d, d * d", "c * c, c * d, d * d"),
    ("q *= p", "q *= p * p"),
    ("a += 1", "a += 2"),
    ("h *= p", "h *= p * p"),
    ("return a, q, h, u", "return a, q, h, m"),
    ("a * d + c * b * e", "a * d - c * b * e"),
    ("b * d + t * b * e", "b * d + (t + 1) * b * e"),
    ("y = mul(y, x, p, t, c)", "y = mul(y, y, p, t, c)"),
    ("x = mul(x, x, p, t, c)", "x = mul(x, (1, 0), p, t, c)"),
    ("p * p - 2, p, t, c", "p * p - 1, p, t, c"),
    ("out[j] = exp[i]", "out[j] = exp[0]"),
    ("weight = math.prod(val for k, val in selection)", "weight = sum(val for k, val in selection)"),
    ("right + mono(z, zz, p) * packet", "right + mono(z, zz, p) + packet"),
)


def mutate():
    path = Path(__file__)
    source = path.read_bytes()
    head, tail = source.split(b"# Exact textual changes", 1)
    flags = ["-B", "-S"] + ["-O"] * sys.flags.optimize
    with tempfile.TemporaryDirectory() as temp:
        for i, (a, b) in enumerate(CHANGES):
            old, new = a.encode("ascii"), b.encode("ascii")
            check(head.count(old) == 1, "unique mutation site: " + str(i))
            body = head.replace(old, new) + b"# Exact textual changes" + tail
            lines = zip(body.splitlines(), source.splitlines())
            check(sum(x != y for x, y in lines) == 1, "one physical line")
            child = Path(temp).joinpath("mutant_" + str(i) + ".py")
            child.write_bytes(body)
            cmd = [sys.executable] + flags + [os.fspath(child), "--child", str(sys.flags.optimize)]
            run = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=30)
            ok = run.returncode == 19 and run.stdout.startswith(b"MATH_MISMATCH ") and not run.stderr
            check(ok, "mutation not mathematically rejected: " + str(i) + " " + str(run.returncode))
    print("physical mathematical mutations killed:", len(CHANGES))


def main():
    child = len(sys.argv) > 1 and sys.argv[1] == "--child"
    strict = sys.flags.dont_write_bytecode and sys.flags.no_site
    if child and not (strict and sys.flags.optimize == int(sys.argv[2])):
        return 81
    try:
        results = verify()
        check(results == (19212, 306, 8, 15696, 12), "suite coverage")
        if child:
            print("SURVIVED")
            return 0
        print("root specializations, coefficient extractions, matrix groups, separator checks, cover cases:")
        print(*results)
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        elif sys.argv[1:]:
            return 2
    except Mismatch as exc:
        print("MATH_MISMATCH", str(exc))
        return 19
    return 0


if __name__ == "__main__":
    sys.exit(main())
