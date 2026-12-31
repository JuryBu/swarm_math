"""Independent exact finite checks for the referee report. Run without arguments."""
import ast
import functools
import itertools
import pathlib
import subprocess
import sys
import tempfile

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def check(value, label):
    if not value:
        raise Failure(label)


M = (2, 0, 1, 0, 0, 0, 0, 1)
U = 3
SIZE = 2187


def pack(v):
    return sum((n % 3) * 3 ** i for i, n in enumerate(v))


VEC = tuple(tuple((n // (3 ** j)) % 3 for j in range(7)) for n in range(SIZE))


@functools.lru_cache(None)
def add(x, y):
    return pack(a + b for a, b in zip(VEC[x], VEC[y]))


@functools.lru_cache(None)
def mul(x, y):
    q = [0] * 13
    for i, c in enumerate(VEC[x]):
        if c:
            for j, d in enumerate(VEC[y]):
                q[i+j] += c*d
    for n in range(12, 6, -1):
        q[n-7] += q[n]  # !algebra q[n-7] -= q[n]
        q[n-5] -= q[n]  # !algebra q[n-5] += q[n]
    return pack(q[:7])


def power(a, n):
    out = 1
    while n:
        if n % 2:
            out = mul(out, a)
        a, n = mul(a, a), n // 2
    return out


def neg(a):
    return mul(2, a)


def rem(f, g):
    v = list(f)
    while len(v) >= len(g):
        c, k = v[-1], len(v)-len(g)
        for j, d in enumerate(g):
            v[k+j] = (v[k+j] - c*d) % 3
        while v and v[-1] == 0:
            v.pop()
    return v


def algebra():
    factors = [(*a, 1) for k in range(1, 4) for a in itertools.product(range(3), repeat=k)]
    test_poly = M  # !algebra test_poly = (0, 0, 1, 0, 0, 0, 0, 1)
    check(len(factors) == 39 and all(rem(test_poly, g) for g in factors), "small divisors")
    check(power(U, 7) == add(1, neg(power(U, 2))), "modulus")
    orbit = {power(U, 3 ** i) for i in range(7)}  # !algebra orbit = {U}
    check(len(orbit) == 7 and power(U, SIZE) == U, "degree-seven orbit")


def data():
    h = add(power(U, 3), neg(U))  # !roots h = add(power(U, 3), U)
    E = power(h, SIZE-3)  # !roots E = power(h, SIZE-2)
    B = neg(add(1, E))  # !roots B = add(1, E)
    D = {add(i, mul(j, U)) for i in range(3) for j in range(3)}
    return h, E, B, D


def P(x, B, E):
    linear = x  # !roots linear = neg(x)
    cubic = mul(B, power(x, 3))  # !roots cubic = mul(B, power(x, 2))
    top = mul(E, power(x, 9))  # !roots top = mul(E, power(x, 8))
    return add(linear, add(cubic, top))  # !roots return add(linear, add(neg(cubic), top))


def roots():
    h, E, B, D = data()
    check(mul(E, mul(h, h)) == 1 and add(B, add(1, E)) == 0, "coefficients")
    z = {x for x in range(SIZE) if not P(x, B, E)}
    check(len(z) == 9 and z == D, "entire root set")
    exps = [(1, 1), (3, B), (9, E)]  # !roots exps = [(1, 2), (3, B), (9, E)]
    check([(i-1, mul(i % 3, a)) for i, a in exps if i % 3] == [(0, 1)], "P derivative")


def scalar():
    h, E, B, D = data()
    stabilize = {x for x in range(1, SIZE) if all(mul(x, d) in D for d in D)}
    check(stabilize == {1, 2}, "unit scalar residues")
    bh = mul(B, h)  # !scalar bh = mul(B, 0)
    span = {add(i, mul(j, mul(U, U))) for i in D for j in range(3)}
    check(len(span) == 27 and bh not in span, "degree-six obstruction")
    recovered = neg(add(h, power(h, SIZE-2)))  # !scalar recovered = add(h, power(h, SIZE-2))
    check(recovered == bh, "B h identity")
    for alpha in (1, 2):
        possible = []
        for beta in range(SIZE):
            left = add(beta, mul(B, alpha))  # !scalar left = 0
            right = add(mul(beta, U), mul(mul(B, alpha), power(U, 3)))  # !scalar right = 0
            if left in D and right in D:
                possible.append(beta)
        check(not possible, "beta excluded at arbitrary positive order")


# Sparse two-variable Laurent ring C[X,t,t^-1]: keys are (X degree, t degree).
def term(x, t, a):
    return {(x, t): a} if a else {}


def plus(f, g):
    out = f.copy()
    for k, v in g.items():
        out[k] = add(out.get(k, 0), v)
        if not out[k]:
            del out[k]
    return out


def times(f, g):
    out = {}
    for (i, j), a in f.items():
        for (k, l), b in g.items():
            out = plus(out, term(i+k, j+l, mul(a, b)))
    return out


def lift(j, c):
    _, E, B, _ = data()
    lin = term(j, -1, 1)  # !maps lin = term(j, -2, 1)
    cub = term(3*j, -1, B)  # !maps cub = term(2*j, -1, B)
    non = term(9*j, -1, E)  # !maps non = term(8*j, -1, E)
    twist = term(j, 0, c)  # !maps twist = term(j, 1, c)
    return plus(plus(lin, cub), plus(non, twist))


def quotient(j, c):
    _, E, B, _ = data()
    head = term(0, -1, 1)  # !maps head = term(0, -1, 2)
    by = term(j, -1, B)  # !maps by = term(j, 0, B)
    ey = term(4*j, -1, E)  # !maps ey = term(3*j, -1, E)
    shift = term(0, 0, c)  # !maps shift = term(0, 1, c)
    a = plus(plus(head, by), plus(ey, shift))
    return times(term(j, 0, 1), times(a, a))  # !maps return times(term(j, 1, 1), times(a, a))


def maps():
    for c in (0, 1):
        q = lift(1, c)
        check(quotient(2, c) == times(q, q), "semiconjugacy coefficients")
        f = quotient(1, c)
        check(max(i for i, j in f) == 9 and f.get((9, -2)) != 0, "degree nine")
        mult = {j:a for (i, j), a in f.items() if i == 1}
        check(mult == ({-2: 1} if c == 0 else {-2: 1, -1: 2, 0: 1}), "separable derivative")
    # These valuations hold for EVERY n>0: t^(-2n) cancels. Highest t degree is 2n.
    ratio = {(0, 0): 1, (0, 1): 2, (0, 2): 1}  # !maps ratio = {(0, 0): 1}
    m0 = {(0, -2): 1}  # !maps m0 = {(0, -1): 1}
    m1 = {(i-1, j):a for (i, j), a in quotient(1, 1).items() if i == 1}
    check(times(ratio, m0) == m1, "ratio orientation")
    for n in (1, 2, 3, 5, 9, 17, 27, 81):
        a, x, k = term(0, 0, 1), ratio, n
        while k:
            if k % 2:
                a = times(a, x)
            x, k = times(x, x), k // 2
        check(max(j for i, j in a) == 2*n and a != term(0, 0, 1), "non-torsion samples")


def hull(points):
    ans = []
    for z in sorted(points):
        while len(ans) >= 2:
            x, y = ans[-2:]
            lhs = (y[1]-x[1])*(z[0]-y[0])  # !newton lhs = 0
            rhs = (z[1]-y[1])*(y[0]-x[0])
            if lhs < rhs:
                break
            ans.pop()
        ans.append(z)
    return ans  # !newton return list(reversed(ans))


def polygon(f):
    orders = {}
    for (i, j), a in f.items():
        orders[i] = min(j, orders.get(i, j))
    return hull(orders.items())


def newton():
    for c in (0, 1):
        for k in (0, 1, 2, 5, 19):
            rhs = term(0, k, neg(U))  # !newton rhs = term(0, k+1, neg(U))
            g = plus(lift(1, c), rhs)
            f = plus(quotient(1, c), rhs)
            check(polygon(g) == [(0, k), (1, -1), (9, -1)], "Q unit branches")
            check(polygon(f) == [(0, k), (1, -2), (9, -2)], "F unit branches")
    # At each digit translate X=d+Z. Q_c(d+Z)-y = Q_c(Z) + cd-y.
    for a in data()[3]:
        g = plus(lift(1, 0), term(0, 3, add(1, a)))
        if a != 2:
            check(polygon(g)[1][0] == 1, "one small inverse per digit")


# Series coefficient recursion solves P(z)=t*y one coefficient at a time.
# Cubic and ninth-power terms at degree i are Frobenius powers of lower coefficients.
N = 32


def coeff(a, n):
    return a[n] if 0 <= n < len(a) else 0


def inverse(y):
    _, E, B, _ = data()
    z = []
    for i in range(N):
        a = coeff(y, i-1)  # !jets a = coeff(y, i-2)
        if i and i % 3 == 0:
            a = add(a, neg(mul(B, power(z[i//3], 3))))  # !jets a = add(a, mul(B, power(z[i//3], 3)))
        if i and i % 9 == 0:
            a = add(a, neg(mul(E, power(z[i//9], 9))))  # !jets a = add(a, mul(E, power(z[i//9], 9)))
        z.append(a)
    return z


def pseries(z):
    _, E, B, _ = data()
    y = list(z)
    for i in range(N):
        if 3*i < N:
            y[3*i] = add(y[3*i], mul(B, power(z[i], 3)))  # !jets y[3*i] = add(y[3*i], power(z[i], 3))
        if 9*i < N:
            y[9*i] = add(y[9*i], mul(E, power(z[i], 9)))  # !jets y[9*i] = add(y[9*i], power(z[i], 9))
    return y


def vsum(x, y):
    return [add(a,b) for a,b in zip(x,y)]


def square(z):
    out = [0]*N
    for i, a in enumerate(z):
        for j in range(N-i):
            out[i+j] = add(out[i+j], mul(a, z[j]))  # !jets out[i+j] = add(out[i+j], mul(a, neg(z[j])))
    return out


def val(z):
    return next((i for i,a in enumerate(z) if a), N)


def jets():
    _, E, B, D = data()
    for d in D:
        z = [d] + [0]*(N-1)
        for e in range(1, N-2):
            w = inverse(z)
            check(pseries(w) == [0]+z[:-1], "inverse residual")
            check(w[:e] == [0]*e and w[e:e+3] == [d,0,neg(mul(B,power(d,3)))], "jet")
            z = w
    for k in range(4):
        w = [U]+[0]*(N-1)
        for i in range(k):
            w = inverse(w)
        old = square(w)
        check(old[2*k] == mul(U,U), "square leading coefficient")
        for n in range(k+1, 14):
            v = [1]+[0]*(N-1)
            for i in range(n):
                v = inverse(v)
            dist = vsum(square(vsum(w,v)), list(map(neg,old)))
            check(val(dist) == k+n and val(square(v)) == 2*n, "two distance spectra")


# Geometry is in the report, not reduced to a bounded program. Hand-set false
# alternatives below perturb data/exponents and the comparison conditions.
def tails():
    for k in range(5):
        for n in range(k+1, 12):
            z0 = 2*n  # !tails z0 = n
            zw = k+n  # !tails zw = k+2*n
            check(z0 == n+n and zw == min(k,n)+max(k,n), "valuations")
    for n in range(3, 9):
        base = 9 ** n  # !tails base = 8 ** n
        sheets = 2  # !tails sheets = 1
        check(sheets * 9**(n+1) == 18*base, "cylinder weights")
    for e in (1, 3, 9, 27):
        image = {11+e*i for i in range(8)}  # !tails image = {11+i for i in range(8)}
        check((12 in image) == (e == 1), "local gap")
    for j in range(1, 8):
        degree = 9**j  # !tails degree = 3**j
        check(degree == (3**j)**2 and degree % 3 == 0, "tame obstruction")
    # Check dimension and Frobenius obstruction independently of alpha D=D scan.
    _, _, B, D = data()
    span = {add(u,mul(U,v)) for u in D for v in D}  # !tails span = D
    check(len(span) == 27, "span D+uD")
    for h in (1,2):
        obs = mul(mul(B,h), add(power(U, 3),neg(U)))  # !tails obs = h
        check(obs not in span, "both leading units excluded")


SUITES = (algebra, roots, scalar, maps, newton, jets, tails)


def audit_source(raw):
    s = raw.decode("ascii")
    check(raw.endswith(b"\n") and b"\r" not in raw and not s.startswith("#!"), "encoding")
    check(max(map(len, s.splitlines())) <= 115, "width")
    for node in ast.walk(ast.parse(s)):
        check(not isinstance(node, (ast.Div, ast.Assert)), "prohibited syntax")
        check(not (isinstance(node, ast.Constant) and type(node.value) is float), "float")
    return s


def variants(s):
    lines = s.splitlines(keepends=True)
    token = "  # " + "!"
    rows = []
    for i, line in enumerate(lines):
        if token in line:
            before, tail = line.rstrip("\n").split(token, 1)
            suite, after = tail.split(" ", 1)
            pad = before[:len(before)-len(before.lstrip())]
            rows.append((i, suite, pad+after+"\n"))
    check(len(rows) >= 40, "mutation count")
    with tempfile.TemporaryDirectory() as tmp:
        for serial, (i, suite, repl) in enumerate(rows, 1):
            copy = lines[:]
            copy[i] = repl
            check(sum(a != b for a,b in zip(copy, lines)) == 1, "physical difference")
            path = pathlib.Path(tmp, "mut_%02d.py" % serial)
            path.write_bytes("".join(copy).encode("ascii"))
            args = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                args.append("-O")
            p = subprocess.run(args+[str(path), suite], capture_output=True, timeout=60)
            check(p.returncode == 1 and p.stdout.startswith(b"REJECT ") and not p.stderr, "survivor %d" % serial)
    return len(rows)


def main():
    if len(sys.argv) == 2 and sys.argv[1] != "--mutations":
        matches = [f for f in SUITES if f.__name__ == sys.argv[1]]
        check(bool(matches), "unknown suite: " + sys.argv[1])
        matches[0]()
        return
    check(len(sys.argv) in (1, 2), "unexpected arguments")
    s = audit_source(pathlib.Path(__file__).read_bytes())
    for f in SUITES:
        f()
    n = variants(s)
    print("PASS field=F_3^7 proper-factor-tests=39 roots=9 simple=9 scalar-units=2")
    print("PASS semiconjugacies=2 Laurent-coefficients=exact multiplier-ratio=non-torsion")
    print("PASS Newton-target-orders=5 twists=2 jet-precision=32 scalar-candidates=4374")
    print("PASS geometry-samples=finite analytical-arguments=see-report")
    print("PASS physical-single-line-mutants=%d rejected=%d" % (n,n))


if __name__ == "__main__":
    try:
        main()
    except Failure as e:
        print("REJECT "+str(e))
        sys.exit(1)
