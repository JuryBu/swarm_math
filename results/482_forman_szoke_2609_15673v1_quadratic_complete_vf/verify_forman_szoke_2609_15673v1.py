"""Finite exact certificates accompanying a dimension-by-dimension disproof."""
import ast
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Rejection(Exception):
    pass


def check(test, msg):
    if not test:
        raise Rejection(msg)


# Sparse polynomials; exponent zero is time, the remaining exponents are independent initial values.
def var(n, i):
    e = tuple(int(j == i) for j in range(n))
    return {e: 1}


def plus(*ps):
    out = {}
    for p in ps:
        for e, a in p.items():
            out[e] = out.get(e, 0) + a
    return {e: a for e, a in out.items() if a}


def times(p, q):
    out = {}
    for i, a in p.items():
        for j, b in q.items():
            k = tuple(x + y for x, y in zip(i, j))
            out[k] = out.get(k, 0) + a * b
    return {e: a for e, a in out.items() if a}


def scale(a, p):
    return {e: a * c for e, c in p.items() if a * c}


def dif(p):
    return {(e[0]-1,) + e[1:]: e[0] * a for e, a in p.items() if e[0]}


def integ(p):
    return {(e[0]+1,) + e[1:]: a * F(1, e[0]+1) for e, a in p.items()}


def zero_time(p):
    return {e: a for e, a in p.items() if not e[0]}


def clear_eq(p, q, name):
    # Compare integer coefficient vectors after clearing one common denominator.
    den = 1
    for a in list(p.values()) + list(q.values()):
        den = math.lcm(den, F(a).denominator)
    l, r = scale(den, p), scale(den, q)
    check(all(F(x).denominator == 1 for x in list(l.values()) + list(r.values())), "integrality")
    check(l == r, name)


def geom():
    n = 4
    t, a, b, c = (var(n, i) for i in range(n))
    a2 = times(a, a)  # MUT: a2 = times(a, b)
    b2 = times(b, b)  # MUT: b2 = times(b, a)
    t2 = times(t, t)  # MUT: t2 = times(t, a)
    t3 = times(t, t2)  # MUT: t3 = times(b, t2)
    y = plus(b, times(a2, t))  # MUT: y = plus(a, times(a2, t))
    m = times(t2, times(b, a2))  # MUT: m = times(t2, times(a, a2))
    h = scale(F(1, 3), times(t3, times(a2, a2)))  # MUT: h = scale(F(1, 2), times(t3, times(a2, a2)))
    z = plus(c, times(b2, t), m, h)  # MUT: z = plus(c, times(b2, t), h)
    check(zero_time(y) == b and zero_time(z) == c, "chain initial value")
    clear_eq(dif(y), times(a, a), "chain second coordinate")
    clear_eq(dif(z), times(y, y), "chain third coordinate")
    # F=(0,x^2,yz), flow c*E; E=exp(H), formal differential identity E'=H'E.
    h1 = times(b, t)  # MUT: h1 = times(c, t)
    h2 = scale(F(1, 2), times(a2, t2))  # MUT: h2 = scale(F(1, 3), times(a2, t2))
    expo = plus(h1, h2)  # MUT: expo = plus(h1, scale(-1, h2))
    clear_eq(dif(expo), y, "exponential logarithmic derivative")
    check(zero_time(expo) == {}, "exponential initial exponent")
    rot = ((0, -1), (1, 0))  # MUT: rot = ((0, 1), (1, 0))
    check(mm(rot, rot) == [[-1, 0], [0, -1]], "trigonometric generator")


def family():
    for k in range(1, 5):
        n = k + 2
        constants = [var(n, j) for j in range(1, n)]
        flow = [constants[0]]  # MUT: flow = [constants[-1]]
        for j in range(1, len(constants)):
            acc = times(flow[-1], flow[-1])  # MUT: acc = times(flow[-1], constants[0])
            p = plus(constants[j], integ(acc))  # MUT: p = plus(constants[0], integ(acc))
            flow.append(p)
        for j, f in enumerate(flow):
            check(zero_time(f) == constants[j], "chain flag initial values")
            rhs = times(flow[j-1], flow[j-1]) if j else {}
            clear_eq(dif(f), rhs, "chain flag polynomial ODE")
            check(max(i[0] for i in f) == (1 << j)-1, "chain time degree")
        # Products of spans can be calculated by supports, since basis pair products here are unit or zero.
        s = set(range(k+1))
        for r in range(k+1):
            nxt = {i+1 for i in s if i < k}  # MUT: nxt = {i for i in s if i < k}
            check(nxt == set(range(r+1, k+1)), "derived support")
            s = nxt
        weights = [1 << j for j in range(k+1)]  # MUT: weights = [1+j for j in range(k+1)]
        check(all(weights[j+1] == 2*weights[j] for j in range(k)), "binary tree weights")


def prod(table, u, v):
    out = [0] * len(u)
    for i, j, w, c in table:
        sym = u[i]*v[j]
        if i != j:
            sym += u[j]*v[i]
        out[w] += c*sym
    return tuple(out)


def basis(n):
    return [tuple(int(i == j) for j in range(n)) for i in range(n)]


def ctest(tab, n):
    base = basis(n)
    vals = [prod(tab, u, v) for u in base for v in base]
    return not any(any(prod(tab, a, b)) for a in vals for b in vals)


def algebra():
    half = F(1, 2)
    squares = [(0, 0, 1, 1), (1, 1, 2, 1)]  # MUT: squares = [(0, 0, 1, 1), (0, 1, 2, 1)]
    shear = [(0, 0, 1, 1)]  # MUT: shear = [(0, 0, 0, 1)]
    over = [(0, 1, 1, half)]  # MUT: over = [(0, 1, 1, 1)]
    mixed = [(0, 0, 1, 1), (1, 2, 2, half)]  # MUT: mixed = [(0, 0, 1, 1), (0, 2, 2, half)]
    e, f, g = basis(3)
    check(prod(squares, e, e) == f and prod(squares, f, f) == g, "derived square witness")
    check([ctest(q, 3) for q in [[], shear, over, squares, mixed]] == [True, True, True, False, False],
          "universal four-linear C test")
    check(prod(over, e, f) == (0, half, 0), "exponential polarization")
    check(prod(mixed, f, g) == (0, 0, half), "mixed polarization")
    # A six-variable negative control: diagonal composition vanishes, four-linear condition does not.
    diag = [(0, 0, 2, 1), (0, 1, 3, half), (1, 1, 4, 1), (2, 4, 5, half), (3, 3, 5, -1)]
    n = 3
    a, b = var(n, 1), var(n, 2)
    mid = times(a, b)  # MUT: mid = times(a, a)
    last = times(b, b)  # MUT: last = times(a, b)
    det = plus(times(times(a, a), last), scale(-1, times(mid, mid)))  # MUT: det = times(mid, mid)
    check(not det and not ctest(diag, 6), "Veronese polarization trap")
    # Associative truncation: positive powers of U modulo U^r.
    for r in range(2, 11):
        tab = [(i, j, i+j+1, 1) for i in range(r-1) for j in range(i, r-1) if i+j+1 < r-1]
        check(ctest(tab, r-1) == (r <= 4), "truncated ideal threshold")
        x = basis(r-1)[0]
        p = x
        for d in range(1, r):
            check(p == basis(r-1)[d-1], "nonzero truncated power")
            p = prod(tab, p, x)  # MUT: p = prod(tab, p, p)
        check(not any(p), "zero truncated power")


def truncate_flow():
    # Ring coordinates are coefficients of U,...,U^(r-1) modulo U^r.
    for r in range(2, 7):
        t = var(r, 0)
        coeff = [var(r, i) for i in range(1, r)]
        def mul(u, v):
            return [plus(*(times(u[i], v[j-1-i]) for i in range(j))) for j in range(r-1)]
        power = coeff
        timepower = {(0,)*r: 1}
        traj = [{} for _ in coeff]
        for j in range(1, r):
            term = [times(timepower, u) for u in power]  # MUT: term = [times(t, u) for u in power]
            traj = [plus(u, v) for u, v in zip(traj, term)]
            power = mul(power, coeff)  # MUT: power = mul(power, power)
            timepower = times(timepower, t)  # MUT: timepower = times(timepower, times(t, t))
        check(not any(power), "truncation length")
        for p0, p, rhs in zip(coeff, traj, mul(traj, traj)):
            clear_eq(zero_time(p), p0, "truncated ring initial data")
            clear_eq(dif(p), rhs, "truncated ring polynomial ODE")


def mm(a, b):
    return [[sum(x*y for x, y in zip(r, c)) for c in zip(*b)] for r in a]


def pencil():
    # Symbolically apply L^3 to generic (p,q,r). Nonzero L_A L_B on e_1 obstructs a strict flag.
    a, b, p, q, r = (var(5, i) for i in range(5))
    def act(u, v, w):
        l = times(a, v)  # MUT: l = times(b, v)
        m = plus(times(b, u), times(a, w))  # MUT: m = plus(times(b, u), times(b, w))
        h = scale(-1, times(b, v))  # MUT: h = times(b, v)
        return l, m, h
    once = act(p, q, r)
    twice = act(*once)
    thrice = act(*twice)
    check(any(twice) and not any(thrice), "nilpotent pencil")
    # Exact affine-time flow for arbitrary base a,b: v+tLv+(t^2/2)L^2v.
    # Here an additional independent leading exponent is adjoined to each monomial.
    def lift(poly):
        return {(0,)+key: value for key, value in poly.items()}
    t = var(6, 0)
    t2 = times(t, t)
    out = [plus(lift(x), times(t, lift(y)), scale(F(1, 2), times(t2, lift(z))))
           for x, y, z in zip((p, q, r), once, twice)]
    X, Y, Z = out
    rhs = [times(lift(a), Y), plus(times(lift(b), X), times(lift(a), Z)), scale(-1, times(lift(b), Y))]
    for x, y in zip(out, rhs):
        clear_eq(dif(x), y, "polynomial pencil flow")
    A = [[0, 1, 0], [0, 0, 1], [0, 0, 0]]  # MUT: A = [[0, 0, 0], [0, 0, 1], [0, 0, 0]]
    B = [[0, 0, 0], [1, 0, 0], [0, -1, 0]]  # MUT: B = [[0, 0, 0], [0, 0, 0], [0, -1, 0]]
    check([row[0] for row in mm(A, B)] == [1, 0, 0], "unbounded alternating pencil word")


def planar():
    # Three necessary-case certificates. General necessity uses the binary cubic and eigenline proof.
    n = 6
    x, y, a, b, c, d = (var(n, j) for j in range(n))
    P = times(x, plus(times(a, x), times(b, y)))  # MUT: P = times(y, plus(times(a, x), times(b, y)))
    Q = times(x, plus(times(c, x), times(d, y)))  # MUT: Q = times(x, plus(times(d, x), times(c, y)))
    det = plus(times(x, Q), scale(-1, times(y, P)))  # MUT: det = plus(times(x, Q), times(y, P))
    term1 = times(c, times(x, x))  # MUT: term1 = times(b, times(x, x))
    term2 = times(plus(d, scale(-1, a)), times(x, y))  # MUT: term2 = times(plus(a, d), times(x, y))
    term3 = scale(-1, times(b, times(y, y)))  # MUT: term3 = times(b, times(y, y))
    clear_eq(det, times(x, plus(term1, term2, term3)), "common-factor eigenline cubic")
    # Rank-one F=(0,a x^2+b xy), with shift b*y+a*x removing the inhomogeneous term if b != 0.
    f = plus(times(a, times(x, x)), times(b, times(x, y)))  # MUT: f = times(a, times(x, x))
    v = plus(times(b, y), times(a, x))  # MUT: v = plus(times(a, y), times(b, x))
    clear_eq(times(b, f), times(times(b, x), v), "rank-one diagonal normal form")
    # gcd case, defective invertible Jordan with l=x; no idempotent, but x'=x^2.
    jq = plus(times(x, y), times(x, x))  # MUT: jq = times(x, y)
    jdet = plus(times(x, jq), scale(-1, times(y, times(x, x))))  # MUT: jdet = times(x, jq)
    clear_eq(jdet, times(x, times(x, x)), "unique degenerate Jordan direction")
    # On nonzero idempotent, 1/(1-t) has numerator derivative identity and a nonremovable pole.
    t = var(2, 0)
    one = {(0, 0): 1}
    den = plus(one, scale(-1, t))  # MUT: den = plus(one, t)
    clear_eq(scale(-1, dif(den)), one, "radial Riccati denominator")
    # Slice reduction in dimension three: u'=a*u+b*v+c, v'=u^2+d*u-a*v+e.
    u, v, a, b, c, d, e = (var(7, j) for j in range(7))
    du = plus(times(a, u), times(b, v), c)  # MUT: du = plus(times(a, u), times(b, v))
    dv = plus(times(u, u), times(d, u), scale(-1, times(a, v)), e)  # MUT: dv = plus(times(u, u), e)
    ddu = plus(times(a, du), times(b, dv))  # MUT: ddu = plus(times(b, du), times(a, dv))
    linear = times(plus(times(a, a), times(b, d)), u)  # MUT: linear = times(times(a, a), u)
    const = plus(times(a, c), times(b, e))  # MUT: const = times(b, e)
    clear_eq(ddu, plus(times(b, times(u, u)), linear, const), "quadratic slice degree obstruction")


def suite():
    geom()
    family()
    algebra()
    truncate_flow()
    planar()
    pencil()


def mutations():
    data = Path(__file__).read_bytes()
    check(b"\r" not in data and data.isascii(), "format")
    lines = data.decode("ascii").splitlines(keepends=True)
    check(max(map(len, [s.rstrip("\n") for s in lines])) <= 115, "line limit")
    tree = ast.parse(data)
    check(not any(isinstance(n, (ast.Assert, ast.Div)) for n in ast.walk(tree)), "syntax restriction")
    check(not any(isinstance(n, ast.Constant) and type(n.value) is float for n in ast.walk(tree)), "float")
    mark = "  # " + "MUT: "
    count = 0
    with tempfile.TemporaryDirectory() as td:
        for i, line in enumerate(lines):
            if mark not in line:
                continue
            before, after = line.rstrip("\n").split(mark)
            indent = before[:len(before)-len(before.lstrip())]
            change = indent + after + "\n"
            check(change.strip() != before.strip(), "ineffective source edit")
            copy = lines[:]
            copy[i] = change
            name = Path(td, "variant_%02d.py" % i)
            name.write_bytes("".join(copy).encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            run = subprocess.run([sys.executable] + flags + [str(name)], capture_output=True)
            check(run.returncode == 2 and run.stdout.startswith(b"REJECT: ") and not run.stderr,
                  "unrejected mathematical edit on line %d" % (i+1))
            count += 1
    check(count >= 35, "mutation count")
    print("Physical one-site mutants: %d/%d mathematical rejections; child stderr = 0 bytes" % (count, count))


def main():
    suite()
    print("PASS: polarized products, global subspace obstruction, diagonal trap; planar cases.")
    print("PASS: integral polynomial ODE identities after clearing denominators; flags k=1..4.")
    print("PASS: ordinary nilindex r=2..10, exponential exponent, rotation, 3D slice, joint pencil.")
    if sys.argv[1:] == ["--mutations"]:
        mutations()
    elif sys.argv[1:]:
        raise Rejection("unsupported argument")


if __name__ == "__main__":
    try:
        main()
    except Rejection as exc:
        print("REJECT: " + str(exc))
        sys.exit(2)
