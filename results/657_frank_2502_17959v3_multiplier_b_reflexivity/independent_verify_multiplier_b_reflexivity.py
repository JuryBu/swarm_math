"""Exact Gaussian integer matrix checks; finite tests are not proofs about norm completions."""
import itertools
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

O, U, J = (0, 0), (1, 0), (0, 1)
Z = (O,) * 4
UNITS = tuple(tuple(U if n == k else O for n in range(4)) for k in range(4))
P, E12, E21, R = UNITS


def check(ok, label):
    if not ok:
        raise ValueError(label)


def plus(a, b):
    return a[0] + b[0], a[1] + b[1]


def neg(a):
    return -a[0], -a[1]


def times(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def bar(a):
    return a[0], -a[1]


def sq(a):
    return a[0] ** 2 + a[1] ** 2


def add(a, b):
    return tuple(plus(s, t) for s, t in zip(a, b))


def scale(s, a):
    return tuple(times(s, x) for x in a)


def adj(a):
    return tuple(bar(a[k]) for k in (0, 2, 1, 3))


def mul(a, b):
    return tuple(plus(times(a[2*i], b[j]), times(a[2*i+1], b[j+2])) for i in range(2) for j in range(2))


ONE = add(P, R)
IM = scale(J, ONE)
GRID = tuple(itertools.product((O, U), repeat=4))
FAMILY = (P, R, E12, E21, ONE, IM, add(IM, E21), add(E12, scale(J, P)), add(ONE, scale(J, E12)))


def hat(x, y):
    return mul(adj(x), y)


def f_action(d, fy):
    return mul(adj(d), fy)


def ev(x, g):
    return adj(hat(g, x))


def eval_action(i, wx):
    return mul(adj(i), wx)


def test_duals():
    n = 0
    for x, y, d in itertools.product(FAMILY, repeat=3):
        check(hat(mul(x, d), y) == f_action(d, hat(x, y)), "dual action")
        check(hat(x, mul(y, d)) == mul(hat(x, y), d), "right linearity")
        check(ev(x, y) == mul(adj(x), y), "evaluation star")
        check(ev(x, mul(y, d)) == mul(ev(x, y), d), "bidual input linearity")
        check(ev(mul(x, d), y) == eval_action(d, ev(x, y)), "bidual scalar")
        check(hat(scale(J, x), y) == scale(bar(J), hat(x, y)), "conjugate scalars")
        n += 1
    return n


def tail_b(v):
    a, b = v
    return all(b[k] == O for k in (1, 2, 3))


def prod2(s, t):
    return mul(s[0], t[0]), mul(s[1], t[1])


def annihilates(u, d):
    return prod2(u, d) == (Z, Z)


def test_slice():
    # Two parity tails in the corona of c0(M2); target subalgebra M2 + Cp.
    cbasis = tuple((v, Z) for v in UNITS) + tuple((Z, v) for v in UNITS)
    dbasis = cbasis[:4] + ((Z, P),)
    counts = [0, 0, 0]
    for u in itertools.product(GRID, repeat=2):
        s = tuple(adj(v) for v in u)
        sliced = all(tail_b(prod2(s, c)) for c in cbasis)
        gram_b = tail_b(prod2(s, u))
        gram_ideal = prod2(s, u)[1] == Z
        left = all(annihilates(u, d) for d in dbasis)
        check(sliced == (u[1] == Z), "range into ambient ideal")
        check(sliced == gram_ideal, "Paschke Gram support")
        check(not sliced or gram_b, "Gram in coefficients")
        check(left == (u[0] == Z and u[1][0] == O and u[1][2] == O), "left annihilator")
        check((left and sliced) == (u == (Z, Z)), "separation in quotient")
        counts = [s + v for s, v in zip(counts, (sliced, left, left and sliced))]
    check(counts == [16, 4, 1], "quotient counts")
    check(annihilates((Z, E12), (Z, P)) and mul(P, E12) != Z, "one sided witness")
    # Arbitrary head M2 contributes to X in both submodules.
    return tuple(counts)


def in_a(t):
    a, b = t
    return a == b and a[1:] == (O, O, O)


def in_c(t):
    a, b = t
    return a[0] == b[0] and a[1:3] == b[1:3] == (O, O)


def in_l(t):
    a, b = t
    return a[0] == b[0] and a[2] == b[2] == O


def conductor(l, t):
    return in_c(prod2(l, t))


def gamma(l, t):
    return tuple(adj(v) for v in prod2(l, t))


def test_conductor():
    # Period-two quotient at infinity; unrestricted finite heads in the original sequence algebra.
    ap = (P, P)
    vs = tuple(itertools.product(GRID, repeat=2))
    ls = tuple(v for v in vs if in_a(prod2(v, ap)))
    cs = tuple(v for v in ls if in_a(prod2(ap, v)))
    check(set(ls) == {v for v in vs if in_l(v)}, "left multiplier triangularity")
    check(set(cs) == {v for v in vs if in_c(v)}, "two sided multipliers")
    ks = tuple(t for t in cs if all(conductor(l, t) for l in ls))
    check(set(ks) == {v for v in vs if in_a(v)}, "conductor side")
    check((len(ls), len(cs), len(ks)) == (32, 8, 2), "tail dimensions over binary grid")
    for t, l in itertools.product(ks, ls):
        check(tuple(adj(v) for v in gamma(l, t)) == prod2(l, t), "extension star")
        for c in cs:
            left = prod2(tuple(adj(v) for v in c), l)
            check(gamma(left, t) == prod2(gamma(l, t), c), "Gamma twisted linearity")
    # At a finite head there is no coordinate constraint. Sample complex entries too.
    for l, t, a in itertools.product(FAMILY, repeat=3):
        f = adj(gamma((l, l), (t, t))[0])
        check(mul(f, a) == mul(l, mul(t, a)), "functional extension")
    return len(ls), len(cs), len(ks)


def trace_gram(a):
    return sum(sq(z) for z in a)


def det(a):
    return plus(times(a[0], a[3]), neg(times(a[1], a[2])))


def spec_pair(a):
    tr = trace_gram(a)
    return tr, tr * tr - 4 * sq(det(a))


def root_leq(a, u, b, v):
    # Compare a + sqrt(u) <= b + sqrt(v) using nonnegative squarings only.
    d = b - a
    if d >= 0:
        h = u - d * d - v
        return h <= 0 or h * h <= 4 * d * d * v
    h = v - d * d - u
    return h >= 0 and h * h >= 4 * d * d * u


def valid_norm(lhs, z, k):
    a, u = spec_pair(lhs)
    b, v = spec_pair(z)
    return root_leq(a, u, k * b, k * k * v)


def extval(g, f):
    return mul(adj(g), f)


def extout(g, x, t, c):
    return add(hat(g, x), mul(t, c))


def den(x, f, c):
    return add(x, mul(f, c))


def compress(h, a, b):
    return mul(adj(a), mul(h, b))


def test_norm():
    n = 0
    for a, b in itertools.product(range(5), repeat=2):
        for i, j in itertools.product(range(5), repeat=2):
            check(root_leq(a, i*i, b, j*j) == (a+i <= b+j), "exact radical comparison")
    check(not valid_norm(ONE, Z, 9), "zero denominator")
    rank1 = (E12, scale(J, E21), add(P, scale(J, E12)), add(E12, scale(J, R)))
    for g, f, x, c in itertools.product(rank1, FAMILY, FAMILY, FAMILY):
        k = trace_gram(g)
        check(det(g) == O, "rank-one norm scale")
        t = extval(g, f)
        z = den(x, f, c)
        v = extout(g, x, t, c)
        check(v == hat(g, z), "one vector extension identity")
        check(valid_norm(v, z, k), "operator norm inequality")
        check(extout(g, scale((-1, 0), f), t, ONE) == Z, "unique t at zero relation")
        check(adj(t) == hat(f, g), "one vector Paschke value")
        check(adj(extval(mul(g, c), f)) == mul(adj(t), c), "one vector right linear map")
        n += 1
    for h in FAMILY + GRID:
        for i, j in itertools.product(range(2), repeat=2):
            a, b = UNITS[2*i], UNITS[2*j]
            check(compress(h, a, b) == scale(h[2*i+j], P), "Gram corners recover coefficients")
        for e, s in itertools.product(FAMILY, repeat=2):
            check(compress(hat(h, h), e, s) == hat(mul(h, e), mul(h, s)), "Gram compression")
    return n


def run():
    return test_duals(), test_slice(), test_conductor(), test_norm()


# Each entry replaces exactly one line of executable mathematical code, not a test expectation.
MUT = (
    ("return mul(adj(x), y)", "return mul(x, y)"),
    ("return mul(adj(d), fy)", "return mul(fy, adj(d))"),
    ("return adj(hat(g, x))", "return hat(g, x)"),
    ("return mul(adj(i), wx)", "return mul(i, wx)"),
    ("return prod2(u, d) == (Z, Z)", "return prod2(d, u) == (Z, Z)"),
    ("sliced = all(tail_b(prod2(s, c)) for c in cbasis)", "sliced = tail_b(s)"),
    ("gram_ideal = prod2(s, u)[1] == Z", "gram_ideal = gram_b"),
    ("return a[0] == b[0] and a[2] == b[2] == O", "return a[0] == b[0] and a[1] == b[1] == O"),
    ("return in_c(prod2(l, t))", "return in_c(prod2(t, l))"),
    ("return tuple(adj(v) for v in prod2(l, t))", "return tuple(adj(v) for v in prod2(t, l))"),
    ("return mul(adj(g), f)", "return mul(f, adj(g))"),
    ("return add(hat(g, x), mul(t, c))", "return add(hat(g, x), mul(c, t))"),
    ("return add(x, mul(f, c))", "return add(x, mul(c, f))"),
    ("return mul(adj(a), mul(h, b))", "return mul(a, mul(h, b))"),
    ("return h >= 0 and h * h >= 4 * d * d * u", "return h >= 0 or h * h >= 4 * d * d * u"),
    ("return root_leq(a, u, k * b, k * k * v)", "return root_leq(a, u, b, v)"),
)


def flags():
    return sys.flags.optimize, int(sys.flags.no_site), int(sys.dont_write_bytecode)


def mutate():
    src = Path(__file__).read_bytes().decode("ascii").splitlines(keepends=True)
    op, ns, nb = flags()
    args = [sys.executable] + ["-B"] * nb + ["-S"] * ns + ["-O"] * op
    n = 0
    with tempfile.TemporaryDirectory() as d:
        for k, (before, after) in enumerate(MUT, 1):
            where = [i for i, s in enumerate(src) if s.strip() == before]
            check(len(where) == 1, "replacement location")
            i, = where
            dest = list(src)
            dest[i] = dest[i].replace(before, after)
            check(sum(a != b for a, b in zip(src, dest)) == 1, "one changed line")
            f = Path(d).joinpath("mut_%02d.py" % k)
            f.write_bytes("".join(dest).encode("ascii"))
            rr = subprocess.run(args + [os.fspath(f), "--physical", str(flags())], capture_output=True)
            good = rr.returncode == 3 and not rr.stdout and rr.stderr.startswith(b"ValueError: ")
            check(good, "surviving or invalid mutant %d %r %r" % (k, rr.stdout, rr.stderr))
            print("M%02d" % k, rr.stderr.decode("utf-8").strip())
            n += 1
    print("physical one-line mathematical mutants killed:", n)


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--physical":
        if str(flags()) != sys.argv[2]:
            raise RuntimeError("child flags mismatch")
        try:
            run()
        except ValueError as exc:
            print("ValueError:", str(exc), file=sys.stderr)
            sys.exit(3)
    else:
        if sys.argv[1:] not in ([], ["--mutate"]):
            raise ValueError("usage: [--mutate]")
        print("duals, slice, conductor, one-vector:", run())
        if sys.argv[1:]:
            mutate()
