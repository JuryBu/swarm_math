"""Exact local jet experiment. All coordinates and rational values are defined below."""
import hashlib
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(ok, what):
    if not ok:
        raise ValueError("failed: " + what)


def plus(*terms):
    out = {}
    for p in terms:
        for e, c in p.items():
            out[e] = out.get(e, 0) + c
    return {e: c for e, c in out.items() if c}


def sc(p, c):
    return {e: c * a for e, a in p.items()} if c else {}


def mul(p, q):
    out = {}
    for b, c in p.items():
        for a, v in q.items():
            e = tuple(x + y for x, y in zip(a, b))
            out[e] = out.get(e, 0) + c * v
    return {e: c for e, c in out.items() if c}


def der(p, i):
    out = {}
    for e, c in p.items():
        if e[i]:
            f = list(e)
            f[i] -= 1
            out[tuple(f)] = c * e[i]
    return out


def transfer(p, a, b):
    out = {}
    for e, c in p.items():
        if e[b]:
            f = list(e)
            f[a] += 1
            f[b] -= 1
            out[tuple(f)] = c * e[b]
    return out


def ladder(m, p, rev=False):
    return plus(*(transfer(p, i, m + i) if rev else transfer(p, m + i, i) for i in range(m)))


def homogeneous(p, k):
    return {e: c for e, c in p.items() if sum(e) == k}


def R(m, k, d, p):
    h = d + 2 - k
    q, total, den = p, {}, 1
    for j in range(k):
        den *= (j + 1) * (h + j)
        term = q
        for _ in range(j + 1):
            term = ladder(m, term, True)
        total = plus(total, sc(term, Q((-1) ** j, den)))
        q = ladder(m, q)
    return total


def project(m, k, d, p):
    return plus(p, sc(R(m, k, d, ladder(m, p)), -1)) if k else p


@lru_cache(None)
def compositions(m, k):
    if m == 1:
        return [(k,)]
    return [(i,) + e for i in range(k + 1) for e in compositions(m - 1, k - i)]


def mons(m, a, b):
    return [x + y for x in compositions(m, a) for y in compositions(m, b)]


def symbol(m, k, d):
    # Column elimination solves T in monomial coordinates; no right-inverse formula used here.
    piv, free, ker = {}, [], []
    for e in mons(m, k, d):
        origin = {e: 1}
        residual = ladder(m, origin)
        while residual:
            i = min(residual)
            if i not in piv:
                v = Q(1, residual[i])
                piv[i] = sc(residual, v), sc(origin, v)
                break
            a, b = piv[i]
            v = -residual[i]
            residual, origin = plus(residual, sc(a, v)), plus(origin, sc(b, v))
        else:
            free.append(e)
            ker.append(origin)
            check(not ladder(m, origin), "null vector")
    return free, ker


def unit(n, i):
    return {tuple(int(j == i) for j in range(n)): 1}


def space(m, d):
    slices, basis, offsets = [], [], []
    for k in range(d + 2):
        free, ker = symbol(m, k, d)
        n = math.comb(m + k - 1, k) * math.comb(m + d - 1, d)
        target = mons(m, k - 1, d + 1) if k else []
        check(len(free) == n - len(target), "full row rank")
        for e in mons(m, k, d):
            p = {e: 1}
            for t, value in ladder(m, p).items():
                norme = math.prod(math.factorial(a) for a in e)
                normt = math.prod(math.factorial(a) for a in t)
                dual = ladder(m, {t: 1}, True)
                check(dual.get(e, 0) * norme == value * normt, "Fischer adjoint")
        for t in target:
            v = {t: 1}
            right = R(m, k, d, v)
            check(ladder(m, right) == v and not project(m, k, d, right), "natural section")
            s = ladder(m, v, True)
            comm = plus(ladder(m, s), sc(ladder(m, ladder(m, v), True), -1))
            check(comm == sc(v, d + 2 - k), "Euler commutator")
        for v in ker:
            check(project(m, k, d, v) == v, "projector on kernel")
        if k <= d:
            offsets.append(len(basis))
            slices.append(free)
            basis.extend((k, v) for v in ker)
        else:
            check(not ker, "finite closure")
    n = math.factorial(m + d - 1) * math.factorial(m + d)
    den = math.factorial(m - 1) * math.factorial(m) * math.factorial(d) * math.factorial(d + 1)
    check(len(basis) * den == n, "rank sum")
    return slices, basis, offsets


def metric(m):
    n = 2 * m
    zero = (0,) * n
    one = {zero: 1}
    x, y = unit(n, 0), unit(n, 1)
    xx = mul(x, x)
    h = plus(one, x, xx, mul(xx, x))
    g = [[{} for _ in range(m)] for _ in range(m)]
    gi = [[{} for _ in range(m)] for _ in range(m)]
    g[0][1] = g[1][0] = gi[0][1] = gi[1][0] = one
    g[1][1], gi[0][0] = h, sc(h, -1)
    if m == 3:
        g[2][2] = gi[2][2] = one
    line = [plus(one, y), plus(sc(one, 2), sc(x, 3), xx), plus(sc(one, 4), mul(x, y), xx, sc(x, 2), sc(y, 3))][:m]
    gamma = {}
    for t, i, j in itertools.product(range(m), repeat=3):
        check(plus(*(mul(g[i][a], gi[a][j]) for a in range(m))) == (one if i == j else {}), "inverse metric")
        p = {}
        for a in range(m):
            dg = plus(der(g[a][j], i), der(g[a][i], j), sc(der(g[i][j], a), -1))
            p = plus(p, sc(mul(gi[t][a], dg), Q(1, 2)))
        if p:
            gamma[t, i, j] = p
    curv = plus(der(gamma[0, 1, 0], 0), sc(der(gamma.get((0, 0, 0), {}), 1), -1))
    for t in range(m):
        p = mul(gamma.get((0, 0, t), {}), gamma.get((t, 1, 0), {}))
        q = mul(gamma.get((0, 1, t), {}), gamma.get((t, 0, 0), {}))
        curv = plus(curv, p, sc(q, -1))
    check(curv == plus(one, sc(x, 3)), "nonconstant metric curvature")
    exterior = [[plus(der(line[j], i), sc(der(line[i], j), -1)) for j in range(m)] for i in range(m)]
    raised = lambda i, j: plus(*(mul(mul(gi[i][a], gi[j][b]), exterior[a][b])
                                 for a, b in itertools.product(range(m), repeat=2)))
    divergence = plus(*(der(raised(i, 1), i) for i in range(m)))
    check(divergence == sc(one, -2), "nonzero codifferential")
    # Gauge multiplier e^f, f=log(2)+linear+quadratic; at the point e^f=2.
    f = plus(*(sc(unit(n, i), i + 1) for i in range(m)), xx, mul(x, y))
    return gamma, line, exterior, f


def multipliers(m, gamma, line, order):
    v = [unit(2 * m, m + i) for i in range(m)]
    ops = [({}, t) for t in range(m)] + [({}, -1)]
    for t, i, j in gamma:
        ops[t] = plus(ops[t][0], mul(gamma[t, i, j], mul(v[i], v[j]))), t
    ops[-1] = plus(*(mul(l, w) for l, w in zip(line, v))), -1

    def sliceop(r, a):
        result = []
        for p, t in ops:
            q = der(p, a) if a >= 0 else p
            result.append(({e: c for e, c in q.items() if sum(e[:m]) == r}, t))
        return result
    return [[sliceop(r, a) for r in range(order + 1)] for a in range(-1, m)]


def operate(ops, p, m):
    return plus(*(mul(q, der(p, m + t) if t >= 0 else p) for q, t in ops if q))


def reconstruct(m, d, ops, level, v):
    p = [v if level == 0 else {}]
    dp = [[{}] for _ in range(m)]
    for k in range(1, d + 2):
        rhs = plus(*(operate(ops[0][r], p[k - 1 - r], m) for r in range(k)))
        lift = R(m, k, d, rhs)
        p.append(plus(lift, v if k == level else {}))
        check(ladder(m, p[k]) == rhs, "prolonged equation")
        for a in range(m):
            terms = []
            for r in range(k):
                terms.append(operate(ops[a + 1][r], p[k - 1 - r], m))
                terms.append(operate(ops[0][r], dp[a][k - 1 - r], m))
            dp[a].append(R(m, k, d, plus(*terms)))
    return p, dp


def combrows(group, sl):
    return [p.get(e, 0) for p, free in zip(group, sl) for e in free]


def transpose(a):
    return list(map(list, zip(*a)))


def table(n):
    return [[0] * n for _ in range(n)]


def mm(a, b):
    bt = transpose(b)
    return [[sum(x * y for x, y in zip(row, col) if x and y) for col in bt] for row in a]


def combine(a, b, sign):
    return [[x + sign * y for x, y in zip(row, col)] for row, col in zip(a, b)]


def connection(m, d, ops, sl, bs):
    cols = [[[] for _ in range(m)] for _ in range(m + 1)]
    reconstructed = []
    for level, v in bs:
        p, dp = reconstruct(m, d, ops, level, v)
        reconstructed.append((p, dp))
        for t, jets in enumerate([p] + dp):
            for a in range(m):
                rows = [sc(project(m, k, d, der(jets[k + 1], a)), -1) for k in range(d + 1)]
                cols[t][a].append(combrows(rows, sl))
    mats = [[transpose(c) for c in block] for block in cols]
    return mats[0], mats[1:], reconstructed


def gauge(m, d, f, sl, rec):
    n = 2 * m
    one = {(0,) * n: 1}
    power, ef = one, {}
    for i in range(d + 2):
        ef = plus(ef, sc(power, Q(2, math.factorial(i))))
        power = {e: c for e, c in mul(power, f).items() if sum(e) <= d + 1}
    e = [homogeneous(ef, j) for j in range(d + 2)]
    cols = [[] for _ in range(m + 1)]
    for p, dp in rec:
        for a in range(-1, m):
            rows = []
            for k in range(d + 1):
                terms = []
                for j in range(k + 1):
                    if a < 0:
                        terms.append(mul(e[j], p[k - j]))
                    else:
                        terms.append(mul(der(e[j + 1], a), p[k - j]))
                        terms.append(mul(e[j], dp[a][k - j]))
                rows.append(project(m, k, d, plus(*terms)))
            cols[a + 1].append(combrows(rows, sl))
    return [transpose(c) for c in cols]


def covariant(m, d, gamma, line, sl, bs):
    # First subdiagonal of the change from ordinary to iterated covariant jets.
    n = len(bs)
    zero = (0,) * (2 * m)
    z = [unit(2 * m, i) for i in range(m)]
    c, induced = table(n), [table(n) for _ in range(m)]
    for j, (k, p) in enumerate(bs):
        terms = [sc(mul(z[i], p), -l.get(zero, 0)) for i, l in enumerate(line)]
        expected = [sc(p, -l.get(zero, 0)) for l in line]
        for (t, i, s), h in gamma.items():
            a = h.get(zero, 0)
            vmove = transfer(p, m + s, m + t)
            zmove = transfer(p, s, t)
            terms.append(sc(mul(z[i], vmove), -a))
            terms.append(sc(mul(z[i], zmove), -Q(a, 2)))
            expected[i] = plus(expected[i], sc(plus(vmove, zmove), -a))
        for a, tensor in enumerate(expected):
            row = combrows([tensor if i == k else {} for i in range(d + 1)], sl)
            for r, value in enumerate(row):
                induced[a][r][j] = value
        if k < d:
            v = project(m, k + 1, d, plus(*terms))
            row = combrows([v if i == k + 1 else {} for i in range(d + 1)], sl)
            for r, value in enumerate(row):
                c[r][j] = value
    return c, induced


def curvature(a, da, i, j):
    diff = combine(da[i][j], da[j][i], -1)
    comm = combine(mm(a[i], a[j]), mm(a[j], a[i]), -1)
    return combine(diff, comm, 1)


def reflection(m, d, sl, bs):
    if m != 2:
        return
    total = 0
    for k, free in enumerate(sl):
        trace = 0
        for e, (_, p) in zip(free, (b for b in bs if b[0] == k)):
            def boost(q):
                return plus(*(transfer(q, i, j) for i, j in ((0, 1), (1, 0), (2, 3), (3, 2))))
            def reflect(q):
                return {b: c * (-1) ** (b[0] + b[2]) for b, c in q.items()}
            check(not ladder(m, reflect(p)), "orthogonal action on the joint kernel")
            t = boost(p)
            check(reflect(boost(reflect(p))) == sc(t, -1) and not ladder(m, t), "Lorentz reflection")
            trace += t.get(e, 0)
            total += bool(t)
        check(trace == 0, "Lorentz generator trace")
    check(total > 0, "nontrivial boost")


def run(m, d):
    sl, bs, offsets = space(m, d)
    reflection(m, d, sl, bs)
    n = len(bs)
    zero = (0,) * (2 * m)
    gamma, line, exterior, f = metric(m)
    shifted = [plus(l, der(f, i)) for i, l in enumerate(line)]
    raw, dr, rec = connection(m, d, multipliers(m, gamma, line, d), sl, bs)
    new, dn, _ = connection(m, d, multipliers(m, gamma, shifted, d), sl, bs)
    gs = gauge(m, d, f, sl, rec)
    g = gs[0]
    for i in range(n):
        for j in range(n):
            if bs[i][0] <= bs[j][0]:
                check(g[i][j] == 2 * int(i == j), "gauge triangular diagonal")
    c, induced = covariant(m, d, gamma, line, sl, bs)
    for a in range(m):
        lhs = combine(mm(g, raw[a]), mm(new[a], g), -1)
        check(lhs == gs[a + 1], "full gauge intertwiner")
        off = combine(mm(c, raw[a]), mm(raw[a], c), -1)
        cw = combine(raw[a], off, 1)
        for i in range(n):
            for j in range(n):
                if bs[i][0] == bs[j][0]:
                    check(cw[i][j] == induced[a][i][j], "covariant diagonal blocks")
        trace = sum(raw[a][i][i] for i in range(n))
        check(trace == -n * line[a].get(zero, 0), "unimodular chart trace")
    digest = hashlib.sha256()
    traces = []
    for a, b in itertools.combinations(range(m), 2):
        r, s = curvature(raw, dr, a, b), curvature(new, dn, a, b)
        check(mm(g, r) == mm(s, g), "curvature conjugacy")
        tr = sum(r[i][i] for i in range(n))
        check(tr == -n * exterior[a][b].get(zero, 0), "determinant curvature")
        traces.append(str(tr))
        for row in r:
            digest.update((",".join(map(str, row)) + "\n").encode("ascii"))
    print(m, d, n, [len(v) for v in sl], ",".join(traces), digest.hexdigest()[:20])


# Physical single-line substitutions, restricted to the mathematical code above.
CHANGES = (
    ("h = d + 2 - k", "h = d + 3 - k"),
    ("(h + j)", "(h + j + 1)"),
    ("(-1) ** j", "1 ** j"),
    ("(j + 1) * (h", "(j + 2) * (h"),
    ("sc(R(m, k, d, ladder(m, p)), -1)", "sc(R(m, k, d, ladder(m, p)), 1)"),
    ("c * e[b]", "c * (e[b] + 1)"),
    ("c * e[i]", "c * (e[i] + 1)"),
    ("math.factorial(d + 1)", "math.factorial(d + 2)"),
    ("g[1][1], gi[0][0] = h, sc(h, -1)", "g[1][1], gi[0][0] = h, h"),
    ("mul(gi[t][a], dg), Q(1, 2)", "mul(gi[t][a], dg), Q(1, 3)"),
    ("sc(der(g[i][j], a), -1)", "sc(der(g[i][j], a), 1)"),
    ("mul(l, w) for l, w", "sc(mul(l, w), -1) for l, w"),
    ("mul(gamma[t, i, j], mul(v[i], v[j]))", "sc(mul(gamma[t, i, j], mul(v[i], v[j])), -1)"),
    ("ops[a + 1][r], p[k - 1 - r]", "ops[0][r], p[k - 1 - r]"),
    ("ops[0][r], dp[a][k - 1 - r]", "ops[0][r], p[k - 1 - r]"),
    ("der(jets[k + 1], a)), -1", "der(jets[k + 1], a)), 1"),
    ("Q(2, math.factorial(i))", "Q(1, math.factorial(i))"),
    ("der(e[j + 1], a), p[k - j]", "der(e[j + 1], (a + 1) % m), p[k - j]"),
    ("sc(mul(z[i], vmove), -a)", "sc(mul(z[i], vmove), a)"),
    ("sc(mul(z[i], zmove), -Q(a, 2))", "sc(mul(z[i], zmove), -Q(a, 3))"),
    ("sc(plus(vmove, zmove), -a)", "sc(plus(vmove, zmove), a)"),
    ("da[j][i], -1", "da[j][i], 1"),
    ("mm(a[j], a[i]), -1", "mm(a[j], a[i]), 1"),
    ("combine(diff, comm, 1)", "combine(diff, comm, -1)"),
    ("b[0] + b[2]", "b[0] + 0"),
    ("p, -l.get(zero, 0)", "p, l.get(zero, 0)"),
    ("(1, 0), (2, 3), (3, 2)", "(1, 0), (2, 3), (2, 3)"),
)


def flags():
    return (int(sys.flags.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)


def suite():
    for m, d in ((2, 1), (2, 2), (3, 1), (2, 3), (3, 2)):
        run(m, d)


def mutate():
    source = Path(__file__).read_bytes()
    prefix, tail = source.split(b"# Physical single-line substitutions", 1)
    with tempfile.TemporaryDirectory(prefix="killing-jet-review-") as directory:
        args = []
        b, s, o = flags()
        if b:
            args.append("-B")
        if s:
            args.append("-S")
        if o:
            args.append("-" + "O" * o)
        for j, (before, after) in enumerate(CHANGES):
            left, right = before.encode("ascii"), after.encode("ascii")
            check(prefix.count(left) == 1, "mutation locator " + str(j + 1))
            altered = prefix.replace(left, right) + b"# Physical single-line substitutions" + tail
            check(sum(a != b for a, b in zip(source.splitlines(), altered.splitlines())) == 1, "one line")
            path = Path(directory).joinpath("variant_" + str(j + 1) + ".py")
            path.write_bytes(altered)
            args2 = [sys.executable] + args + [str(path), "--child", ",".join(map(str, flags()))]
            p = subprocess.run(args2, capture_output=True, check=False)
            check(p.returncode == 23 and p.stderr.startswith(b"failed: "), "survivor or nonmath " + str(j + 1))
            print("kill", j + 1, p.stderr.decode("ascii").strip())
    print("physical mathematical kills:", len(CHANGES))


if __name__ == "__main__":
    if sys.argv[1:2] == ["--child"]:
        if sys.argv[2] != ",".join(map(str, flags())):
            sys.exit(79)
        try:
            suite()
        except ValueError as error:
            print(str(error), file=sys.stderr)
            sys.exit(23)
    elif sys.argv[1:] == ["--mutate"]:
        suite()
        mutate()
    elif not sys.argv[1:]:
        suite()
    else:
        sys.exit(64)
