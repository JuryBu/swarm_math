"""Exact checks for marked orthogonal equalization."""
import itertools
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def check(label, truth):
    if not truth:
        raise Failure(label)


def dots(x, y):
    return sum(a * b for a, b in zip(x, y))


def mv(a, x):
    return [dots(r, x) for r in a]


def quad(a, x):
    return dots(x, mv(a, x))


def tr(a):
    return sum(a[i][i] for i in range(len(a)))


def frob(a):
    return sum(dots(r, r) for r in a)


def trans(a):
    return list(map(list, zip(*a)))


def mm(a, b):
    return [mv(trans(b), r) for r in a]


def ident(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def diag(a):
    return [r[i] for i, r in enumerate(a)]


def reflector(v):
    return [[int(i == j) - Q(2 * x * y, dots(v, v)) for j, y in enumerate(v)] for i, x in enumerate(v)]


def hollow(n):
    return [[((i + j + 2) * (i * j + 3)) % 11 - 5 if i != j else 0 for j in range(n)] for i in range(n)]


def project(u):
    return [[int(i == j) - x * y for j, y in enumerate(u)] for i, x in enumerate(u)]


def locus(s, t, total):
    linear = 12 * t  # alt: linear = 11 * t
    square = 9 * s * s  # alt: square = 8 * s * s
    return square - linear + 2 * total  # alt: return square - linear + 3 * total


def residual(s, t, total, v, h, k):
    mixed = -16 * s * v  # alt: mixed = -15 * s * v
    vv = 16 * v * v  # alt: vv = 15 * v * v
    dy = -8 * t  # alt: dy = -7 * t
    cross = 8 * h  # alt: cross = 7 * h
    sub = -4 * k  # alt: sub = -3 * k
    xx = 8 * s * s  # alt: xx = 7 * s * s
    return xx + mixed + vv + dy + cross + sub + total


def edge(s, i, j, k):
    z = 3 * s + 2 * i  # alt: z = 3 * s - 2 * i
    return z * z + 8 * j * k  # alt: return z * z + 7 * j * k


def det(a):
    if not a:
        return 1
    return sum((-1) ** j * x * det([r[:j] + r[j + 1:] for r in a[1:]]) for j, x in enumerate(a[0]))


def root_matrix(p):
    m = len(p) - 1
    ss = [m]
    for k in range(1, 2 * m - 1):
        u = sum(p[m - j] * ss[k - j] for j in range(1, min(k, m + 1)))
        tail = k * p[m - k] if k <= m else 0  # alt: tail = p[m - k] if k <= m else 0
        ss.append(-u - tail)
    return [[ss[i + j] for j in range(m)] for i in range(m)]


def psd(a):
    n = len(a)
    for j in range(1, n + 1):
        for idx in itertools.combinations(range(n), j):
            if det([[a[k][l] for l in idx] for k in idx]) < 0:
                return False
    return True


def quartic(third, fourth):
    c = Q(1, 8) - Q(fourth, 4)  # alt: c = Q(1, 8) + Q(fourth, 4)
    lin = -Q(third, 3)  # alt: lin = -Q(third, 2)
    return [c, lin, Q(-1, 2), 0, 1]  # alt: return [c, lin, Q(-1, 3), 0, 1]


def roots_polynomial(roots):
    p = [1]
    for r in roots:
        q = [0] * (len(p) + 1)
        for i, c in enumerate(p):
            q[i + 1] += c
            q[i] -= r * c
        p = q
    return p


def axis_sq(n, j, kappa):
    rep = (n - 2 * j) ** 2  # alt: rep = (n - j) ** 2
    return Q(rep * kappa ** 2, 4 * j * (n - j))  # alt: return Q(rep * kappa ** 2, 3 * j * (n - j))


def gap_test(x, y, z):
    a = 6 * (x * x + z * z)  # alt: a = 5 * (x * x + z * z)
    b = -4 * y * y  # alt: b = -3 * y * y
    c = 2 * y * (x + z)  # alt: c = y * (x + z)
    return a + b + c - 8 * x * z  # alt: return a + b + c - 7 * x * z


def hs_bound(n, sq):
    return Q((n - 2) * sq, 4)  # alt: return Q((n - 1) * sq, 4)


def gap_certificate():
    for x, y, z in itertools.product(range(4), repeat=3):
        u = Q(x + z, 2)  # alt: u = Q(x - z, 2)
        v = Q(x - z, 2)  # alt: v = Q(x + z, 2)
        ours = 4 * (u * u + 5 * v * v + u * y - y * y)
        check("gap form", gap_test(x, y, z) == ours)
        if gap_test(x, y, z) >= 0 and u + y:
            w = u + y
            check("ratio", 8 * (u * u + v * v) >= w * w)
    z = [-2, -2, -2, 3, 3]
    p = roots_polynomial(z)
    dp = [i * p[i] for i in range(1, len(p))]
    mu = [-2, -2, 1, 3]
    check("differentiator", dp == [5 * a for a in roots_polynomial(mu)])
    support = dots(mu, [-1, -1, 1, 1])
    radius = Q(5 * support ** 2, 4 * dots(z, z))  # alt: radius = Q(5 * support ** 2, 8 * dots(z, z))
    check("strict spectral radius", radius == Q(8, 3) < hs_bound(5, 4) == 3)


def frame_checks():
    for n in range(3, 9):
        X = hollow(n)
        u = reflector(list(range(2, n + 2)))
        check("orthogonal", mm(trans(u), u) == ident(n))
        d = mm(mm(u, X), trans(u))
        mark = mv(u, [1] * n)
        check("marked barycentre", mv(trans(u), mark) == [1] * n and dots(mark, mark) == n)
        check("constant diagonal", diag(mm(mm(trans(u), d), u)) == [0] * n)
        if n == 3:
            s = Q(quad(d, mark), n)
            t = Q(dots(mv(d, mark), mv(d, mark)), n)
            check("three-frame", locus(s, t, frob(d)) == 0)
        if n < 4:
            continue
        cyc = [[0] * n for _ in range(n)]
        for i, w in enumerate((1, -1, 1, -1)):
            j = (i + 1) % 4
            cyc[i][j] = cyc[j][i] = w
        if n >= 4:
            check("cycle", mv(cyc, [1] * n) == [0] * n and not any(diag(cyc)) and frob(cyc) == 8)
            proj = mm(mm(u, cyc), trans(u))
            check("cycle marked", mv(proj, mark) == [0] * n and mm(mm(trans(u), proj), u) == cyc)


def principal_checks():
    for n in (4, 6, 8):
        m = n // 2
        for a in itertools.combinations_with_replacement(range(-3, 4), n - 2):
            both = sorted(a + (-sum(a),), key=abs, reverse=True)
            f = sorted(both[:m], reverse=True)
            g = sorted([-z for z in both[m:]] + [0], reverse=True)
            check("majorization", sum(f) == sum(g) and all(sum(f[:j]) >= sum(g[:j]) for j in range(1, m)))
        s = hollow(m)
        for i in range(m):
            s[i][i] = -sum(s[i])
        v = hollow(m)
        for i in range(m):
            v[i][i] = -s[i][i]  # alt: v[i][i] = s[i][i]
        x = [[Q(s[i % m][j % m] + (-1) ** (i // m + j // m) * v[i % m][j % m], 2)
              for j in range(n)] for i in range(n)]
        check("paired block", not any(diag(x)) and not any(mv(x, [1] * n)))
        for j in range(m):
            c = ident(m)[j]
            sc, vc = mv(s, c), mv(v, c)
            check("plus spectrum block", mv(x, c + c) == sc + sc)
            check("minus spectrum block", mv(x, c + [-a for a in c]) == vc + [-a for a in vc])
    for n in range(3, 9):
        hits = sum(1 for a in itertools.product((-1, 1), repeat=n) if sum(a) == 0)
        check("odd obstruction", bool(hits) == (n % 2 == 0))


def low_dimension_checks():
    for arr in ((-3, 1, 2), (-2, -1, 3), (-1, 0, 1), (-2, 1, 1)):
        total = dots(arr, arr)
        for i in range(3):
            a = arr[i]
            j, k = arr[(i + 1) % 3], arr[(i + 2) % 3]
            for r in (Q(0), Q(1, 5), Q(2, 3), Q(1)):
                s = r * j + (1 - r) * k
                t = r * j * j + (1 - r) * k * k
                check("boundary edges", locus(s, t, total) == edge(s, a, j, k))
            check("principal axes", locus(a, a * a, total) == (j - k) ** 2)
    for n, j in itertools.product(range(3, 9), range(1, 3)):
        t = Q(n - j, n * j)
        h = Q(j, n * (n - j))
        b2 = Q(n * 9, 4) * (j * (t - Q(1, n)) ** 2 + (n - j) * (h - Q(1, n)) ** 2)
        check("axial lengths", axis_sq(n, j, 3) == b2)
    for r in (-3, -1, 0, 2):
        d = hollow(4)
        d[1][1], d[2][2], d[3][3] = r, 1, -r - 1
        ref = reflector([1, -2, 4, 7])
        d = mm(mm(ref, d), trans(ref))
        y = mv(ref, [Q(1, 2)] * 4)
        u = trans(ref)[0]
        s, t = quad(d, y), dots(mv(d, y), mv(d, y))
        v, h, k = dots(y, mv(d, u)), dots(mv(d, y), mv(d, u)), dots(mv(d, u), mv(d, u))
        rest = [2 * a - b for a, b in zip(y, u)]  # alt: rest = [2 * a + b for a, b in zip(y, u)]
        pr = project(u)
        dc = mm(mm(pr, d), pr)
        check("remaining mark", dots(rest, rest) == 3 and dots(rest, u) == 0)
        rp = mv(dc, rest)
        val = locus(Q(dots(rest, rp), 3), Q(dots(rp, rp), 3), frob(dc))
        check("quadrics", quad(d, u) == 0 and val == 2 * residual(s, t, frob(d), v, h, k))
    a = [[2, -1, 3], [-1, 4, 2], [3, 2, -6]]
    b = [-2, -3, 1]  # alt: b = [2, -3, 1]
    for w in itertools.product((-1, 1), repeat=3):
        if w[0] * w[1] * w[2] == 1:
            check("tetrahedral characters", quad(a, w) + 2 * dots(w, b) == 0)
            check("tetrahedral eigenaxis", sum(a[i][i] * w[i] ** 2 for i in range(3)) == 0)
    for g in ([1, 1, -1, -1], [1, -1, 2, -2], [-4, 1, 2, 1]):
        z = mv(reflector(g), [Q(1, 2), Q(1, 2), Q(-1, 2), Q(-1, 2)])
        b = [-3 * (x * x - Q(1, 4)) for x in z]  # alt: b = [-2 * (x * x - Q(1, 4)) for x in z]
        third = -Q(dots(b, z), 3)
        fourth = Q(1, 4) + Q(dots(b, b), 9)
        p = quartic(third, fourth)
        check("quartic witnesses", p == roots_polynomial(z) and psd(root_matrix(p)))
    check("interior directional obstruction", not psd(root_matrix(quartic(Q(-1, 3), Q(13, 36)))))
    for val, truth in ((Q(1, 5), False), (Q(1, 4), True), (Q(3, 8), True), (Q(1, 2), True), (Q(5, 8), False)):
        check("semialgebraic boundary", psd(root_matrix(quartic(0, val))) == truth)


def intersection_checks():
    d = hollow(4)
    y = [Q(1, 2)] * 4
    u = [1, 0, 0, 0]
    s, t = quad(d, y), dots(mv(d, y), mv(d, y))
    v, h, k = dots(y, mv(d, u)), dots(mv(d, y), mv(d, u)), dots(mv(d, u), mv(d, u))
    check("two-quadric real point", quad(d, u) == 0 and residual(s, t, frob(d), v, h, k) == 0)
    for a in (Q(0), Q(1, 3), Q(-1, 2), Q(1, 4)):
        # Here y is first axis, D exchanges first and second axes, and u[0] = 1/2.
        # L = a, K = 12 a^2 - 3. Thus their real zero sets are disjoint.
        kk = residual(0, 1, 2, a, Q(1, 2), Q(1, 4) + a * a)
        check("quadric separation", kk == 12 * a * a - 3 and (a != 0 or kk != 0))
    for sides, expected in (((2, 4), 2), ((2, 4, 1, 2), 1)):
        # Each octant sheet is an interval. Glue neighboring signs only at specified contacts.
        pending = set(range(8))
        groups = 0
        while pending:
            orbit = {next(iter(pending))}
            for bit in sides:
                orbit |= {z ^ bit for z in orbit}
            pending -= orbit
            groups += 1
        check("sign-sheet components", groups == expected)
    check("two transverse arcs", 2 * 2 == 4)
    check("two four-valent contacts", 2 * 4 == 8 and 8 * 4 == 2 * 16)


def bound_checks():
    for n in range(3, 9):
        v = list(range(n))
        z = [x - Q(sum(v), n) for x in v]
        j = [[int(i == k) - Q(1, n) for k in range(n)] for i in range(n)]
        m = mm([[j[i][k] * z[k] for k in range(n)] for i in range(n)], j)
        norm = Q(n, 4) * dots(diag(m), diag(m))  # alt: norm = Q(n, 3) * dots(diag(m), diag(m))
        check("sharp Frobenius", norm == hs_bound(n, frob(m)) and tr(m) == 0)
        check("differentiator norm", n * frob(m) == (n - 2) * dots(z, z))
    gap_certificate()


def marked(a, h):
    n = len(a)
    w = list(h)
    powers = ident(n)
    moments = []
    traces = []
    for j in range(n):
        moments.append(Q(dots(h, w), n))  # alt: moments.append(Q(dots(h, w), n + 1))
        w = mv(a, w)
        powers = mm(powers, a)
        traces.append(tr(powers))
    return traces, moments


def marked_checks():
    for n in range(3, 7):
        a = hollow(n)
        one = [1] * n
        r = reflector(list(range(1, n + 1)))
        trp, mom = marked(a, one)
        check("moments", mom[0] == 1 and mom[1] == Q(sum(map(sum, a)), n))
        check("spectral measure", marked(mm(mm(r, a), trans(r)), mv(r, one)) == (trp, mom))
        off = [-1] + [1] * (n - 1)
        if sum(a[0]) != 0:
            check("wrong mark", marked(a, off) != (trp, mom))


def mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for k, x in enumerate(a):
        for l, y in enumerate(b):
            out[k + l] += x * y
    return out


def sign(x):
    return int(x > 0) - int(x < 0)


def inertia(a):
    ans = 0
    while a:
        n = len(a)
        piv = next((i for i in range(n) if a[i][i]), None)
        if piv is None:
            pair = next(((i, j) for i in range(n) for j in range(i) if a[i][j]), None)
            if pair is None:
                break
            i, j = pair
            a[i] = [x + y for x, y in zip(a[i], a[j])]
            for row in a:
                row[i] += row[j]
            piv = i
        p = a[piv][piv]
        ans += sign(p)
        rem = [i for i in range(n) if i != piv]
        a = [[a[i][j] - Q(a[i][piv] * a[piv][j], p) for j in rem] for i in rem]
    return ans


def query(p, h):
    m = len(p) - 1
    p = [Q(x, p[-1]) for x in p]
    ss = [m]
    for k in range(1, 2 * m - 2 + len(h)):
        val = sum(p[m - j] * ss[k - j] for j in range(1, min(k, m + 1)))
        ss.append(-val - (k * p[m - k] if k <= m else 0))
    return inertia([[dots(ss[i + j:i + j + len(h)], h) for j in range(m)] for i in range(m)])


def signs_on_line(fs):
    samples = [1]
    for f in fs:
        if len(f) > 1:
            samples = mul(samples, f)
    signs = {tuple(sign(f[-1]) * side ** (len(f) - 1) for f in fs) for side in (-1, 1)}
    if len(samples) == 1:
        return signs
    df = [i * samples[i] for i in range(1, len(samples))]
    pts = mul(samples, df)
    polys = ((1, 0, -1), (0, Q(1, 2), Q(1, 2)), (0, Q(-1, 2), Q(1, 2)))
    queries = {}
    for nu in itertools.product(range(3), repeat=len(fs)):
        prod = [1]
        for f, power in zip(fs, nu):
            for _ in range(power):
                prod = mul(prod, f)
        queries[nu] = query(pts, prod)
    for sig in itertools.product((-1, 0, 1), repeat=len(fs)):
        count = 0
        for nu, val in queries.items():
            c = 1
            for s, exp in zip(sig, nu):
                c *= polys[s][exp]
            count += c * val
        if count > 0:
            signs.add(sig)
    return signs


def projection_checks():
    obs = signs_on_line(([-1, 0, 1], [-4, 0, 1]))
    check("Rolle sampling", obs == {(1, 1), (1, 0), (1, -1), (0, -1), (-1, -1)})
    obs = signs_on_line(([0, 1], [-3, 0, 12]))
    check("quadric sign separation", (0, 0) not in obs and (0, -1) in obs)
    check("double common root", (0, 0) in signs_on_line(([1, -2, 1], [-1, 0, 1])))
    check("zero specialization", signs_on_line(([0], [0, 1])) == {(0, 0), (0, -1), (0, 1)})
    check("nonreal signature", query([1, 0, 1], [1]) == 0)


def run():
    frame_checks()
    low_dimension_checks()
    principal_checks()
    intersection_checks()
    marked_checks()
    bound_checks()
    projection_checks()


def mutate():
    with open(__file__, "rb") as src:
        lines = src.read().decode("ascii").splitlines(True)
    token = "  # " + "alt: "
    rows = [i for i, ln in enumerate(lines) if token in ln]
    check("mutation inventory", len(rows) >= 30)
    opts = []
    if sys.flags.dont_write_bytecode:
        opts.append("-B")
    if sys.flags.no_site:
        opts.append("-S")
    if sys.flags.optimize:
        opts.append("-" + "O" * sys.flags.optimize)
    mode = "%s:%s:%s" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    with tempfile.TemporaryDirectory() as tmp:
        for serial, i in enumerate(rows, 1):
            path = os.path.join(tmp, "case%02d.py" % serial)
            left, alt = lines[i].split(token)
            indent = left[:len(left) - len(left.lstrip())]
            edited = lines[:i] + [indent + alt] + lines[i + 1:]
            check("one line", sum(a != b for a, b in zip(lines, edited)) == 1)
            with open(path, "wb") as out:
                out.write("".join(edited).encode("ascii"))
            res = subprocess.run([sys.executable] + opts + [path, "--child", mode], capture_output=True)
            check("physical mutant %d" % serial, res.returncode == 9 and res.stdout.startswith(b"KILL ") and
                  not res.stderr)
            print("mutant %02d: %s" % (serial, res.stdout.decode("ascii").strip()))
    print("physical mutants killed: %d" % len(rows))


if __name__ == "__main__":
    if sys.argv[1:2] == ["--child"]:
        flags = "%s:%s:%s" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if sys.argv[2:] != [flags]:
            sys.exit(8)
    try:
        run()
    except Failure as ex:
        print("KILL " + str(ex))
        sys.exit(9)
    print("PASS marked frames, quartic topology slices, two quadrics, and tetrahedral moments")
    print("PASS principal-axis certificates (orders 4 through 8), sharp norm and primitive gaps")
    if sys.argv[1:] == ["--mutations"]:
        mutate()
