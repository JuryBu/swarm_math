"""Cech and pencil certificates. No external packages."""
import itertools
import subprocess
import sys
import tempfile
from pathlib import Path

P = 17
sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Rejected(Exception):
    pass


def check(condition, label):
    if not condition:
        raise Rejected(label)


def one(k=0, a=1):
    return {k: a % P} if a % P else {}


def add(*terms):
    out = {}
    for term in terms:
        for k, v in term.items():
            out[k] = (out.get(k, 0) + v) % P
    return {k: v for k, v in out.items() if v}


def mul(a, b):
    return add(*(one(i + j, x * y) for i, x in a.items() for j, y in b.items()))


def neg(a):
    return {i: (-x) % P for i, x in a.items()}


def roots(seq):
    f = one()
    for a in sorted(seq):
        f = mul(f, add(one(1), one(0, -a)))
    return f


def dot(a, b):
    return sum(x * y for x, y in zip(a, b)) % P


def transpose(a):
    return [list(v) for v in zip(*a)]


def rref(a):
    a = [list(row) for row in a]
    n = len(a[0])
    h = 0
    piv = []
    for j in range(n):
        k = next((k for k in range(h, len(a)) if a[k][j] % P), None)
        if k is None:
            continue
        a[k], a[h] = a[h], a[k]
        z = pow(a[h][j] % P, -1, P)
        a[h] = [z * v % P for v in a[h]]
        for k in range(len(a)):
            if k != h:
                z = a[k][j]
                a[k] = [(v - z * w) % P for v, w in zip(a[k], a[h])]
        piv.append(j)
        h += 1
    return a, piv


def rk(a):
    return len(rref(a)[1])


def ker(a):
    b, piv = rref(a)
    out = []
    for j in range(len(a[0])):
        if j not in piv:
            v = [0] * len(a[0])
            v[j] = 1
            for k, i in enumerate(piv):
                v[i] = -b[k][j] % P
            out.append(v)
    return out


def solve(a, b):
    t, piv = rref([row + [y] for row, y in zip(a, b)])
    check(piv == list(range(len(b))), "invertible connecting map")
    return [row[-1] for row in t]


def field_tests():
    # Independent tests of arithmetic also used by the geometric computation.
    check(one(-2, P + 2) == {-2: 2}, "residue")
    check(add({0: 3, -1: 2}, {0: 14}) == {-1: 2}, "cancel")
    check(mul({-1: 3, 2: 4}, {1: 2}) == {0: 6, 3: 8}, "Laurent product")
    check(neg({-1: 1}) == {-1: 16}, "sign")
    check(roots([2, 3]) == {0: 6, 1: 12, 2: 1}, "branch factors")
    check(dot([2, 3], [4, 6]) == 9, "dual pairing")
    a = [[0, 3, 2], [2, 1, 4], [2, 4, 6]]
    check(rk(a) == 2 and ker(a) == [[4, 5, 1]], "radical basis")
    check(solve([[2, 1], [1, 1]], [5, 3]) == [2, 1], "linear solve")


def split(f, d):
    # Non-overlapping Cech contraction: common sections belong to the affine column.
    inf = {k: -v % P for k, v in f.items() if k < 0 and k <= d}
    aff = {k: v for k, v in f.items() if k >= 0}
    obs = {k: v for k, v in f.items() if d < k < 0}
    check(add(f, inf, neg(aff)) == obs, "contract Laurent tails")
    return inf, aff, obs


def coeff(f, i):
    return f.get(i, 0)


def gap(f):
    return [coeff(f, -1), coeff(f, -2)]


def chart(g, kind):
    # y^2=prod_{j=1}^{2g+2}(x-j); two unramified points above infinity.
    branch = set(range(1, 2 * g + 3))
    check(len({j % P for j in branch}) == 2 * g + 2, "smooth degree and branch")
    sf = set(range(1, g - 2))
    k = int(kind != "linear")
    sd = (sf | {g - 2}) if kind == "aligned" else set(range(g - 1, g - 1 + g - 2 * k))
    check(len(sf) == g - 3 and len(sd) == g - 2 * k and sd <= branch, "degree")
    f, d, common = roots(sf), roots(sd), roots(sf & sd)
    rem = roots(branch - (sf | sd))
    total = roots(branch)
    check(mul(mul(f, d), rem) == mul(total, common), "extension regular")
    da = [1, len(sf) - g]
    db = [k, k + len(sd) - g - 1]
    check(da == [1, -3] and db == [k, -1 - k], "direct image splitting")
    # Odd off-diagonal e = y/f * common * H, acting between the two line lattices.
    h0 = add(one(-2), one(-1, 3), one(-3, 5))
    for z in range(P):
        h = add(h0, one(-2, z))
        e = mul(common, h)
        mat = transpose([gap(mul(e, one(j))) for j in range(k + 1)])
        if rk(mat) == k + 1 and mat[0][0]:
            break
    else:
        raise Rejected("extension search")
    def eta(pair, v, which):
        roots_s = f if which == 0 else d
        quotient = roots(branch - (sf if which == 0 else sd))
        return [mul(mul(v, quotient), pair[1]), mul(mul(v, roots_s), pair[0])]
    def off(pair):
        return [mul(mul(rem, h), pair[1]), mul(e, pair[0])]
    def plus(a, b):
        return [add(x, y) for x, y in zip(a, b)]
    def eliminate(ar, br):
        # Triangular elimination: B tails, global B pivot, then A tails.
        bs = [split(t, deg) for t, deg in zip(br, db)]
        bi, bf, bo = (list(s) for s in zip(*bs))
        ar = plus(ar, off(bi))
        v = gap(ar[1])
        if k:
            c = solve(mat, [(-y) % P for y in v])
        else:
            c = [(-v[0] * pow(mat[0][0], -1, P)) % P]
        glob = add(*(one(i, a) for i, a in enumerate(c)))
        bi[0] = add(bi[0], glob)
        bf[0] = add(bf[0], glob)
        ar = plus(ar, off([glob, {}]))
        aa = [split(t, deg) for t, deg in zip(ar, da)]
        ai, af, ao = (list(s) for s in zip(*aa))
        check(not ao[0] and not bo[0] and coeff(ao[1], -1) == 0, "pivot block")
        check(not ao[1] if k else not bo[1], "one obstruction row")
        return ai, af, bi, bf, (coeff(bo[1], -1) if k else coeff(ao[1], -2))
    # Substitute each basis tangent and each pair sum. Diagonals and polarizations
    # determine every coefficient in F_p[t_1,...,t_g]/(t)^3 since p is odd.
    dirs = [(i,) for i in range(g)] + list(itertools.combinations(range(g), 2))
    responses = []
    for inds in dirs:
        v = add(*(one(-1 - i) for i in inds))
        out = []
        for i in (0, 1):
            s = [one(i), {}]
            first = eta(s, v, 0)
            ai, af, bi, bf, obs = eliminate(first, [{}, {}])
            a1 = plus(ai, off(bi))
            double = eta(first, v, 0)
            half = [mul(w, one(0, pow(2, -1, P))) for w in double]
            check(plus(half, half) == double and double[0] == mul(mul(mul(v, v), total), s[0]), "exp half")
            a2 = plus(eta(a1, v, 0), half)
            b2 = eta(bi, v, 1)
            ax, ay, bx, by, ob2 = eliminate(a2, b2)
            # Check section gluing from the chart columns, not just the gap row.
            for ar, br, inf_a, aff_a, inf_b, aff_b, scalar in (
                    (first, [{}, {}], ai, af, bi, bf, obs),
                    (a2, b2, ax, ay, bx, by, ob2)):
                ares = plus(plus(plus(ar, inf_a), off(inf_b)), list(map(neg, aff_a)))
                bres = plus(plus(br, inf_b), list(map(neg, aff_b)))
                check(ares == [{}, {} if k else one(-2, scalar)], "A chart sections")
                check(bres == [{}, one(-1, scalar) if k else {}], "B chart sections")
            # Independent residue contractions, with no Cech projection/Schur solver.
            xx = [sum(f.get(t - i - j, 0) for t in inds) % P for j in (0, 1)]
            yy = [sum(d.get(t - j, 0) for t in inds) % P for j in range(k + 1)]
            ga, gb = mat[0][0], mat[1][0]
            if not k:
                want = (xx[1] - gb * pow(ga, -1, P) * xx[0]) % P
                check(obs == want, "first jet")
                out.append(obs)
            else:
                gc, gd = mat[0][1], mat[1][1]
                det = (ga * gd - gb * gc) % P
                num = yy[0] * (gd * xx[0] - gc * xx[1]) + yy[1] * (ga * xx[1] - gb * xx[0])
                want = (-num * pow(det, -1, P)) % P
                check(obs == 0 and ob2 == want, "second jet")
                out.append(ob2)
        responses.append(out)
    if not k:
        check(rk(responses[:g]) == 2, "injective Petri")
    else:
        hpair = []
        for col in range(2):
            hess = [[0] * g for i in range(g)]
            for ii, vals in zip(dirs, responses):
                i, j = ii[0], ii[-1]
                val = 2 * vals[col] if i == j else vals[col] - responses[i][col] - responses[j][col]
                hess[i][j] = hess[j][i] = val % P
            check(rk(hess) >= 2, "actual Hessian rank")
            hpair.append(hess)
        align = []
        for a, b in [(1, t) for t in range(P)] + [(0, 1)]:
            sec = add(one(0, a), one(1, b))
            u = mul(f, sec)
            w = [u, mul(u, one(1)), d, mul(d, one(1))]
            jx = 4 - rk([[coeff(t, z) for z in range(g)] for t in w])
            hh = [[(a * hpair[0][i][j] + b * hpair[1][i][j]) % P for j in range(g)] for i in range(g)]
            rank = rk(hh)
            check(rank in [(4,), (2, 3), (2,)][jx], "true curve overlap and rank")
            if jx == 2:
                align.append((a, b))
        expected = [(1, -pow(g - 2, -1, P) % P)] if kind == "aligned" else []
        check(align == expected, "actual aligned projective section")
        # Genuine connecting map in changed B basis; inverse contraction is unchanged.
        for shear in (1, 2):
            newmat = [[row[0], (shear * row[0] + row[1]) % P] for row in mat]
            if newmat[0][1] != newmat[1][0]:
                break
        check(newmat[0][1] != newmat[1][0], "nonsymmetric ordinary bases")
        for ivec in dirs:
            yy = [sum(coeff(d, t - z) for t in ivec) % P for z in (0, 1)]
            yynew = [yy[0], (yy[1] + shear * yy[0]) % P]
            for z in (0, 1):
                xx = [sum(coeff(f, t - z - i) for t in ivec) % P for i in (0, 1)]
                check(dot(yynew, solve(newmat, xx)) == dot(yy, solve(mat, xx)), "basis invariance")
    return len(dirs) * 2


def gram(j, matrix):
    # basis of U+V: all U slots, then the new V slots.
    v = list(range(j)) + list(range(2, 4 - j))
    u = [0, 1]
    a, b, c, d = matrix
    den = pow((a * d - b * c) % P, -1, P)
    # G rows are U, columns V; contraction V^t G^{-1} U.
    H = [[0] * (4 - j) for i in range(4 - j)]
    for i, row in enumerate([[d, -b], [-c, a]]):
        for t, z in enumerate(row):
            x, y = v[i], u[t]
            H[x][y] += den * z
            H[y][x] += den * z
    return H


def strata():
    old = set()
    for vals in itertools.product(range(3), repeat=4):
        a, b, c, d = vals
        if not (a * d - b * c) % P:
            continue
        for j in range(3):
            if j == 2 and b != c:
                continue
            rr = rk(gram(j, vals))
            target = [4, 2 + int(a != 0), 2][j]
            check(rr == target, "polar rank by intersection")
            old.add((j, rr))
    check(old == {(0, 4), (1, 2), (1, 3), (2, 2)}, "strata coverage")


def pencils():
    # Aligned dimension three or four. q0=y^t S y, q1=y^t S(ry).
    for dim in (3, 4):
        for a, b, c in [(1, 0, 1), (1, 1, 0), (0, 1, 2)]:
            def H(u, v):
                ix = [1, 2] if dim == 3 else [2, 3]
                h = [[0] * dim for i in range(dim)]
                for i, row in enumerate([[a, b], [b, c]]):
                    for j, z in enumerate(row):
                        for l, coef in [(j, u), (ix[j], v)]:
                            h[i][l] += z * coef
                            h[l][i] += z * coef
                return h
            ranks = []
            fibers = []
            for u, v in [(1, t) for t in range(P)] + [(0, 1)]:
                h = H(u, v)
                r = rk(h)
                radical = ker(h)
                other = H(0, 1) if u else H(1, 0)
                eps = any(dot(i, [dot(row, j) for row in other]) for i in radical for j in radical)
                fibers.append(r + int(eps))
                if dim == 3:
                    disc = 2 * v * v * (a * c - b * b) * (b * v - c * u)
                    check((r < 3) == (disc % P == 0), "ternary discriminant")
                else:
                    check(r == (4 if v else 2), "four variable rank")
                if v == 0:
                    check(r == 2 and not eps, "aligned singular fiber")
                ranks.append(r)
            check(min(max(ranks) - 1, min(fibers)) == 2, "Jacobian codimension")


def base():
    # Disjoint pair images, six active coordinates. Every fiber has rank 4;
    # the derivative vanishes on its radical, giving singular codimension 3.
    for a, b in [(1, t) for t in range(P)] + [(0, 1)]:
        h = [[0] * 6 for _ in range(6)]
        other = [[0] * 6 for _ in range(6)]
        for i in (0, 1):
            for j, v, w in ((2 + i, a, int(not a)), (4 + i, b, int(bool(a)))):
                h[i][j] = h[j][i] = v
                other[i][j] = other[j][i] = w
        rad = ker(h)
        check(rk(h) == 4 and len(rad) == 2, "six variable pencil")
        check(not any(dot(x, [dot(row, y) for row in other]) for x in rad for y in rad), "radical derivative")
    field_tests()
    strata()
    pencils()
    count = sum(chart(g, kind) for g in (4, 5, 6) for kind in ("linear", "general", "aligned"))
    check(count == 276, "all jets")
    print("curve charts=9; basis and mixed tests=276; pencil and Jacobian strata PASS")


MUTATIONS = [
    ('i + j, x * y', 'i - j, x * y'),
    ('(-x) % P', 'x % P'),
    ('one(0, -a)', 'one(0, a)'),
    ('sum(x * y for', 'sum(x + y for'),
    ('range(h, len(a))', 'range(h + 1, len(a))'),
    ('a[h][j] % P, -1', 'a[h][j] % P, 1'),
    ('v - z * w', 'v + z * w'),
    ('-b[k][j] % P', 'b[k][j] % P'),
    ('row[-1] for row', 'row[0] for row'),
    ('k <= d}', 'k < d}'),
    ('d < k < 0', 'd <= k < 0'),
    ('2 * g + 3))', '2 * g + 2))'),
    ('range(1, g - 2)', 'range(1, g - 1)'),
    ('len(sd) - g - 1', 'len(sd) - g'),
    ('mul(v, roots_s)', 'mul(v, quotient)'),
    ('mul(e, pair[0])', 'mul(h, pair[0])'),
    ('ar = plus(ar, off(bi))', 'ar = plus(ar, bi)'),
    ('(-y) % P for y in v', 'y % P for y in v'),
    ('one(i, a) for i, a in enumerate(c)', 'one(i + 1, a) for i, a in enumerate(c)'),
    ('bf[0] = add(bf[0], glob)', 'bf[0] = add(bf[0], neg(glob))'),
    ('pow(2, -1, P)', '2'),
    ('b2 = eta(bi, v, 1)', 'b2 = eta(bi, v, 0)'),
    ('t - i - j, 0', 't + i - j, 0'),
    ('d.get(t - j, 0)', 'd.get(t + j, 0)'),
    ('gd * xx[0] - gc * xx[1]', 'gd * xx[0] + gc * xx[1]'),
    ('ga * xx[1] - gb * xx[0]', 'ga * xx[1] + gb * xx[0]'),
    ('(-num * pow', '(num * pow'),
    ('u = [0, 1]', 'u = [1, 0]'),
    ('H[y][x] += den * z', 'H[y][x] -= den * z'),
    ('and b != c:', 'and b == c:'),
    ('ix = [1, 2]', 'ix = [0, 2]'),
    ('b * v - c * u', 'b * v + c * u'),
]


def main():
    try:
        base()
    except Rejected as exc:
        print("REJECT", str(exc))
        return 73
    if "--mutate" in sys.argv:
        source = Path(__file__).read_text(encoding="ascii").split("MUTATIONS = ")[0]
        with tempfile.TemporaryDirectory() as directory:
            for i, (old, new) in enumerate(MUTATIONS):
                check(source.count(old) == 1, "physical anchor " + str(i))
                path = Path(directory).joinpath("variant_" + str(i) + ".py")
                body = Path(__file__).read_text(encoding="ascii")
                body = source.replace(old, new) + body[len(source):]
                path.write_bytes(body.encode("ascii"))
                for extra in ([], ["-O"]):
                    proc = subprocess.run([sys.executable, "-B", "-S"] + extra + [str(path)], capture_output=True)
                    check(proc.returncode == 73 and b"REJECT" in proc.stdout and not proc.stderr,
                          "mutation survived or wrong diagnostic " + str(i))
        print("physical source variants rejected in both interpreter modes:", len(MUTATIONS))
    return 0


if __name__ == "__main__":
    sys.exit(main())
