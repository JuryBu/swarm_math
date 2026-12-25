"""Exact verifier for ICM 2022 Schwartz Conjecture 5.11 orthogonal triangular billiards."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import comb
import os
import pathlib
import subprocess
import sys
import tempfile


def check(cond, tag):
    if not cond:
        raise ValueError("CHECK:" + tag)


def sgn(x):
    return (1 if x > 0 else 0) - (1 if x < 0 else 0)


def sqsign(a, b):
    if a * b >= 0:
        return sgn(a + b)
    return sgn(a) * sgn(a * a - 3 * b * b)


Z6 = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))


def wave(q):
    t, k = q
    return {k: Z6[t % 6]}


ONE = wave((0, 0))


def add(*xs):
    out = {}
    for x in xs:
        for k, (a, b) in x.items():
            c, d = out.get(k, (0, 0))
            out[k] = (a + c, b + d)
    return {k: v for k, v in out.items() if v != (0, 0)}


def times(m, x):
    if not m:
        return {}
    return {k: (m * a, m * b) for k, (a, b) in x.items()}


def sub(x, y):
    return add(x, times(-1, y))


def mul(x, y):
    terms = []
    for e, (a, b) in x.items():
        for f, (c, d) in y.items():
            terms.append({e + f: (a * c - b * d, a * d + b * c + b * d)})
    return add(*terms)


def star(x):
    return {-k: (a + b, -b) for k, (a, b) in x.items()}


def anti(x):
    return sub(x, star(x))


def jet(p):
    u = sum(b for a, b in p.values())
    v = sum(e * (2 * a + b) for e, (a, b) in p.items())
    check(u % 2 == 0 and v % 2 == 0, "INTEGRAL_JET")
    return divmod(u, 2)[0], divmod(v, 2)[0]


def jetsign(j):
    return sgn(j[0]) or sgn(j[1])


def negq(q):
    return -q[0], -q[1]


def dq(q, r):
    return q[0] - r[0], q[1] - r[1]


def nextn(q, r):
    return 3 + 2 * r[0] - q[0], 2 * r[1] - q[1]


def verts(u, v):
    dval = anti(wave((1, -u - v)))
    cval = sub(wave((2, u + v)), wave((0, u - v)))
    return [{}, dval, cval]


def theory_v(q, u, v):
    t, k = q

    def sv(tt, kk):
        return anti(wave((tt, kk)))

    return [
        {},
        add(sv(1 + t, -u - v + k), sv(1 - t, -u - v - k)),
        add(sv(t, v + k - u), sv(2 - t, v - k + u)),
    ]


@lru_cache(None)
def stirling(deg):
    rows = [[1]]
    for i in range(1, deg + 1):
        prev = rows[-1] + [0]
        rows.append([0] + [j * prev[j] + prev[j - 1] for j in range(1, i + 1)])
    return rows


@lru_cache(None)
def gbasis(kmax, e, m0):
    check(abs(e) <= kmax, "FREQ_CUTOFF")
    h = abs(e)
    m = kmax - h
    deg = 2 * kmax
    re = [0] * (deg + 1)
    im = [0] * (deg + 1)
    for p in range(2 * h + 1):
        w = comb(2 * h, p) * (-1 if p % 4 >= 2 else 1)
        if e < 0 and (p % 2):
            w = -w
        arr = im if (p % 2) else re
        for j in range(m + 1):
            arr[2 * h - p + 2 * j] += w * comb(m, j)

    def shift_newton(coeffs):
        shifted = [
            sum(coeffs[r] * comb(r, ell) * pow(m0, r - ell) for r in range(ell, deg + 1))
            for ell in range(deg + 1)
        ]
        st = stirling(deg)
        return tuple(
            sum(shifted[ell] * st[ell][j] for ell in range(j, deg + 1))
            for j in range(deg + 1)
        )

    return shift_newton(re), shift_newton(im)


def polys(kmax, rp, ip, m0):
    a = [0] * (2 * kmax + 1)
    b = [0] * (2 * kmax + 1)
    for e in sorted(set(rp) | set(ip)):
        rv, iv = gbasis(kmax, e, m0)
        x, y = rp.get(e, (0, 0))
        z, w = ip.get(e, (0, 0))
        for j in range(len(a)):
            a[j] += (2 * x + y) * rv[j] + (2 * z + w) * iv[j]
            b[j] += w * rv[j] - y * iv[j]
    return a, b


def tail(kmax, rp, ip, m0, rational=False, tag="NEWTON_TAIL"):
    a, b = polys(kmax, rp, ip, m0)
    if rational:
        fns = (lambda x, y: sgn(10 * x + 17 * y), lambda x, y: sgn(4 * x + 7 * y))
    else:
        fns = (sqsign,)
    for fn in fns:
        for j, (x, y) in enumerate(zip(a, b)):
            check(fn(x, y) > 0 if j == 0 else fn(x, y) >= 0, tag)
    return len(fns)


def point_poly(p):
    return sum(2 * a + b for a, b in p.values()), sum(b for a, b in p.values())


def gp(u, v):
    a, b = u
    c, d = v
    return a * c - b * d, a * d + b * c


def gpow(z, n):
    acc = (1, 0)
    for _ in range(n):
        acc = gp(acc, z)
    return acc


def basis_oracle(kmax, e, m0):
    rv, iv = gbasis(kmax, e, m0)
    for n in (0, 1, 9, 50, 173):
        expected = gp(gpow((m0 + n, 1), kmax + e), gpow((m0 + n, -1), kmax - e))

        def ev(coeffs):
            val = 0
            ff = 1
            for j, c in enumerate(coeffs):
                val += ff * c
                ff *= (n - j)
            return val

        check((ev(rv), ev(iv)) == expected, "GAUSS_ORACLE")


W_F6 = "21012101210120102"
CS_F6 = (162, -162, 162, -162, 126, -126, 126, -126, 54, -54, 54, -54, -54, 54, -54, 54)
ANGLE_F6 = (
    (-1, 1), (6, 3), (-5, -7), (9, 6), (-7, -5), (12, 9), (-11, -13), (15, 12),
    (-13, -11), (18, 15), (-17, -19), (21, 18), (-17, -13), (18, 9), (-13, -5), (15, 0),
)
SYMS_F6 = (
    "-++", "++-", "--+", "+--", "-++", "++-", "--+", "+--",
    "-++", "++-", "--+", "+--", "-+-", "--+", "++-", "+-+",
)
JETS_F6 = (
    ((-1, 154), (1, 146), (0, 162)),
    ((1, -154), (2, -164), (0, -162)),
    ((-1, 136), (-2, 164), (0, 162)),
    ((1, -136), (-1, -128), (0, -162)),
    ((-1, 136), (1, 128), (0, 126)),
    ((1, -136), (2, -128), (0, -126)),
    ((-1, 82), (-2, 128), (0, 126)),
    ((1, -82), (-1, -74), (0, -126)),
    ((-1, 82), (1, 74), (0, 54)),
    ((1, -82), (2, -56), (0, -54)),
    ((-1, -8), (-2, 56), (0, 54)),
    ((1, 8), (-1, 16), (0, -54)),
    ((-1, -8), (1, -16), (0, -54)),
    ((-2, 44), (-1, 16), (0, 54)),
    ((2, -44), (1, -70), (0, -54)),
    ((1, 62), (-1, 70), (0, 54)),
)


def check_physical():
    u, v = -1, 5
    xverts = verts(u, v)
    dval = xverts[1]
    axes = ((-1, -v), (1, u), (0, 0))
    q = (0, 0)
    h = mul(dval, add(ONE, times(25, mul({0: (-1, 2)}, anti(wave((0, 1)))))))
    check(jet(h) == (1, -154), "LAUNCH_JET")
    signed = set()
    tailcount = 0
    maxfreq = 0
    angles = []
    impulse = {}
    bc_bounces = []
    hs = []

    def support(ang):
        return [anti(mul(p, wave(negq(ang)))) for p in xverts]

    for j, (ii, oo) in enumerate(zip(W_F6, W_F6[1:])):
        i = int(ii)
        o = int(oo)
        vs = support(q)
        check(vs == theory_v(q, u, v), "SUPPORT_TRIG")
        dif = [sub(a, h) for a in vs]
        js = tuple(map(jet, dif))
        signs = tuple(map(jetsign, js))
        sym = "".join("+" if a == 1 else "-" if a == -1 else "0" for a in signs)
        check(sym == SYMS_F6[j] and js == JETS_F6[j], "ROW_JET")
        check(js[2] == (0, CS_F6[j]) and js[0][0] * js[1][0] != 0, "C_DERIV")
        cuts = {e for e in range(3) if signs[(e + 1) % 3] * signs[(e + 2) % 3] < 0}
        check(cuts == {i, o} and i != o, "CHORD_SIDES")
        r = dq(q, axes[o])
        angles.append(r)
        check(r == ANGLE_F6[j], "WALL_ANGLE")
        for side, goal in ((i, 1), (o, -1)):
            tt, kk = dq(q, axes[side])
            aa, bb = Z6[tt % 6]
            orient = (-1, -1, 1)[side]
            check(sgn(2 * aa + bb) * orient == goal and abs(kk) <= 20, "IN_OUT_CROSS")
        for p, s in zip(dif, signs):
            f = times(s, p)
            signed.add(tuple(sorted(f.items())))
            maxfreq = max(maxfreq, max(map(abs, f)))
            tailcount += tail(24, {}, f, 200, True, "FOLD_TAIL")
        nq = nextn(q, axes[o])
        nv = support(nq)
        new_hs = [sub(add(vs[e], nv[e]), h) for e in ((o + 1) % 3, (o + 2) % 3)]
        check(new_hs[0] == new_hs[1], "PIVOT_INDEP")
        for e in ((o + 1) % 3, (o + 2) % 3):
            check(sub(nv[e], new_hs[0]) == times(-1, dif[e]), "INCIDENCE")
        if o == 0:
            bc_bounces.append(j + 1)
            impulse = add(impulse, wave(nq), times(-1, wave(q)))
        hs.append(h)
        q = nq
        h = new_hs[0]

    check(bc_bounces == [2, 6, 10, 13, 15], "BC_BOUNCES")
    check(maxfreq == 24 and len(signed) == 18 and tailcount == 96, "FOLD_COUNTS")
    normals = [j + 1 for j, (t, k) in enumerate(angles) if t % 3 == 0 and k == 0]
    check(normals == [16], "FIRST_NORMAL")
    cycle = W_F6 + W_F6[-2:0:-1]
    check(len(cycle) == 32 and all(cycle != cycle[s:] + cycle[:s] for s in range(1, 32)), "PRIMITIVE")
    foot = times(-1, add(hs[-1], hs[0]))
    check(jet(foot) == (0, 216), "FOOT_JET")
    tail(24, {}, foot, 200, True, "FOOT_TAIL")
    check(point_poly(impulse)[1] == 8, "IMPULSE_LIMIT")
    tail(24, times(15, ONE), times(-2, impulse), 200, True, "PHYS_LENGTH_CAP")
    for e in range(-24, 25):
        basis_oracle(24, e, 200)
    return impulse, len(signed), tailcount


def qa(x, y):
    return x[0] + y[0], x[1] + y[1]


def qn(x):
    return -x[0], -x[1]


def qs(x, y):
    return qa(x, qn(y))


def qm(x, y):
    a, b = x
    c, d = y
    return a * c + 3 * b * d, a * d + b * c


def qi(x):
    a, b = x
    den = a * a - 3 * b * b
    check(den != 0, "QUAD_INV")
    return Fraction(a, den), Fraction(-b, den)


def qq(a):
    return Fraction(a), Fraction(0)


def zmul(x, y):
    return qs(qm(x[0], y[0]), qm(x[1], y[1])), qa(qm(x[0], y[1]), qm(x[1], y[0]))


def va(x, y):
    return qa(x[0], y[0]), qa(x[1], y[1])


def vs(x, y):
    return qs(x[0], y[0]), qs(x[1], y[1])


def vt(x, k):
    return qm(x[0], k), qm(x[1], k)


def vcross(x, y):
    return qs(qm(x[0], y[1]), qm(x[1], y[0]))


def vdot(x, y):
    return qa(qm(x[0], y[0]), qm(x[1], y[1]))


def cartesian_orbit(m_param):
    z0, z1 = qq(0), qq(1)
    cs = Fraction(m_param * m_param - 1, m_param * m_param + 1)
    sn = Fraction(2 * m_param, m_param * m_param + 1)

    def direction(k):
        w = (qq(Fraction(1, 2)), (Fraction(0), Fraction(1, 2)))
        step = (qq(cs), qq(sn if k >= 0 else -sn))
        for _ in range(abs(k)):
            w = zmul(w, step)
        return w

    a, b, c = map(direction, (-1, 5, -4))
    tri = ((z0, z0), (z1, z0), vt(a, qm(b[1], qi(c[1]))))
    p = ((Fraction(1, 2), -25 * sn), z0)
    origin = p
    vel = (z0, z1)
    entry = 2
    cycle = W_F6 + W_F6[-2:0:-1]
    total = z0
    actual = []
    normals = []
    mid = None
    for j in range(32):
        choices = []
        for s in range(3):
            if entry == s:
                continue
            o = tri[(s + 1) % 3]
            e = vs(tri[(s + 2) % 3], o)
            rel = vs(o, p)
            den = vcross(vel, e)
            if den == z0:
                continue
            di = qi(den)
            tau = qm(vcross(rel, e), di)
            lam = qm(vcross(rel, vel), di)
            if sqsign(*tau) > 0 and sqsign(*lam) > 0 and sqsign(*qs(z1, lam)) > 0:
                choices.append((s, tau, e))
        check(len(choices) == 1, "CART_UNIQUE_HIT")
        entry, tau, e = choices[0]
        actual.append(str(entry))
        p = va(p, vt(vel, tau))
        total = qa(total, tau)
        if vdot(vel, e) == z0:
            normals.append(j + 1)
        vel = vs(vt(e, qm(qq(2), qm(vdot(vel, e), qi(vdot(e, e))))), vel)
        check(vdot(vel, vel) == z1, "CART_UNIT_SPEED")
        if j == 15:
            mid = p
            check(sqsign(*qs(p[0], origin[0])) > 0 and p[1] == z0, "CART_ORDERED_FEET")
    check("".join(actual) == cycle[1:] + cycle[0], "CART_WORD")
    check(normals == [16, 32], "CART_NORMALS")
    check(p == origin and vel == (z0, z1), "CART_CLOSURE")
    check(sqsign(*qs(qq(15), total)) > 0, "CART_LEN_CAP")
    return origin[0], mid[0], total


def check_cartesian():
    bounds_200 = None
    for m_param in (200, 201, 999):
        witness = cartesian_orbit(m_param)
        if m_param == 200:
            enclosures = []
            for val in witness:
                lo, hi = 0, 15000000
                while hi - lo > 1:
                    mid = divmod(lo + hi, 2)[0]
                    if sqsign(*qs(val, qq(Fraction(mid, 1000000)))) > 0:
                        lo = mid
                    else:
                        hi = mid
                check(sqsign(*qs(qq(Fraction(hi, 1000000)), val)) > 0, "CART_ENCLOSURE")
                enclosures.append((lo, hi))
            check(
                enclosures == [(66998, 66999), (717255, 717256), (14411256, 14411257)],
                "CART_M200_BOUNDS",
            )
            bounds_200 = tuple(enclosures)
    return bounds_200


FAMILIES = (
    ("210", -1, 2, 10, 13),
    ("210120102", 1, 1, 25, 91),
    ("2102120", -1, 0, 200, 57),
    ("2101210120102", 0, 1, 200, 183),
    ("201020120", 5, -4, 30, 91),
    (W_F6, -1, 5, 200, 307),
)


def check_unfolded_one(word, u, v, m0, expected_ineqs, impulse):
    xverts = verts(u, v)
    dval = xverts[1]
    walls = [(xverts[0], xverts[1])]
    axes = ((-1, -v), (1, u), (0, 0))
    frame = (0, 0)
    ori = 1
    for idx, ch in enumerate(word[1:]):
        i = int(ch)
        a, b = xverts[(i + 1) % 3], xverts[(i + 2) % 3]
        walls.append((a, b))
        if idx == len(word) - 2:
            break
        tt, kk = axes[i]
        r = (frame[0] + ori * tt, frame[1] + ori * kk)
        xverts[i] = sub(a, mul(wave((2 * r[0], 2 * r[1])), star(sub(xverts[i], a))))
        frame = (frame[0] + 2 * ori * tt, frame[1] + 2 * ori * kk)
        ori = -ori
    kmax = max(abs(e) for pair in walls for p in pair for e in p)
    left = []
    right = []
    for a, b in walls:
        _, s = point_poly(sub(b, a))
        check(s != 0, "NO_VERT_WALL")
        if s < 0:
            a, b = b, a
        left.append(a)
        right.append(b)
    gaps = []
    for lpt in left:
        for rpt in right:
            gaps.append(({}, sub(rpt, lpt)))
    for a, b in walls[1:-1]:
        p = sub(a, b)
        zv, wv = polys(kmax, p, {}, m0)
        s = sqsign(zv[0], wv[0])
        check(s != 0, "NO_EARLY_PERP")
        gaps.append((times(s, p), {}))
    lterm, rterm = walls[-1]
    check(not add(sub(rterm, lterm), star(sub(rterm, lterm))), "TERM_LEVEL")
    h = divmod(len(word) - 1, 2)[0]
    cap = 15 if word == W_F6 else 2 * h + 1
    gaps.extend([(times(2, lterm), times(cap, dval)), (times(-1, lterm), {}), ({}, dval)])
    check(len(gaps) == expected_ineqs, "UNFOLD_COUNT")
    for rp, ip in gaps:
        tail(kmax, rp, ip, m0, False, "UNFOLD_TAIL")
    if word == W_F6:
        check(kmax == 24 and cap == 15, "F6_UNFOLD_META")
        check(
            not add(times(2, add(lterm, star(lterm))), times(-1, mul(anti(dval), anti(impulse)))),
            "TWO_LENGTH_ID",
        )

        def corridor_bound(pts, choose):
            active = [p for p in pts if 2 * point_poly(p)[1] == point_poly(dval)[1]]
            check(len(active) > 0, "LIMIT_ACTIVE")
            for p in pts:
                v0 = 2 * point_poly(p)[1] - point_poly(dval)[1]
                check(v0 <= 0 if choose is max else v0 >= 0, "ZERO_CORRIDOR")

            def slope(p):
                sp = sum(e * (2 * x + y) for e, (x, y) in p.items())
                sd = sum(e * (2 * x + y) for e, (x, y) in dval.items())
                return sp - Fraction(sd, 2)

            return choose(map(slope, active)) * Fraction(1, 2)

        check(
            (corridor_bound(left, max), corridor_bound(right, min)) == (-102, -48),
            "F6_SLOPE_BOUNDS",
        )
    return kmax, len(gaps)


def check_unfolded_all(impulse=None):
    if impulse is None:
        impulse, _, _ = check_physical()
    counts = []
    for word, u, v, m0, exp_n in FAMILIES:
        _, cnt = check_unfolded_one(word, u, v, m0, exp_n, impulse)
        counts.append(cnt)
    return tuple(counts)


def check_buckets():
    slopes = ((0, -1), (1, 0), (0, 0))
    raw = Counter()
    keep = Counter()
    minima = {}
    multi = {}

    def visit(tri, entry, lo, hi, depth, gx0, gy0, ori, history, word, diags):
        if depth == 16:
            return
        for s in range(3):
            if s == entry:
                continue
            a, b, c = tri[(s + 1) % 3], tri[(s + 2) % 3], tri[s]
            vx, vy = b[0] - a[0], b[1] - a[1]
            detv = vx * (c[1] - a[1]) - vy * (c[0] - a[0])
            if vx * detv >= 0:
                continue
            nl = max(lo, min(a[0], b[0]))
            nr = min(hi, max(a[0], b[0]))
            if nl > nr:
                continue
            sx, sy = slopes[s]
            g = (gx0 + ori * sx, gy0 + ori * sy)
            nw = word + str(s)
            m = depth + 1
            hst = history
            ds = diags
            if vy:
                check(m % 2 == 1 and abs(vx) == 1, "UPWARD_DIAG")
                j = min(a[0], b[0])
                check(s == (-(j + 2)) % 3, "SLAB_COLOR")
                ds = ds + (s,)
            else:
                h = divmod(m, 2)[0]
                check(m % 2 == 0 and len(ds) == h, "PAIRED_SLABS")
                cnt = Counter(ds)
                check(len(cnt) <= 2 and g == (3 * cnt[1] - h, h - 3 * cnt[0]) and g != (0, 0), "SLAB_RANK")
                raw[m] += 1
                if not any(pa * g[1] == pb * g[0] for pa, pb in history):
                    keep[m] += 1
                    uu, vv = g[1], -g[0]
                    abc = (uu, vv, -uu - vv)
                    typ = "I" if len(set(abc)) < 3 else ("R" if 0 in abc else "N")
                    key = (typ, s == 2)
                    minima[key] = min(minima.get(key, 1000), 2 * m)
                multi[nw] = g
                hst = history + (g,)
            nt = list(tri)
            nt[s] = (a[0] + b[0] - c[0], a[1] + b[1] - c[1])
            visit(nt, s, nl, nr, m, gx0 + 2 * ori * sx, gy0 + 2 * ori * sy, -ori, hst, nw, ds)

    visit([(0, 0), (2, 0), (1, 1)], 2, 0, 2, 0, 0, 0, 1, (), "2", ())
    weak = tuple(raw[i] for i in range(2, 17, 2))
    pruned = tuple(keep[i] for i in range(2, 17, 2))
    check(weak == (2, 4, 6, 10, 14, 22, 30, 46), "WEAK_COUNTS")
    check(pruned == (2, 2, 4, 6, 12, 14, 28, 30), "PRUNED_COUNTS")
    check(multi[W_F6] == (10, 2), "F6_GRADIENT")
    check(multi["21012"] == (2 * multi["210"][0], 2 * multi["210"][1]), "COLLINEAR_PREFIX")
    exp_min = {
        ("I", False): 4, ("I", True): 16,
        ("R", False): 12, ("R", True): 24,
        ("N", False): 16, ("N", True): 32,
    }
    check(minima == exp_min, "SIX_MINIMA")
    return sum(weak), sum(pruned), tuple(minima[k] for k in exp_min)


SECTIONS = {
    "physical": check_physical,
    "cartesian": check_cartesian,
    "unfolded": check_unfolded_all,
    "buckets": check_buckets,
}


MUTANTS = (
    ("launch_mag", "physical", "LAUNCH_JET", "times(25, mul(", "times(24, mul("),
    ("right_normal_pi", "physical", "PIVOT_INDEP", "3 + 2 * r[0] - q[0]", "2 * r[0] - q[0]"),
    ("angle_inc", "physical", "PIVOT_INDEP", "2 * r[1] - q[1]", "r[1] - q[1]"),
    ("upper_vert", "physical", "SUPPORT_TRIG", "wave((0, u - v))", "wave((0, v - u))"),
    ("coord_normal", "physical", "PIVOT_INDEP", "mul(p, wave(negq(ang)))", "mul(p, wave(ang))"),
    ("impact_height", "physical", "INCIDENCE", "sub(add(vs[e], nv[e]), h)", "add(vs[e], nv[e], h)"),
    ("inward_orient", "physical", "IN_OUT_CROSS", "orient = (-1, -1, 1)[side]", "orient = (1, -1, 1)[side]"),
    ("gamma_sign", "physical", "LAUNCH_JET", "anti(wave((1, -u - v)))", "anti(wave((1, u + v)))"),
    ("pivot_vert", "physical", "PIVOT_INDEP", "add(vs[e], nv[e])", "add(vs[o], nv[e])"),
    ("c_deriv_row", "physical", "C_DERIV", "-54, 54, -54, 54)", "-54, -54, -54, 54)"),
    ("first_normal", "physical", "FIRST_NORMAL", "t % 3 == 0 and k == 0", "t % 3 == 0 or k == 0"),
    ("bc_impulse", "physical", "BC_BOUNCES", "if o == 0:", "if o == 1:"),
    ("impulse_diff", "physical", "IMPULSE_LIMIT", "wave(nq), times(-1, wave(q))", "wave(nq), wave(q)"),
    ("phys_cap_13", "physical", "PHYS_LENGTH_CAP", "times(15, ONE)", "times(13, ONE)"),
    ("laurent_star", "physical", "LAUNCH_JET", "-k: (a + b, -b)", "k: (a + b, -b)"),
    ("gauss_conj", "physical", "FOLD_TAIL", "if e < 0 and (p % 2):", "if e > 0 and (p % 2):"),
    ("stirling_rec", "physical", "GAUSS_ORACLE", "j * prev[j] + prev[j - 1]", "(j + 1) * prev[j] + prev[j - 1]"),
    ("cart_reflect", "cartesian", "CART_UNIT_SPEED", "qm(qq(2), qm(vdot(vel, e)", "qm(qq(3), qm(vdot(vel, e)"),
    ("unfold_refl", "unfolded", "UNFOLD_TAIL", "sub(a, mul(wave(", "add(a, mul(wave("),
    ("closed_tip", "buckets", "WEAK_COUNTS", "if nl > nr:", "if nl >= nr:"),
    ("slab_color", "buckets", "SLAB_COLOR", "(-(j + 2)) % 3", "(-(j + 1)) % 3"),
)


def run_mutants():
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    sep = chr(10) + "MUTANTS = ("
    head, tail_src = src.split(sep, 1)
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    killed = 0
    with tempfile.TemporaryDirectory() as td:
        for idx, (name, sec, expected, old, new) in enumerate(MUTANTS, 1):
            check(head.count(old) == 1 and old != new, "ANCHOR_" + name)
            mp = pathlib.Path(td).joinpath("mut_" + str(idx) + ".py")
            mp.write_bytes((head.replace(old, new, 1) + sep + tail_src).encode("ascii"))
            proc = subprocess.run(
                [sys.executable] + flags + [os.fspath(mp), "--part", sec],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                timeout=90,
            )
            marker = ("ValueError: CHECK:" + expected).encode("ascii")
            check(proc.returncode != 0 and marker in proc.stderr, "SURVIVOR_" + name)
            killed += 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 3 and sys.argv[1] == "--part":
        SECTIONS[sys.argv[2]]()
        return 0
    check(len(sys.argv) == 1, "CLI_USAGE")
    impulse, distinct_n, tail_n = check_physical()
    m200 = check_cartesian()
    uf_counts = check_unfolded_all(impulse)
    w_tot, p_tot, mins = check_buckets()
    killed = run_mutants()
    print("ICM2022_SCHWARTZ_CONJ511_VERIFIED")
    print("physical_distinct=%d fold_tail_endpoints=%d bc_bounces=5 cap=15" % (distinct_n, tail_n))
    print("cartesian_m200_millionths=%s" % (m200,))
    print("unfolded_ineqs=%s" % (uf_counts,))
    print("buckets_weak=%d pruned=%d minima=%s" % (w_tot, p_tot, mins))
    print("mutants_killed=%d_of_%d" % (killed, len(MUTANTS)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
