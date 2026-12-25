"""Independent exact certificate for small hypergraph stars."""
import itertools
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from math import isqrt
from pathlib import Path


class Refusal(Exception):
    pass


def need(condition, label):
    if not condition:
        raise Refusal(label)


def fd(a, b):
    return divmod(a, b)[0]


def up(a, b):
    return -fd(-a, b)


D = 10000 << 25
HALF = D >> 1
SEVEN = fd(7 * D, 10)
THREE = D - SEVEN
INTCO = {
    (3, 0): (530, 530, 980, 0, 0, 0), (3, 1): (610, 380, 1150, -370, 450, 0),
    (3, 2): (210, 210, 980, 0, 700, 700), (4, 0): (210, 210, 610, 0, 0, 0),
    (4, 1): (260, 174, 540, 90, 100, 0), (4, 2): (139, 139, 474, 0, 234, 234)
}


def caphi(v, w, n):
    k = max(0, v + w - D)
    return min(up((n - 1) * D, n), up(v * w * n - k * k, n * D))


def generator(n, c, delta=0):
    A, E, B, gamma, qy, qx = (i * fd(D, 10000) for i in INTCO[n, c])
    u = fd((19 if n == 3 else 23) * D, 50) - delta
    T = fd((875 if n == 3 else 910) * D, 1000)
    K = n + 2
    const = D - u + n * (A + E + B) + up((qx + qy) * ((n - 1) * D + (D - T) * K), D)

    def tick(box, mask):
        i, j, p, q, I, J, P, Q = box
        left, mid, right = mask & 1, mask & 2, mask & 4
        if c < 2:
            P = min(P, T)
        if c == 0:
            Q = min(Q, T)
        if left:
            P = min(P, THREE)
        if right:
            Q = min(Q, THREE)
        if p > P or q > Q or (left and p == THREE) or (right and q == THREE):
            return ('s',)
        if mid and ((left and right) or (left and i >= SEVEN) or (right and j >= SEVEN)):
            return ('x',)
        h, k, m = caphi(I, P, n), caphi(J, Q, n), up(I * J, D)
        if mid:
            m = min(m, up(SEVEN * max(I, J), D))
            if i >= SEVEN and j >= SEVEN:
                m = min(m, up(SEVEN * SEVEN, D))
        if h + k + m <= 3 * u:
            return ('k',)
        l, v, z = (max(0, 3 * u - a - b) for a, b in [(m, k), (h, k), (h, m)])
        i = max(i, fd((3 * u - k) * D, max(1, J + P)), fd(v * D, J) if J else 0)
        j = max(j, fd((3 * u - h) * D, max(1, I + Q)), fd(v * D, I) if I else 0)
        p = max(p, fd(l * D, I) if I else 0)
        q = max(q, fd(z * D, J) if J else 0)
        if i > I or j > J or p > P or q > Q:
            return ('e',)
        al = fd(l * D, P) if P else 0
        dr = fd(z * D, Q) if Q else 0
        vv = min(v, fd(SEVEN * SEVEN, D))
        mv = vv - fd(2 * SEVEN * isqrt(vv * D), D)
        if mid and mv * D <= min(x * y - SEVEN * (x + y) for x in (i, I) for y in (j, J)):
            return ('m',)
        mx, my = (i + I) >> 1, (j + J) >> 1
        dx = max(1, D - mx, fd(3 * (D - i), 4))
        dy = max(1, D - my, fd(3 * (D - j), 4))

        def axis(edge, other, lo, hi, g):
            coef = edge - HALF + g
            upper, lower = 2 * D - other - lo, max(1, 2 * D - other - hi)
            if coef <= 0:
                return max(1, upper)
            return max(lower, min(max(1, upper), isqrt(fd(B * D * D, coef))))

        def certify(beta, midcap, h1, h2):
            def over(small, x, cross, lower, upper, g, h, anchor):
                def at(s):
                    base = (small - HALF + g) * s
                    tang = B * D * D * (2 * anchor - 2 * D + cross + s)
                    bonus = beta * (n * x * s - 2 * h * (x + s - D) + h * h)
                    return up(base, D) - fd(tang, D * anchor * anchor) + up(bonus, n * D * D)
                return max(at(lower), at(upper))

            ss = tuple(axis((al if left else x) + fd(beta * (n * x - 2 * h1), n * D),
                            my, p, P, gamma) for x in (i, I))
            tt = tuple(axis((dr if right else y) + fd(beta * (n * y - 2 * h2), n * D),
                            mx, q, Q, -gamma) for y in (j, J))
            for ix, x in enumerate((i, I)):
                a = al if left else x
                gx = fd((2 * dx - D + x) * D * D, dx * dx)
                first = const - fd(A * gx + qx * min(K * D, gx) + 3 * beta * u, D)
                for iy, y in enumerate((j, J)):
                    d = dr if right else y
                    gy = fd((2 * dy - D + y) * D * D, dy * dy)
                    second = first - fd(E * gy + qy * min(K * D, gy), D)
                    core = midcap if mid else up(x * y - SEVEN * (x + y), D)
                    val = second + core - fd(THREE * (a + d), D)
                    if not mid:
                        val += up(beta * x * y, D * D)
                    val += over(a, x, y, p, P, gamma, h1, ss[ix])
                    val += over(d, y, x, q, Q, -gamma, h2, tt[iy])
                    if val > 0:
                        return None
            return (beta, midcap, h1, h2, ss, tt)

        base = certify(0, mv, 0, 0)
        common = ((i, j, p, q, I, J, P, Q), al, dr, dx, dy)
        if base:
            return ('t', common, (base,))
        if mid:
            top = fd(SEVEN * SEVEN, D)
            mixed = certify(0, -top, 0, 0)
            if not mixed:
                return None
            upper = min(m, top)
            branches = [mixed]
            if upper >= v:
                h1 = max(0, ((i + I + p + P) >> 1) - D)
                h2 = max(0, ((j + J + q + Q) >> 1) - D)
                for band in range(4):
                    low = v + fd(band * (upper - v), 4)
                    high = v + fd((band + 1) * (upper - v), 4)
                    den = isqrt(low * D) + isqrt(high * D)
                    beta = max(0, fd(2 * SEVEN * D, max(1, den)) - D)
                    def ordinate(w):
                        return up((D + beta) * w - 2 * SEVEN * isqrt(w * D), D)
                    line = certify(beta, max(ordinate(low), ordinate(high)), h1, h2)
                    if not line:
                        return None
                    branches.append((low, high, line))
            return ('v', common, tuple(branches))
        h1 = max(0, ((i + I + p + P) >> 1) - D)
        h2 = max(0, ((j + J + q + Q) >> 1) - D)
        for beta in (D >> 3, D >> 2, D >> 1, D, D * 2):
            line = certify(beta, 0, h1, h2)
            if line:
                return ('p', common, (line,))
        return None

    def walk(box, active, level):
        need(level < 110, 'unresolved')
        items = tuple((m, tick(box, m)) for m in active)
        rests = [m for m, item in items if item is None]
        if not rests:
            return (items, -1)
        weights = (5, 5, 1, 1) if rests == [0] else (3, 3, 2, 2)
        dim = max(range(4), key=lambda h: weights[h] * (box[h + 4] - box[h]))
        lo, hi = list(box), list(box)
        lo[dim + 4] = hi[dim] = (box[dim + 4] + box[dim]) >> 1
        need(lo[dim + 4] > box[dim] and hi[dim] < box[dim + 4], 'grid')
        return (items, dim, walk(lo, rests, level + 1), walk(hi, rests, level + 1))

    return walk([0] * 4 + [D] * 4, range(8), 0)

# The decoder accepts rational witnesses, never producer decisions about truth.
# Its table, geometry, radical tests, tree traversal and arithmetic are separate.
SCALE = 335544320000
from functools import lru_cache


@lru_cache(maxsize=16000)
def rational(i):
    return F(i, SCALE)


def localcap(n, a, b):
    return min(F(n - 1, n), a * b - F(pow(max(0, a + b - 1), 2), n))


def chord_ok(z, slope, intercept):
    res = (1 + slope) * z - intercept
    return res <= 0 or pow(res, 2) <= F(49, 25) * z


def parameters(n, case):
    rows = ((530, 530, 980, 0, 0, 0), (610, 380, 1150, -370, 0, 450), (210, 210, 980, 0, 700, 700),
            (210, 210, 610, 0, 0, 0), (260, 174, 540, 90, 0, 100), (139, 139, 474, 0, 234, 234))
    return tuple(F(a, 10000) for a in rows[3 * (n - 3) + case])


def verify(n, case, U, tree):
    AX, AY, B, gamma, QX, QY = parameters(n, case)
    T = F(7, 8) if n == 3 else F(91, 100)
    tau, cut = F(7, 10), F(3, 10)
    K = n + 2
    rsum = 1 - U + n * (AX + AY + B) + (QX + QY) * (n - 1 + (1 - T) * K)
    counts = {}

    def leaf(bounds, mask, proof):
        tag = proof[0]
        L, M, R = [bool(mask & bit) for bit in (1, 2, 4)]
        x, y, s, t = [a for a, b in bounds]
        X, Y, S, V = [b for a, b in bounds]
        if case in (0, 1):
            S = min(S, T)
        if case == 0:
            V = min(V, T)
        if L:
            S = min(S, cut)
        if R:
            V = min(V, cut)
        if tag == 's':
            need(s > S or t > V or (L and s >= cut) or (R and t >= cut), 'side')
            return
        if tag == 'x':
            need(M and ((L and R) or (L and x >= tau) or (R and y >= tau)), 'conflict')
            return
        a, d = localcap(n, X, S), localcap(n, Y, V)
        bc = X * Y
        if M:
            bc = min(bc, tau * max(X, Y))
            if min(x, y) >= tau:
                bc = min(bc, tau * tau)
        if tag == 'k':
            need(a + bc + d <= 3 * U, 'capacity')
            return
        w = max(0, 3 * U - a - d)
        left, right = max(0, 3 * U - bc - d), max(0, 3 * U - bc - a)
        ix = max(x, F(3 * U - d, Y + S) if Y + S else 0, F(w, Y) if Y else 0)
        iy = max(y, F(3 * U - a, X + V) if X + V else 0, F(w, X) if X else 0)
        ps = max(s, F(left, X) if X else 0)
        pt = max(t, F(right, Y) if Y else 0)
        if tag == 'e':
            need(any(z > Z for z, Z in zip((ix, iy, ps, pt), (X, Y, S, V))), 'empty')
            return
        if tag == 'm':
            need(M and all(chord_ok(min(w, tau * tau), 0, j * k - tau * (j + k))
                           for j in (ix, X) for k in (iy, Y)), 'strict-middle')
            return
        need(tag in ('t', 'p', 'v'), 'unknown-tag')
        common, lines = proof[1:]
        bb, al, dr, da, db = common
        low, top = tuple(map(rational, bb[:4])), tuple(map(rational, bb[4:]))
        need(all(l <= h for l, h in zip(low, (ix, iy, ps, pt))), 'invalid-lower')
        need(all(h >= b for h, b in zip(top, (X, Y, S, V))), 'invalid-upper')
        need(all(l <= h for l, h in zip(low, top)), 'flipped')
        need(not L or (rational(al) >= 0 and rational(al) <= (F(left, S) if S else 0)), 'left-degree')
        need(not R or (rational(dr) >= 0 and rational(dr) <= (F(right, V) if V else 0)), 'right-degree')
        if tag == 'v':
            need(M and lines, 'piecewise')
            need(lines[0][0] == 0 and rational(lines[0][1]) >= -tau * tau, 'mixed')
            valid = [lines[0]]
            endpoint = min(tau * tau, bc)
            touched = False
            cursor = w
            for start, end, line in lines[1:]:
                lo, hi = rational(start), rational(end)
                beta, midcap = map(rational, line[:2])
                need(0 <= lo <= cursor and hi >= lo, 'band-start')
                need(chord_ok(lo, beta, midcap) and chord_ok(hi, beta, midcap), 'band-chord')
                touched = touched or lo <= w <= hi
                cursor = max(cursor, hi)
                valid.append(line)
            need((w > endpoint or touched) and cursor >= endpoint, 'band-end')
        else:
            need(len(lines) == 1, 'line-count')
            valid = lines
            if tag == 't':
                need(lines[0][0] == 0, 'plain-beta')
                need(not M or chord_ok(min(w, tau * tau), 0, rational(lines[0][1])), 'radical')
            else:
                need(not M, 'penalty-type')
        for line in valid:
            corners(n, U, AX, AY, B, gamma, QX, QY, K, rsum, L, M, R, common, line)
            reference_corners(n, U, AX, AY, B, gamma, QX, QY, K, rsum, L, M, R, common, line)

    def visit(node, bounds, active, depth):
        items, dim = node[:2]
        need(tuple(i for i, proof in items) == active, 'mask-cover')
        outstanding = []
        for mask, proof in items:
            if proof is None:
                outstanding.append(mask)
            else:
                leaf(bounds, mask, proof)
        if dim == -1:
            need(len(node) == 2 and not outstanding, 'unproved')
            counts[depth] = counts.get(depth, 0) + 1
            return
        need(len(node) == 4 and 0 <= dim < 4 and outstanding, 'split')
        lo, hi = bounds[dim]
        split = F(lo + hi, 2)
        for child, pair in zip(node[2:], ((lo, split), (split, hi))):
            newbounds = bounds[:dim] + (pair,) + bounds[dim + 1:]
            visit(child, newbounds, tuple(outstanding), depth + 1)

    visit(tree, ((F(0), F(1)),) * 4, tuple(range(8)), 0)
    volume = sum(F(cnt, 1 << depth) for depth, cnt in counts.items())
    need(volume == 1, 'volume')
    return sum(counts.values()), max(counts), volume


def corners(n, U, AX, AY, B, gamma, QX, QY, K, rsum, L, M, R, common, line):
    bb, al, dr, da, db = common
    b, m, h, k, ss, tt = line
    need(min(da, db, *ss, *tt) > 0 and min(b, h, k) >= 0, 'positive')
    # Accumulate dimensionless values with one common denominator per xy pair.
    # Coordinates, contraction witnesses and anchors are on the announced grid.
    # Only the comparison kernel uses cleared integer denominators.
    G = SCALE
    ax, ay, be, ga, qx, qy = (int(w * G) for w in (AX, AY, B, gamma, QX, QY))
    un = int(U * G)
    xlo, ylo, slo, tlo, xhi, yhi, shi, thi = bb
    U0 = rsum * G * G
    need(U0.denominator == 1, 'constant-denominator')
    C0 = U0.numerator
    half, tau = divmod(G, 2)[0], divmod(7 * G, 10)[0]
    base = C0 - 3 * b * un
    for xi, X in enumerate((xlo, xhi)):
        for yi, Y in enumerate((ylo, yhi)):
            a, d = (al if L else X), (dr if R else Y)
            middle = m * G if M else X * Y - tau * (X + Y)
            c = base + middle - (G - tau) * (a + d)
            # g tangent numerators correspond to units of G squared.
            ds, dt = ss[xi], tt[yi]
            ad, bd, sd, td = (pow(z, 2) for z in (da, db, ds, dt))
            gar = G * (2 * da - G + X)
            gbr = G * (2 * db - G + Y)
            ca = -G * (ax * gar + qx * min(K * ad, gar))
            cb = -G * (ay * gbr + qy * min(K * bd, gbr))
            cq = n * G
            cd = ad * bd * sd * td * cq
            const = c * cd + ca * bd * sd * td * cq + cb * ad * sd * td * cq
            if not M:
                const += b * n * X * Y * ad * bd * sd * td
            for S, V in itertools.product((slo, shi), (tlo, thi)):
                # Sixteen corners with a separate exact denominator clearing.
                z = const + ((a - half + ga) * S + (d - half - ga) * V) * cd
                den1, den2 = 2 * G - Y - S, 2 * G - X - V
                z -= be * G * G * ((2 * ds - den1) * td + (2 * dt - den2) * sd) * ad * bd * cq
                rect = n * (X * S + Y * V) + h * (h - 2 * (X + S - G)) + k * (k - 2 * (Y + V - G))
                z += b * rect * ad * bd * sd * td
                need(z <= 0, 'corner')

def reference_corners(n, U, AX, AY, B, gamma, QX, QY, K, rsum, L, M, R, common, line):
    # All mathematical values in this independent implementation are Fractions.
    bb, al, dr, da, db = common
    coords = tuple(map(rational, bb))
    xs, ys = coords[0::4], coords[1::4]
    sv, tv = coords[2::4], coords[3::4]
    b, mid, h, k = tuple(map(rational, line[:4]))
    ss, tt = (tuple(map(rational, v)) for v in line[4:])
    dh, dj, aa, dd = map(rational, (da, db, al, dr))
    half, tau = F(1, 2), F(7, 10)
    gx = tuple(F(2 * dh - 1 + x, dh * dh) for x in xs)
    gy = tuple(F(2 * dj - 1 + y, dj * dj) for y in ys)
    CX = tuple(rsum - AX * g - QX * min(K, g) - 3 * b * U for g in gx)
    CY = tuple(-AY * g - QY * min(K, g) for g in gy)
    for i, x in enumerate(xs):
        a = aa if L else x
        for j, y in enumerate(ys):
            d = dd if R else y
            center = mid if M else x * y - tau * (x + y) + b * x * y
            base = CX[i] + CY[j] + center + (tau - 1) * (a + d)
            z1, z2 = ss[i], tt[j]
            bs, bt = F(B, z1 * z1), F(B, z2 * z2)
            base += bs * (2 - y - 2 * z1) + bt * (2 - x - 2 * z2)
            if b:
                base += F(b * (h * (h + 2 - 2 * x) + k * (k + 2 - 2 * y)), n)
            slope1 = a - half + gamma - bs + b * (x - F(2 * h, n))
            slope2 = d - half - gamma - bt + b * (y - F(2 * k, n))
            ends1 = (base + slope1 * sv[0], base + slope1 * sv[1])
            ends2 = (slope2 * tv[0], slope2 * tv[1])
            need(all(w + z <= 0 for w in ends1 for z in ends2), 'direct-corner')


def model(n, target=None):
    # Populate the joint law, not six unrelated one dimensional samples.
    rows = (
        ((3, 10), (13, 20), (3, 4), (11, 20), (2, 5), (2, 3), (3, 4)),
        ((83, 150), (5, 8), (3, 4), (5, 8), (3, 5), (3, 5), (3, 5)),
        ((11, 75), (4, 5), (3, 4), (4, 5), (3, 4), (0, 1), (0, 1)),
        ((12, 25), (29, 40), (17, 20), (19, 30), (21, 40), (27, 40), (31, 40)),
        ((3, 8), (27, 40), (11, 15), (27, 40), (29, 40), (29, 40), (17, 20)),
        ((29, 200), (9, 10), (17, 20), (9, 10), (4, 5), (0, 1), (0, 1)))
    law = []
    for row in rows[3 * (n - 3):3 * (n - 2)]:
        p, a, s, b, c, d, t = (F(*v) for v in row)
        law.extend(((F(p, 2), (a, s, b, c, d, t)), (F(p, 2), (d, t, c, b, a, s))))
    def expect(values):
        return sum(p * v for (p, row), v in zip(law, values))
    need(len(law) == 6 and sum(p for p, row in law) == 1, 'mass')
    need(all(0 <= a <= 1 for p, row in law for a in row), 'support')
    raw = [1 + a * s + b * c + d * t - F(sum(row), 2) for p, row in law for a, s, b, c, d, t in [row]]
    H0 = expect(raw)
    lam = H0 if target is None else target
    need(lam <= H0, 'density')
    for left, right in ((0, 2), (4, 3), (1, 5)):
        need(expect([row[left] - row[right] for p, row in law]) == 0, 'flows')
    xs = [max(row[0], row[2]) for p, row in law]
    ys = [max(row[3], row[4]) for p, row in law]
    inv = lambda z: F(1, 1 - z)
    exd = expect([F(1, 2 - y - row[1]) + F(1, 2 - x - row[5]) for (p, row), x, y in zip(law, xs, ys)])
    need(exd <= n, 'joint')
    fees, losses = [], []
    for seq, side in ((xs, 1), (ys, 5)):
        cost = list(map(inv, seq))
        fees.append(expect(cost))
        H = max(row[side] for p, row in law)
        r = F(n - 1, n)
        need(expect(seq) <= r - F(pow(max(0, H - r), 2), r), 'mean')
        losses.append(max(expect([min(K, g) for g in cost]) - (n - 1 + (1 - H) * K) for K in [0] + cost))
    need(max(fees) <= n and max(losses) <= 0, 'budgets')
    caps = [(localcap(n, a, s), b * c, localcap(n, d, t)) for p, (a, s, b, c, d, t) in law]
    lo = [max(0, 3 * lam - ca - cd) for ca, cb, cd in caps]
    hi = [min(3 * lam, cb) for ca, cb, cd in caps]
    need(all(l <= h for l, h in zip(lo, hi)), 'positions')
    A, C = expect(lo), expect(hi)
    need(A <= lam <= C, 'marginals')
    mix = F(lam - A, C - A) if C > A else 0
    choices = []
    for j, (ca, cb, cd) in enumerate(caps):
        mid = lo[j] + mix * (hi[j] - lo[j])
        total = 3 * lam - mid
        first = min(ca, total) if j % 2 == 0 else max(0, total - cd)
        end = total - first
        need(0 <= mid <= cb and 0 <= first <= ca and 0 <= end <= cd, 'allocation')
        choices.append((first, mid, end))
    for i in range(3):
        need(expect([v[i] for v in choices]) == lam, 'position-mean')
    need(all(sum(v) == 3 * lam for v in choices), 'stationary')
    return (lam, A, C, H0, fees[0], exd, max(losses), expect(xs))


def obstruction(n, trial):
    if model(n)[0] > trial:
        raise Refusal('strict-witness')


def fake_rejections():
    for n, target in ((3, F(9, 25)), (4, F(89, 200))):
        for v in (target, target - F(1, 100000)):
            try:
                obstruction(n, v)
            except Refusal as e:
                need(str(e) == 'strict-witness', 'negative-code')
            else:
                raise Refusal('accepted-false-target')
    fake = (tuple((m, ('k',)) for m in range(8)), -1)
    for n, v in ((3, F(379, 1000)), (4, F(919, 2000))):
        try:
            verify(n, 2, v, fake)
        except Refusal as e:
            need(str(e) == 'capacity', 'fake-code')
        else:
            raise Refusal('accepted-false-root')

def differential():
    # A direct Fraction oracle at fixed points straddles the exact rational
    # zero by less than three squared grid units. It tests signs, not hashes.
    for j in range(1, 12):
        n, case = 3 + j % 2, j % 3
        X, Y, S, V = (F(1 + (k * j) % 18, 20) for k in (3, 5, 7, 11))
        ax, ay, be, ga, qx, qy = parameters(n, case)
        mask = j % 8
        L, M, R = [bool(mask & b) for b in (1, 2, 4)]
        aa, dd = (F(1, 20) if L else X), (F(1, 10) if R else Y)
        dh, dk, ds, dt = F(1, 4), F(2, 5), F(7, 20), F(11, 20)
        pot = lambda val, cen: F(2 * cen - val, cen * cen)
        gx, gy = pot(1 - X, dh), pot(1 - Y, dk)
        K, U, beta = n + 2, F(7, 20), F(j, 10)
        h, k = F(1, 5), F(3, 10)
        sub = lambda x, y, a: x * y + F(a * a - 2 * a * (x + y - 1), n)
        midcap = F(-2, 5)
        center = midcap if M else X * Y - F(7, 10) * (X + Y)
        A = (aa - F(1, 2)) * S + (dd - F(1, 2)) * V - F(3, 10) * (aa + dd)
        A += center + ga * (S - V) + beta * (sub(X, S, h) + sub(Y, V, k) - 3 * U)
        if not M:
            A += beta * X * Y
        A -= ax * gx + ay * gy + qx * min(K, gx) + qy * min(K, gy)
        A -= be * (pot(2 - Y - S, ds) + pot(2 - X - V, dt))
        enc = lambda t: int(t * SCALE)
        box = tuple(map(enc, (X, Y, S, V, X, Y, S, V)))
        common = (box, enc(aa), enc(dd), enc(dh), enc(dk))
        line = (enc(beta), enc(midcap), enc(h), enc(k), (enc(ds),) * 2, (enc(dt),) * 2)
        grid = pow(SCALE, 2)
        target = -A * grid
        k0 = divmod(target.numerator, target.denominator)[0]
        for error in (-1, 2):
            constant = F(k0 + error, grid)
            try:
                corners(n, U, ax, ay, be, ga, qx, qy, K, constant, L, M, R, common, line)
            except Refusal as e:
                need(error > 0 and str(e) == 'corner', 'false-negative')
            else:
                need(error < 0, 'false-positive')


def probes():
    differential()
    for w, b, cap, truth in ((F(1, 4), F(1, 5), F(-2, 5), True),
                             (F(1, 4), F(1, 5), F(-401, 1000), False),
                             (F(1, 16), F(1), F(-9, 40), True)):
        need(chord_ok(w, b, cap) == truth, 'chord-sign')
    for n, u, target in (
            (3, F(9, 25), (F(229421, 720000), F(723, 2000), F(43279, 120000), F(37397, 12600),
                           F(1901066, 634725), F(-1, 504), F(7801, 12000))),
            (4, F(89, 200), (F(751583, 1920000), F(28641, 64000), F(142739, 320000), F(45273, 11440),
                             F(400241, 100100), F(-106, 715), F(2887, 4000)))):
        need(model(n, u)[1:] == target, 'witness-values')
        for i, j in ((8, 11), (19, 18), (7, 19), (13, 9)):
            X, Y = F(i, 20), F(j, 20)
            v = localcap(n, X, Y)
            b = caphi(int(X * D), int(Y * D), n)
            need(v <= rational(b) < v + F(1, SCALE), 'rounded-capacity')
    for bits in (tuple(range(7)), tuple(range(8))):
        tree = (tuple((m, ('k',)) for m in bits), -1)
        try:
            verify(3, 0, F(1), tree)
        except Refusal as e:
            need(len(bits) == 7 and str(e) == 'mask-cover', 'cover-rejected')
        else:
            need(len(bits) == 8, 'mask-omission')
    fake_rejections()


# MUTATION TABLE
def mutations():
    changes = (
        ('v * w * n - k * k', 'v * w * n + k * k'),
        ('max(0, v + w - D)', 'max(0, v + w - HALF)'),
        ('up((n - 1) * D, n)', 'up((n - 2) * D, n)'),
        ('return -fd(-a, b)', 'return fd(a, b)'),
        ('return divmod(a, b)[0]', 'return divmod(a, b)[0] + 1'),
        ('a + b - 1), 2)', 'a + b - 1), 3)'),
        ('a * b - F(pow', 'a * b + F(pow'),
        ('row[left] - row[right]', 'row[left] + row[right]'),
        ('[max(row[0], row[2])', '[min(row[0], row[2])'),
        ('2 - y - row[1]', '2 - y - row[5]'),
        ('(1 - H) * K)', '(1 + H) * K)'),
        ('F(p, 2), (d, t, c, b, a, s)', 'F(p, 2), (d, s, c, b, a, t)'),
        ('sum(row), 2)', 'sum(row), 3)'),
        ('3 * lam - ca - cd', '3 * lam - ca + cd'),
        ('mix * (hi[j] - lo[j])', 'mix * (hi[j] + lo[j])'),
        ('b * c, localcap(n, d, t)', 'b * d, localcap(n, d, t)'),
        ('first = min(ca, total)', 'first = max(ca, total)'),
        ('if model(n)[0] > trial:', 'if model(n)[0] < trial:'),
        (' == active,', ' == tuple(i for i, proof in items),'),
        ('volume == 1,', 'volume == 2,'),
        ('base = C0 - 3 * b * un', 'base = C0 + 3 * b * un'),
        ('X * Y - tau * (X + Y)', 'X * Y + tau * (X + Y)'),
        ('c = base + middle -', 'c = base + middle +'),
        ('2 * da - G + X', '2 * da - G - X'),
        ('K * ad, gar)', 'ad, gar)'),
        ('K * bd, gbr)', 'bd, gbr)'),
        ('(a - half + ga) * S', '(a - half - ga) * S'),
        ('(d - half - ga) * V', '(d - half + ga) * V'),
        ('den2 = 2 * G - Y - S, 2 * G - X - V', 'den2 = 2 * G - Y - V, 2 * G - X - S'),
        ('2 * ds - den1', '2 * ds + den1'),
        ('h - 2 * (X + S - G)', 'h + 2 * (X + S - G)'),
        ('k - 2 * (Y + V - G)', 'k + 2 * (Y + V - G)'),
        ('z += b * rect *', 'z -= b * rect *'),
        ('z <= 0,', 'z >= 0,'),
        ('F(49, 25) * z', 'F(48, 25) * z'),
        ('(1 + slope) * z - intercept', '(1 - slope) * z - intercept'))
    original = Path(__file__).read_bytes()
    source = original.decode('ascii')
    front, token, back = source.partition('# MUTATION TABLE')
    need(token and bytes([13]) not in original and all(len(a) <= 115 for a in source.splitlines()),
         'source-layout')
    need(all(t not in source for t in (chr(47), chr(92), chr(42) * 2)), 'source-tokens')
    with tempfile.TemporaryDirectory() as td:
        path = Path(os.path.join(td, 'variant.py'))
        for j, (before, after) in enumerate(changes):
            need(front.count(before) == 1, 'mutation-location-' + str(j))
            path.write_bytes((front.replace(before, after) + token + back).encode('ascii'))
            cmd = [sys.executable, '-B', '-S']
            if sys.flags.optimize:
                cmd.append('-O')
            child = subprocess.run(cmd + [str(path), '--probe'], capture_output=True, check=False)
            need(child.returncode == 2 and child.stdout.startswith(b'REJECT ') and not child.stderr,
                 'survivor-' + str(j) + ':' + str(child.stdout[:80]))
    return len(changes)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    probes()
    if sys.argv[1:] == ['--probe']:
        print('PROBE_OK')
        return
    need(not sys.argv[1:], 'arguments')
    print('R26 A856 independent exact audit')
    for n, U, gap, lam in ((3, F(379, 1000), 1000, F(9, 25)), (4, F(919, 2000), 2000, F(89, 200))):
        print('law', n, *model(n, lam))
        print('raised law', n, *model(n))
        for case in range(3):
            tree = generator(n, case, fd(D, gap))
            leaves, depth, vol = verify(n, case, U, tree)
            print('root', n, case, 'upper', U, 'leaves', leaves, 'depth', depth, 'volume', vol, 'pending', 0)
    print('false targets 4 rejected; false roots 2 rejected')
    print('physical mutants rejected', mutations())


if __name__ == '__main__':
    try:
        main()
    except Refusal as error:
        print('REJECT', error)
        sys.exit(2)

