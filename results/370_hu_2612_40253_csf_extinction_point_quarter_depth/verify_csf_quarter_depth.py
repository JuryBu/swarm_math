"""Exact zero-float verifier for the CSF quarter-depth proof (Python >=3.9 stdlib).
Certifies:
  1. Darboux & alternating-series arctangent enclosures for diffusivity c > 0 (27 cases);
  2. Endpoint outward normal branches, projection jets, and antiperiodic exceptional modes;
  3. Free commutative polynomial ring identities over Q (jet, static slack, 3-fold harmonic);
  4. Exact affine static slack, four-quadrant triangle equality, extreme needles & strip;
  5. Rational median interval enclosures and 360 certified queried polygon caps;
  6. --mutate: 12 physical source-file mutants executed in isolated temp .py subprocesses.
"""
import argparse
from fractions import Fraction as Q
import os
import random
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")


class Failed(Exception):
    pass


def check(ok, msg):
    if not ok:
        raise Failed(msg)


def to_q(x):
    return x if isinstance(x, Q) else Q(x)


def qdiv(a, b):
    qa = to_q(a)
    qb = to_q(b)
    check(qb != 0, "ZERO_DIV")
    return Q(qa.numerator * qb.denominator, qa.denominator * qb.numerator)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def wedge(x, y):
    return x[0] * y[1] - x[1] * y[0]


def sub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def hull(p):
    pts = sorted(set(p))
    halves = []
    for seq in (pts, pts[::-1]):
        h = []
        for v in seq:
            while len(h) >= 2 and wedge(sub(h[-1], h[-2]), sub(v, h[-1])) <= 0:
                h.pop()
            h.append(v)
        halves += h[:-1]
    return halves


def polygon_area(p):
    if len(p) < 3:
        return Q(0)
    o = p[0]
    total = sum(wedge(sub(p[i], o), sub(p[i + 1], o)) for i in range(1, len(p) - 1))
    return qdiv(abs(total), 2)


def cut(p, a, b, h):
    pts = []
    for x, y in zip(p, p[1:] + p[:1]):
        s = a * x[0] + b * x[1] - h
        t = a * y[0] + b * y[1] - h
        if s >= 0:
            pts.append(x)
        if s * t < 0:
            pts.append(tuple(qdiv(s * w - t * v, s - t) for v, w in zip(x, y)))
    return pts


def cap(p, a, b, h):
    return polygon_area(cut(p, a, b, h))


def enclosing_c(r, rp, M, count):
    lo = Q(0)
    hi = Q(0)
    for i in range(count):
        s = Q(2 * i, count) - 1
        t = Q(2 * i + 2, count) - 1
        a, b = sorted((rp + s * M, rp + t * M))
        low = Q(0) if a <= 0 <= b else min(a * a, b * b)
        high = max(a * a, b * b)
        lo += qdiv(1, r * r + high)
        hi += qdiv(1, r * r + low)
    return qdiv(lo, count), qdiv(hi, count)


def atan_unit(x, n=70):
    check(abs(x) <= Q(3, 4), "ATAN_DOMAIN")
    val = Q(0)
    for k in range(n):
        term = qdiv(((-1) ** k) * (x ** (2 * k + 1)), 2 * k + 1)
        val += term
    nxt = val + qdiv(((-1) ** n) * (x ** (2 * n + 1)), 2 * n + 1)
    return sorted((val, nxt))


def normal_vectors(M, rp, r):
    return ((M + rp, r), (M - rp, -r))


def flow_projection(c, cp, M, Mp, C, S):
    return c * M * C + (cp * M + c * Mp) * S


def quotient_numerator(q, qp, C, S):
    return qp * S - q * C


def test_coeff():
    checks = 0
    for r in (Q(1), Q(2), Q(7)):
        for rp in (Q(-1, 4), Q(0), Q(1, 8)):
            for M in (Q(-1, 3), Q(0), Q(2, 5)):
                small = enclosing_c(r, rp, M, 8)
                a, b = enclosing_c(r, rp, M, 32)
                check(0 < small[0] <= a <= b <= small[1] <= qdiv(1, r * r), "DIFFUSIVITY")
                if M == 0:
                    check(a == b == qdiv(1, r * r + rp * rp), "DIFFUSIVITY")
                else:
                    P = atan_unit(qdiv(rp + M, r))
                    N = atan_unit(qdiv(rp - M, r))
                    x, y = sorted((qdiv(P[0] - N[1], 2 * r * M), qdiv(P[1] - N[0], 2 * r * M)))
                    check(a <= x <= y <= b, "ATAN_ID")
                checks += 1
    print("PASS exact diffusivity and independent alternating atan brackets:", checks)


def test_jets():
    samples = [
        (Q(2), Q(3), Q(-4), Q(-1), Q(7, 3), Q(-2, 3)),
        (Q(1), Q(0), Q(-1), Q(3), Q(6), Q(1)),
        (Q(-1), Q(2), Q(1), Q(-4), Q(1, 2), Q(-2)),
    ]
    for m, mp, mpp, mppp, r, rp in samples:
        M = m + mpp
        Mp = mp + mppp
        norm = normal_vectors(M, rp, r)
        tang = ((-r, M + rp), (r, M - rp))
        check(
            dot(norm[0], tang[0]) == 0
            and dot(norm[1], tang[1]) == 0
            and norm[0][1] > 0 > norm[1][1],
            "NORMAL_BRANCH",
        )
        c = Q(9, 4)
        cp = Q(-5, 7)
        for k in range(-5, 6):
            t = Q(k, 5)
            C = qdiv(1 - t * t, 1 + t * t)
            S = qdiv(2 * t, 1 + t * t)
            Ft = flow_projection(c, cp, M, Mp, C, S)
            Fpp = Mp * S - M * C
            check(Ft - c * Fpp == M * (2 * c * C + cp * S), "JET_MAX")
            check(quotient_numerator(m, mp, C, S) == -(m * C - mp * S), "EXCEPTION")
    vals = []
    for C, S in ((Q(3, 5), Q(4, 5)), (Q(-3, 5), Q(4, 5))):
        q = S ** 3
        qp = 3 * S * S * C
        vals.append(q * C - qp * S)
    check(vals[0] < 0 < vals[1], "ANTIPERIODIC")
    print("PASS endpoint normals, projection jets, exceptional and translated modes")


def quadrant_limit():
    return Q(1) + Q(1, 2)


def static_certificate(a, b, d):
    return 4 * (a + b) - 2 * (a + d)


def test_static():
    for A, B, C in ((0, 0, 0), (2, 0, 0), (0, 1, 0), (0, 0, 1), (3, 1, 1)):
        a = Q(1, 2) + A
        b = Q(1, 2) + B
        d = quadrant_limit() - C
        check(static_certificate(a, b, d) == 2 * A + 4 * B + 2 * C, "STATIC_SLACK")
    p = [(Q(-2), Q(-1)), (Q(2), Q(-1)), (Q(0), Q(1))]
    a = cap(cut(p, 1, 0, 0), 0, 1, 0)
    b = cap(cut(p, -1, 0, 0), 0, 1, 0)
    d = cap(cut(p, 1, 0, 0), 0, -1, 0)
    check((a, b, d) == (Q(1, 2), Q(1, 2), quadrant_limit()), "QUADRANTS")
    check(qdiv(cap(p, 0, 1, 0), polygon_area(p)) == Q(1, 4), "SHARPNESS")
    for L, s in ((1, 0), (20, 7), (10000, -123), (10 ** 8, 10 ** 5)):
        body = [(L * x + s * y, y) for x, y in p]
        check(cap(body, 1, -s, 0) * 2 == polygon_area(body), "AFFINE_BISECTION")
        check(cap(body, 0, 1, 0) * 4 == polygon_area(body), "SHARPNESS")
    for L in (Q(1), Q(8), Q(10000)):
        for t in (Q(0), Q(1, 2), Q(1, 5)):
            top = (Q(0), Q(1))
            left = (-L, Q(0))
            right = (L, Q(0))
            tri = [left, right, top]
            aa = qdiv(1 - t, 2)
            bb = qdiv(1 + t, 2)
            U = (-L * aa, 1 - aa)
            V = (L * bb, 1 - bb)
            pt = (qdiv(t * L, 2), Q(1, 2))
            check(wedge(sub(pt, U), sub(V, U)) == 0, "OFF_AXIS")
            check(
                qdiv(polygon_area([top, U, V]), polygon_area(tri)) == qdiv(1 - t * t, 4),
                "OFF_AXIS",
            )
    for M in (1, 2, 10, 100, 10 ** 5):
        tri = [(Q(-M - 1), Q(-M)), (Q(M + 1), Q(-M)), (Q(0), Q(1))]
        check(4 * cap(tri, 0, 1, 0) == cap(tri, 0, 1, -1), "STRIP")
    print("PASS exact affine static slack, four quadrants, extreme triangles and strip")


def median_interval(p, a, b):
    vals = [a * x + b * y for x, y in p]
    lo = min(vals)
    hi = max(vals)
    A = polygon_area(p)
    for _ in range(35):
        c = qdiv(lo + hi, 2)
        if 2 * cap(p, a, b, c) > A:
            lo = c
        else:
            hi = c
    return lo, hi


def chord_mid(p, a, b, c):
    pts = cut(p, a, b, c)
    sec = [v for v in pts if a * v[0] + b * v[1] == c]
    check(len(set(sec)) == 2, "CHORD")
    lo_pt = min(sec)
    hi_pt = max(sec)
    return tuple(qdiv(s + t, 2) for s, t in zip(lo_pt, hi_pt))


def test_polys():
    rng = random.Random(20261224)
    n = 0
    for _ in range(12):
        pts = [(Q(rng.randrange(-50, 51)), Q(rng.randrange(-45, 46))) for _ in range(11)]
        body = hull(pts)
        A = polygon_area(body)
        for a, b in ((1, 0), (2, 3), (-3, 5)):
            lo, hi = median_interval(body, a, b)
            mid_cuts = [a * x + b * y for x, y in body if lo < a * x + b * y < hi]
            cuts = sorted(set([lo, hi] + mid_cuts))
            zs = [chord_mid(body, a, b, c) for c in cuts]
            for u, v in ((1, 0), (0, 1), (1, 2), (-2, 3), (3, -4)):
                rho = [u * x + v * y for x, y in zs]
                ok_pos = 4 * cap(body, u, v, max(rho)) >= A
                ok_neg = 4 * cap(body, -u, -v, -min(rho)) >= A
                check(ok_pos and ok_neg, "POLY_DEPTH")
                n += 2
    print("PASS rational median enclosures and certified queried caps:", n)


def poly(s):
    return {s: Q(1)}


def plus(*terms):
    out = {}
    for p in terms:
        for k, v in p.items():
            out[k] = out.get(k, Q(0)) + v
    return {k: v for k, v in out.items() if v}


def mul(p, q):
    parts = [{"".join(sorted(i + j)): a * b} for i, a in p.items() for j, b in q.items()]
    return plus(*parts)


def times(n, p):
    return {i: n * a for i, a in p.items()}


def test_symbolic():
    c, cp, m, mp, C, S = [poly(s) for s in "cdmnuv"]
    Ft = plus(mul(mul(c, m), C), mul(plus(mul(cp, m), mul(c, mp)), S))
    Fpp = plus(mul(mp, S), times(-1, mul(m, C)))
    diff = plus(Ft, times(-1, mul(c, Fpp)))
    check(diff == mul(m, plus(times(2, mul(c, C)), mul(cp, S))), "SYMBOLIC_JET")
    a = plus({"": Q(1, 2)}, poly("a"))
    b = plus({"": Q(1, 2)}, poly("b"))
    d = plus({"": Q(3, 2)}, times(-1, poly("e")))
    slack = plus(times(4, plus(a, b)), times(-2, plus(a, d)))
    check(slack == {"a": Q(2), "b": Q(4), "e": Q(2)}, "SYMBOLIC_AREA")
    u = poly("t")
    gap = plus({"": Q(1, 2)}, times(-2, u), times(2, mul(u, u)))
    v = plus(u, {"": Q(-1, 2)})
    check(gap == times(2, mul(v, v)), "HARMONIC_ENVELOPE")
    e = Q(1, 64)
    R = 2
    c0 = Q(1, R * R)
    check(R > 24 * e and flow_projection(c0, 0, 0, 24 * e, 0, Q(-1, 2)) == -12 * e * c0, "HARMONIC_DRIFT")
    print("PASS symbolic polynomial certificates; smooth threefold asymmetric-to-inversion envelope")


def core():
    test_coeff()
    test_jets()
    test_symbolic()
    test_static()
    test_polys()


MUTATIONS = [
    ("DIFFUSIVITY", "hi += qdiv(1, r * r + low)", "hi += qdiv(1, r * r + high)"),
    ("DIFFUSIVITY", "return qdiv(lo, count), qdiv(hi, count)", "return qdiv(-lo, count), qdiv(hi, count)"),
    ("ATAN_ID", "atan_unit(qdiv(rp - M, r))", "atan_unit(qdiv(M - rp, r))"),
    ("NORMAL_BRANCH", "return ((M + rp, r), (M - rp, -r))", "return ((M + rp, r), (M + rp, -r))"),
    ("JET_MAX", "return c * M * C + (cp * M + c * Mp) * S", "return c * M * C + (cp * M - c * Mp) * S"),
    ("EXCEPTION", "return qp * S - q * C", "return qp * S + q * C"),
    ("STATIC_SLACK", "return Q(1) + Q(1, 2)", "return Q(1) + Q(2, 3)"),
    ("STATIC_SLACK", "return 4 * (a + b) - 2 * (a + d)", "return 4 * (a + b) - (a + d)"),
    ("QUADRANTS", "if s * t < 0:", "if s * t > 0:"),
    ("POLY_DEPTH", "return tuple(qdiv(s + t, 2) for s, t in zip(lo_pt, hi_pt))",
     "return tuple(qdiv(s + 3 * t, 4) for s, t in zip(lo_pt, hi_pt))"),
    ("HARMONIC_DRIFT", "flow_projection(c0, 0, 0, 24 * e, 0, Q(-1, 2)) == -12 * e * c0",
     "flow_projection(c0, 0, 0, 24 * e, 0, Q(-1, 2)) == 12 * e * c0"),
    ("ANTIPERIODIC", "check(vals[0] < 0 < vals[1], \"ANTIPERIODIC\")",
     "check(vals[0] > 0 > vals[1], \"ANTIPERIODIC\")"),
]


def mutate():
    with open(os.path.abspath(__file__), "rb") as fh:
        src = fh.read().decode("utf-8")
    main_part, tail_part = src.split("MUTATIONS = [", 1)
    failures = []
    with tempfile.TemporaryDirectory() as tmp:
        for i, (tag, old, new) in enumerate(MUTATIONS):
            check(main_part.count(old) == 1, "MUTATION_TARGET_" + str(i))
            path = os.path.join(tmp, "mutation_%02d.py" % i)
            mut_src = main_part.replace(old, new, 1) + "MUTATIONS = [" + tail_part
            with open(path, "wb") as out_f:
                out_f.write(mut_src.encode("utf-8"))
            run = subprocess.run(
                [sys.executable, "-B", "-S", path],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                encoding="utf-8",
                timeout=90,
            )
            marker = "CHECK_FAILED " + tag
            if run.returncode != 3 or marker not in run.stderr:
                failures.append((i, tag, run.returncode, run.stderr[-180:]))
            else:
                print("KILLED %02d %s" % (i, tag))
    check(not failures, "MUTATION_SURVIVORS " + repr(failures))
    print("PASS file-based mutations:", len(MUTATIONS))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    core()
    if args.mutate:
        mutate()


if __name__ == "__main__":
    try:
        main()
    except Failed as exc:
        print("CHECK_FAILED " + str(exc), file=sys.stderr)
        sys.exit(3)
