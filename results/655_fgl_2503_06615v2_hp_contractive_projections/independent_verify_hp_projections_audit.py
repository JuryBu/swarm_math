"""Clean-room exact checks for the Hardy projection audit. No external inputs."""
import sys
from fractions import Fraction as F
from math import factorial, gcd


def need(condition, name):
    if not condition:
        raise ValueError(name)


def moments():
    cases = tailcases = 0
    for den in range(2, 13):
        for num in range(1, den):
            if gcd(num, den) != 1:
                continue
            p = F(num, den)
            b = p * F(1, 2)
            c = [F(1)]
            product = F(1)
            for k in range(1, 42):
                c.append(F(c[-1] * (b - k + 1), k))
                product *= b - k + 1
                need(c[-1] == F(product, factorial(k)), "binomial product")
                need(0 < abs(c[-1]) <= F(b, k), "summable square majorant")
            need(c[1]**2 == F(num**2, 4 * den**2), "second coefficient")
            need(c[2]**2 == (b * (1 - b) * F(1, 2))**2, "fourth coefficient")
            # q(X)q(1/X): Laurent constant term from ordered pairs, independent of the norm series.
            for x in [F(j, 16) for j in range(17)]:
                a = [ck * x**k for k, ck in enumerate(c)]
                for n in (2, 4, 11):
                    zeroth = sum(a[i] * a[j] for i in range(n + 1) for j in range(n + 1) if i - j == 0)
                    first = sum(c[k]**2 * x**(2*k) for k in range(n + 1))
                    need(zeroth == first, "constant Laurent coefficient")
                    next_term = a[n + 1]**2
                    # For x<1 successive squares have ratio <= x^2. At x=1,
                    # c_k^2 <= b^2/k^2 <= b^2/[k(k-1)] and the latter telescopes.
                    upper = F(next_term, 1 - x*x) if x < 1 else F(b*b, n)
                    extended = sum(y*y for y in a[n+1:])
                    need(0 <= next_term <= extended <= upper, "two tail bounds")
                    need((not x) or next_term > 0, "strict first omitted term when x>0")
                    if x <= F(1, 2):
                        remainder = sum(y*y for y in a[2:])
                        need(a[2]**2 <= remainder <= F(4, 3) * c[2]**2 * x**4, "uniform fourth-order bound")
                    if x == 1:
                        need(first >= 1 + b*b > 1, "endpoint is above one")
                    tailcases += 1
            # t = pi*y^den in the positive half-integral reduces to den*y^(den-num-1) dy.
            exponent = den - 1 - num
            antiderivative_factor = F(den, exponent + 1)
            need(exponent >= 0 and antiderivative_factor * (exponent + 1) == den, "power primitive")
            need(antiderivative_factor == F(1, 1 - p), "normalized singular integral")
            cases += 1
    return cases, tailcases


def atan_bounds(x):
    # For 0<=x<=1/2, an even number of terms is a lower alternating-series bound.
    need(0 <= x <= F(1, 2), "atan range reduction")
    lo = sum(F((-1)**j * x**(2*j + 1), 2*j + 1) for j in range(22))
    return lo, lo + F(x**45, 45)


def angle_grid():
    l5, h5 = atan_bounds(F(1, 5))
    l239, h239 = atan_bounds(F(1, 239))
    # tan(2a)=5/12, tan(4a)=120/119, tan(4a-b)=1 with 0<4a-b<pi/2.
    tangent2 = F(2 * F(1, 5), 1 - F(1, 25))
    tangent4 = F(2 * tangent2, 1 - tangent2**2)
    need(F(tangent4 - F(1, 239), 1 + F(tangent4, 239)) == 1, "Machin identity")
    pi_lo, pi_hi = 16*l5 - 4*h239, 16*h5 - 4*l239
    need(3 < pi_lo < pi_hi < F(22, 7), "pi enclosure")
    checks = 0
    for j in range(129):
        x = F(j, 128)  # x=tan(t/4), 0<=t<=pi. The negative angles give conjugates.
        s = F(2*x, 1 + x*x)
        c = F(1 - x*x, 1 + x*x)
        cos_t, sin_t = c*c - s*s, 2*s*c
        need(cos_t*cos_t + sin_t*sin_t == 1, "circle point")
        chord2 = 2 - 2*cos_t
        need(chord2 == 4*s*s, "half angle")
        if 0 < x < 1:
            if x <= F(1, 2):
                _, h = atan_bounds(x)
                need(s * pi_lo >= 4*h, "inner chord bound")
            else:
                # atan(x)=pi/4-atan((1-x)/(1+x)); use the upper bound on pi.
                l, _ = atan_bounds(F(1 - x, 1 + x))
                need((1 - s)*pi_hi <= 4*l, "outer chord bound")
        else:
            need(s == x, "endpoint equality")
        for m in range(65):
            r = F(m, 64)  # also tests r=1 by continuity
            distance2 = (1 - r*cos_t)**2 + (r*sin_t)**2
            need(distance2 == 1 - 2*r*cos_t + r*r, "radial polynomial")
            need(4*distance2 >= chord2, "radial triangle")
            checks += 1
    return checks


# Gaussian rationals, with first-linear inner product.
Z = (F(0), F(0))
O = (F(1), F(0))


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def bar(x):
    return (x[0], -x[1])


def mul(x, y):
    return (x[0]*y[0] - x[1]*y[1], x[0]*y[1] + x[1]*y[0])


def scale(q, x):
    return (q*x[0], q*x[1])


def total(items):
    out = Z
    for x in items:
        out = add(out, x)
    return out


def dot(x, y):
    return total(mul(a, bar(b)) for a, b in zip(x, y))


def norm2(x):
    return sum(a*a + b*b for a, b in x)


def powers(x, count):
    out = [O]
    for _ in range(1, count):
        out.append(mul(out[-1], x))
    return out


def project(matrix, x):
    return [total(mul(a, b) for a, b in zip(row, x)) for row in matrix]


def hilbert():
    pairs = rejected = identities = nonreal = 0
    for d in range(2, 8):
        basis = [[O if i == j else Z for j in range(d)] for i in range(d)]
        for seed in range(1, 5):
            v = [(F(i - seed, d), F(seed + 2*i, d + 1)) for i in range(d)]
            nv = norm2(v)
            s = [[scale(F(1, nv), mul(x, bar(y))) for y in v] for x in v]
            # Build a rank-one oblique projection by adding a nonzero perpendicular functional.
            perp = [bar(v[1]), scale(-1, bar(v[0]))] + [Z] * (d - 2)
            need(dot(v, perp) == Z, "perpendicular perturbation")
            ob = [[add(s[i][j], mul(v[i], bar(perp[j]))) for j in range(d)] for i in range(d)]
            for mat, orth in [(s, True), (ob, False)]:
                cols = [project(mat, e) for e in basis]
                need(all(project(mat, u) == u for u in cols), "idempotence not assumed from name")
                herm = all(mat[i][j] == bar(mat[j][i]) for i in range(d) for j in range(d))
                violations = 0
                for i, u in enumerate(cols):
                    for j, e in enumerate(basis):
                        w = [add(y, scale(-1, z)) for y, z in zip(e, cols[j])]
                        need(project(mat, w) == [Z]*d, "kernel membership")
                        nw = norm2(w)
                        uv = dot(u, w)
                        if nw == 0:
                            need(uv == Z, "zero kernel vector")
                            continue
                        t = scale(F(-1, nw), uv)
                        mingap = norm2([add(y, mul(t, z)) for y, z in zip(u, w)]) - norm2(u)
                        need(mingap == -F(norm2([uv]), nw), "completed square, complex t")
                        need((mingap < 0) == (uv != Z), "contractivity criterion")
                        violations += int(mingap < 0)
                        pairs += 1
                need((violations == 0) == herm == orth, "full range/kernel test versus Hermitian adjoint")
                rejected += int(violations > 0)
            for a in [(F(2, 5), F(-1, 4)), (F(-1, 2), F(1, 3)), Z]:
                ap = powers(a, d)
                kernel = [bar(x) for x in ap]
                pk = project(s, kernel)
                for n, e in enumerate(basis):
                    col = project(s, e)
                    ev = total(mul(c, z) for c, z in zip(col, ap))
                    need(ev == dot(col, kernel) == dot(e, pk) == bar(pk[n]), "evaluation and two adjoints")
                    nonreal += int(ev != bar(ev))
                    identities += 1
    need(rejected and nonreal, "tests must distinguish wrong conjugation and oblique projection")
    return pairs, rejected, identities, nonreal


def rotations():
    total_cases = strict = 0
    for k in range(2, 21):
        for eps in (F(1, 11), F(2, 9), F(7, 15)):
            spectrum = {k - 1: eps, k: F(1), k + 1: eps}
            averaged = {j: a for j, a in spectrum.items() if j % k == 0}
            need(averaged == {k: 1}, "root-of-unity mean")
            for j in range(49):
                x = F(j, 48)
                c = F(1 - x*x, 1 + x*x)
                for sign in (1, -1):
                    y = 2*eps*c*sign
                    # For p=1/2: tangent bound sqrt(1+y)<=1+y/2 is exact after squaring.
                    tangent = 1 + F(y, 2)
                    need(1 + y > 0 and tangent > 0, "positive symbol and tangent")
                    gap = tangent*tangent - (1 + y)
                    need(gap == F(y*y, 4) and (gap > 0) == (y != 0), "strict square-root Jensen")
                    need(tangent + (1 - F(y, 2)) == 2, "paired tangent mean")
                    strict += int(gap > 0)
                    total_cases += 1
    return total_cases, strict


def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="strict", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", errors="strict", newline="\n")
    n, tails = moments()
    print("series/integral: %d reduced exponents; %d exact partial-sum/tail cases" % (n, tails))
    print("geometry: %d rational (angle,radius) pairs" % angle_grid())
    print("Hilbert: %d minimized gaps; %d oblique rejections; %d reproductions; %d nonreal" % hilbert())
    print("rotations: %d rational tangent cases; %d strict" % rotations())
    print("PASS: finite exact checks; the universal assertions use the written proofs.")


if __name__ == "__main__":
    main()
