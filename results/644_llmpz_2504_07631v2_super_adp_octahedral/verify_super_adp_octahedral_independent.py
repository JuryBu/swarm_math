"""Independent finite models for super ADP => octahedrality. Run offline; add --mutate for fault injection."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import os
import subprocess
import sys

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Fault(Exception):
    pass


def ck(ok, label):
    if not ok:
        raise Fault(label)


def pos(x):
    return max(0, x)  # M01


def potential(x):
    return pos(x) ** 2  # M02


def upper(d, t):
    return potential(d) + 2 * pos(d) * t + t * t  # M03


def advance(d, b, a):
    return d + b - a  # M04


def target(c, e):
    return c - 2 * e  # M05


def cert(x, e):
    return max(-1, x - Q(e, 2))  # M06


def keep(y, x, e):
    return y > x - Q(e, 2)  # M07


def weights(d):
    p = [pos(x) for x in d]
    if sum(p) == 0:
        return [Q(1, len(d))] * len(d)
    return [Q(x, sum(p)) for x in p]  # M08


def cap(n, k):
    return 4 * n * k  # M09


def mean(xs):
    return Q(sum(xs), len(xs))  # M10


def dot(w, a):
    return sum(x * y for x, y in zip(w, a))  # M11


def proj(lam, s):
    return lam[0] * s[0] - lam[1] * s[1]  # M12


def stereo(k, n):
    h = n * n + k * k
    return (Q(n * n - k * k, h), Q(2 * n * k, h))  # M13


def rotate(s):
    return (-s[1], s[0])  # M14


def gain(r, b, m):
    return r + Q(b - r, m)  # M15


def mindot(b):
    return 2 * b * b - 1  # M16


def scaled(b, e):
    return b * (1 - e)  # M17


def roughlow(t):
    return (1 + t) * (1 - t * t)  # M18


def roughratio(t):
    return Q(2 * roughlow(t) - 2, t)  # M19


def roughpoly(t):
    return 2 - 2 * t - 2 * t * t  # M20


def neteval(t, e):
    return t * (1 - 2 * e) + 1 - e  # M21


def mul(z, t):
    return (z[0] * t[0] - z[1] * t[1], z[0] * t[1] + z[1] * t[0])  # M22


def sq(z):
    return z[0] ** 2 + z[1] ** 2  # M23


def inv(z):
    return (Q(z[0], sq(z)), Q(-z[1], sq(z)))  # M24


def productstep(p, e):
    return p * (1 - e)  # M25


def priv(a, mag):
    return (1 - a) * mag  # M26


def common(a, z):
    return (a * z[0], a * z[1])  # M27


def sqrtplus_ge(rad, offset, rhs):
    return offset >= rhs or rad >= (rhs - offset) ** 2  # M28


def linfty_bound(h):
    return max(1 + h, 1)  # M29


def hilbert_sq_bound(h):
    return 2 + 2 * h  # M30


def deficits():
    grid = sorted({Q(i, j) for i in range(-9, 10) for j in (1, 2, 4, 7)})
    for d, t in product(grid, repeat=2):
        u = d + t
        want = u * u if u > 0 else 0
        p = d if d > 0 else 0
        ck(pos(d) == p and potential(u) == want, "positive part and square")
        ck(upper(d, t) == (p + t) ** 2 and want <= upper(d, t), "majorant")
    e = Q(1, 8)
    for f in [Q(-1), Q(-31, 32), Q(0), Q(1)]:
        for y in [Q(-1), f - Q(1, 16), f, Q(1)]:
            ck(keep(y, f, e) == (16 * (f - y) < 1), "strict cut")
            ck(cert(f, e) == Q(max(-16, 16 * f - 1), 16), "clip below -1")
    for c in (0, Q(1, 2), 1):
        for a in [-1, 1, Q(1, 3)]:
            b = target(c, e)
            ck(c - b == Q(1, 4) and abs(b - a) <= 2, "corner")
    ck(weights([-5, 0, -1]) == [Q(1, 3)] * 3, "arbitrary zero branch")
    ck(weights([3, -6, 1]) == [Q(3, 4), 0, Q(1, 4)], "normalized positive deficits")
    return len(grid) ** 2


def game(n, rounds):
    # Simplex actions e_k; each discrete functional is specified by its bounded evaluations on the vertices.
    # Odd-popcount masks force incompatible maxima on some rounds; later choices must respect earlier cuts.
    masks = [m for m in range(1 << n) if bin(m).count("1") % 2 == 1]
    fs = [set(masks) for i in range(n)]
    def val(i, m, k):
        return Q(7 * int(i == k) + ((m >> k) & 1), 8)
    c, eps = Q(7, 8 * n), Q(1, 64)
    b, d = target(c, eps), [0] * n
    trace = []
    reduced = 0
    for j in range(1, rounds + 1):
        w = weights(d)
        ck(sum(w) == 1 and min(w) >= 0, "probability")
        choices = [[max(val(i, m, k) for m in fs[i]) for i in range(n)] for k in range(n)]
        k = max(range(n), key=lambda h: (dot(w, choices[h]), -((h - j) % n)))
        best = choices[k]
        ck(dot(w, best) >= c, "uniform weighted oracle")
        a = [cert(v, eps) for v in best]
        ck(dot(w, a) >= b, "retained weighted payoff")
        prev = [set(f) for f in fs]
        fs = [{m for m in fs[i] if keep(val(i, m, k), best[i], eps)} for i in range(n)]
        reduced += sum(len(f) - len(g) for f, g in zip(prev, fs))
        ck(all(g and g <= f for f, g in zip(prev, fs)), "nested nonempty")
        trace.append((k, a))
        d0 = d
        d = [advance(x, b, y) for x, y in zip(d0, a)]
        ck(sum(pos(x) * (b - y) for x, y in zip(d0, a)) <= 0, "weighted drift")
        ck(cap(n, j) == n * j * (2 ** 2), "worst accumulated square")
        ck(sum(map(potential, d)) <= cap(n, j), "energy induction")
        for i in range(n):
            ck(d[i] == j * b - sum(p[i] for _, p in trace), "signed cumulative deficit")
    for i, f in enumerate(fs):
        for m in f:
            retained = [val(i, m, k) for k, _ in trace]
            floors = [a[i] for _, a in trace]
            ck(all(x >= y for x, y in zip(retained, floors)), "same witness every round")
            avg = mean(retained)
            ck(avg * rounds == sum(retained) and avg >= mean(floors), "barycenter")
            ck(pos(b - avg) ** 2 * rounds <= 4 * n, "final simultaneous bound")
    ck(reduced > 0, "actual shrinkage")
    return reduced


def circle(n):
    arc = [stereo(k, n) for k in range(n)]
    ans = []
    for _ in range(4):
        ans.extend(arc)
        arc = [rotate(v) for v in arc]
    return ans


def phases():
    b, e = Q(12, 13), Q(1, 23)
    count = 0
    for n in (3, 4, 5):
        net = circle(n)
        ck(len(set(net)) == 4 * n and all(sq(u) == 1 for u in net), "rational rotations")
        for k in range(n):
            x, y = net[k]
            ck((1 + x) * k == n * y and x > 0 and y >= 0, "stereographic chart")
        for u, v in zip(net, net[1:] + net[:1]):
            cc = u[0] * v[0] + u[1] * v[1]
            ck(u[0] * v[1] > u[1] * v[0], "positive orientation")
            ck(mindot(b) + 1 == 2 * b ** 2 and cc >= mindot(b), "half-gap coverage certificate")
        for s in circle(17):
            for u in net:
                r = proj(u, s)
                ck(r == mul(u, s)[0] and r == u[0] * s[0] - u[1] * s[1], "complex-linear rotation")
            ck(max(proj(u, s) for u in net) >= b, "circle samples")
    for net, bound in [([(1, 0), (-1, 0)], Q(1)), (circle(3), b)]:
        samples = net if bound == 1 else circle(4)
        m = len(net)
        for s0, s1 in product(samples, repeat=2):
            for r in [Q(0), Q(1, 3), Q(7, 8)]:
                level = gain(r, bound, m)
                ck((level - r) * m == bound - r and level > r, "bootstrap gain")
                rows = []
                for s in (s0, s1):
                    amp = 1 - Q(e, 2)
                    row = [max(r - Q(e, 2), amp * proj(lam, s)) for lam in net]
                    ck(scaled(bound, e) == bound - bound * e, "phase amplitude")
                    ck(max(row) > scaled(bound, e) and mean(row) > level - e, "average before weights")
                    rows.append(row)
                for w in ((1, 0), (0, 1), (Q(2, 5), Q(3, 5))):
                    scores = [dot(w, col) for col in zip(*rows)]
                    ck(mean(scores) == w[0] * mean(rows[0]) + w[1] * mean(rows[1]), "weights commute")
                    ck(max(scores) > level - e, "one rotation after weighting")
                    count += 1
    return count


def endpoints():
    for n in range(3, 55):
        t = Q(1, n)
        ck(roughlow(t) == 1 + t - t * t - t ** 3, "opposite-point witness")
        q = roughratio(t)
        ck(q == roughpoly(t) and t * q == 2 * (1 + t) * (1 - t * t) - 2, "rough ratio")
        ck(0 < 2 - q <= 3 * t, "squeeze")
        for u in [0, t, 1, n]:
            e = t * t
            ck(neteval(u, e) - (u + 1) * (1 - 2 * e) == e, "radial net")
    return 52


def embedding():
    # v_j=(1-a_j)e_j+a_j e_shared in complex l_1. Private summands have rational magnitudes;
    # a common coordinate can cancel or have irrational modulus, handled by exact squared comparison.
    phases0 = [(0, 0, 0), (2, 0, 2), (-1, 0, 1), (0, -1, 1), (Q(3, 5), Q(4, 5), 1)]
    ct = 0
    for triple in product(phases0, repeat=3):
        zsum = (0, 0)
        private = mass = 0
        factor = Q(1)
        for j, (x, y, mag) in enumerate(triple):
            z = (x, y)
            ck(sq(z) == mag ** 2, "complex modulus")
            if mag:
                ck(mul(z, inv(z)) == (1, 0) and mul(z, (0, 1)) == (-y, x), "complex division")
            a = Q(1, 2 ** (j + 4))
            factor = productstep(factor, 2 * a)
            ck(factor == Qprod([1 - Q(1, 2 ** (k + 3)) for k in range(j + 1)]), "iteration")
            ck(factor >= 1 - sum(Q(1, 2 ** (k + 3)) for k in range(j + 1)), "positive product")
            c = common(a, z)
            ck(c == tuple(a * v for v in z) and priv(a, mag) + a * mag == mag, "distorted unit vectors")
            zsum = (zsum[0] + c[0], zsum[1] + c[1])
            private += priv(a, mag)
            mass += mag
            ck(sqrtplus_ge(sq(zsum), private, factor * mass), "lower l1 embedding")
            ck(private <= mass and sq(zsum) <= (mass - private) ** 2, "upper l1 embedding")
        ct += 1
    for a, b, r in product(range(5), range(4), range(7)):
        ck(sqrtplus_ge(a, b, r) == (r <= b or (r - b) * (r - b) <= a), "isolating radical")
    return ct


def Qprod(lst):
    ans = 1
    for v in lst:
        ans *= v
    return ans


def contrasts():
    # In either field W={|z_1|<h} meets the sphere at e_2; x=e_1.
    for k in range(2, 17):
        h = Q(1, k)
        ck(linfty_bound(h) == 1 + h < 2, "sup ball weak-open cap")
        ck(hilbert_sq_bound(h) == 2 * (1 + h) < 4, "Hilbert weak-open cap")
    # Every slice of the sup ball has a norming corner: choose y_j=conj(f_j)/|f_j|.
    coeff = [(0, 0, 0), (1, 0, 1), (-3, 4, 5), (0, -2, 2)]
    for a, b in product(coeff, repeat=2):
        evals = []
        for x, y, mag in (a, b):
            u = (Q(x, mag), Q(-y, mag)) if mag else (1, 0)
            ck(sq(u) == 1, "corner unimodular")
            evals.append(mul((x, y), u))
        ck(sum(v[0] for v in evals) == a[2] + b[2] and all(v[1] == 0 for v in evals), "slice attained")
    return 15


def suite():
    return dict(deficit_pairs=deficits(), nested_removals=[game(n, 37) for n in (2, 3, 4)],
                phase_weight_tests=phases(), rough_scales=endpoints(), scalar_triples=embedding(),
                contrast_scales=contrasts())


# Replace exactly the expression on a tagged return line, on disk, and run the resulting file as a child.
ALT = [
    "min(0, x)", "pos(x)", "potential(d) - 2 * pos(d) * t + t * t", "d - b + a", "c + 2 * e",
    "min(-1, x - Q(e, 2))", "y >= x - Q(e, 2)", "[Q(x, len(d)) for x in p]", "2 * n * k",
    "Q(sum(xs), len(xs) + 1)", "sum(x + y for x, y in zip(w, a))", "lam[0] * s[0] + lam[1] * s[1]",
    "(Q(n * n + k * k, h), Q(2 * n * k, h))", "(s[1], -s[0])", "r + (b - r) * m", "2 * b - 1",
    "b * (1 + e)", "(1 - t) * (1 - t * t)", "Q(2 * roughlow(t) - 1, t)", "2 - 2 * t + 2 * t * t",
    "t * (1 - e) + 1 - e", "(z[0] * t[0] + z[1] * t[1], z[0] * t[1] + z[1] * t[0])",
    "z[0] ** 2 - z[1] ** 2", "(Q(z[0], sq(z)), Q(z[1], sq(z)))", "p - e", "(1 + a) * mag",
    "(a * z[1], a * z[0])", "offset >= rhs and rad >= (rhs - offset) ** 2", "min(1 + h, 1)", "2 - 2 * h",
]


def flagstate():
    f = sys.flags
    return (f.dont_write_bytecode, f.no_site, f.optimize)


def mutate():
    base = Path(__file__).read_bytes().decode("ascii").splitlines(keepends=True)
    B, S, O = flagstate()
    flags = (["-B"] if B else []) + (["-S"] if S else []) + ["-O"] * O
    mode = ",".join(map(str, flagstate()))
    checks = []
    with TemporaryDirectory() as td:
        for idx, expr in enumerate(ALT, 1):
            mark = "  # M%02d" % idx
            orig = [j for j, line in enumerate(base) if line.rstrip("\n").endswith(mark)]
            ck(len(orig) == 1, "unique line")
            j = orig[0]
            lines = base[:]
            lines[j] = "    return " + expr + mark + "\n"
            ck(sum(u != v for u, v in zip(lines, base)) == 1, "one physical source change")
            path = Path(td).joinpath("m%02d.py" % idx)
            path.write_bytes("".join(lines).encode("ascii"))
            cmd = [sys.executable] + flags + [str(path), "--child", mode]
            p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=dict(os.environ))
            ck(p.returncode == 11 and not p.stderr and p.stdout.startswith(b"KILL "), "mutant %02d" % idx)
            checks.append(p.stdout.decode("ascii").strip()[5:])
    return checks


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--child":
        if sys.argv[2] != ",".join(map(str, flagstate())):
            return 19
        try:
            suite()
        except Fault as exc:
            print("KILL " + str(exc))
            return 11
        return 0
    print(json.dumps(suite(), sort_keys=True))
    if sys.argv[1:] == ["--mutate"]:
        kills = mutate()
        print(json.dumps(dict(killed=len(kills), witnesses=kills, survivors=0), sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
