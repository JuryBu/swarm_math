"""Offline exact tests for a closed Lie ball and its real projective action."""
import itertools
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q


def need(ok, label):
    if not ok:
        raise ValueError(label)


class G:
    """The field of Gaussian rationals. No machine complex arithmetic."""

    def __init__(self, x=0, y=0):
        if isinstance(x, G):
            self.a, self.b = x.a, x.b
        else:
            self.a, self.b = Q(x), Q(y)

    def __add__(self, other):
        other = G(other)
        return G(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return G(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-G(other))

    def __rsub__(self, other):
        return G(other) + (-self)

    def __mul__(self, other):
        other = G(other)
        return G(self.a * other.a - self.b * other.b, self.a * other.b + self.b * other.a)

    __rmul__ = __mul__

    def abs2(self):
        return self.a ** 2 + self.b ** 2

    def inv(self):
        f = Q(1, self.abs2())
        return G(self.a * f, -self.b * f)

    def conj(self):
        return G(self.a, -self.b)

    def __eq__(self, other):
        other = G(other)
        return self.a == other.a and self.b == other.b


I = G(0, 1)
half = Q(1, 2)


def quad(z):
    return sum(v * v for v in z)


def hs(z):
    return sum(v.abs2() for v in z)


def chart(z):
    w = quad(z)
    return ((1 + w) * half, I * (1 - w) * half) + z


def dval(w):
    return w[0] - I * w[1]


def readout(w):
    return tuple(v * dval(w).inv() for v in w[2:])


def invariants(w):
    u, v = w[:2]
    delta = u.a * v.b - u.b * v.a
    herm = u.abs2() + v.abs2() - hs(w[2:])
    bil = u * u + v * v - quad(w[2:])
    return bil, herm, delta


def inside(z, strict=False):
    qc = quad(z).abs2()
    if strict:
        return qc < 1 and 2 * hs(z) < 1 + qc
    return qc <= 1 and 2 * hs(z) <= 1 + qc


def chart_suite():
    count = 0
    statuses = set()
    for coeff in itertools.product((-2, -1, 0, 1, 2), repeat=4):
        a, b, c, e = (Q(k, 2) for k in coeff)
        z = (G(a, b), G(c, e))
        # In two real dimensions the squared spin norm is trace plus twice unsigned area.
        norm2 = a*a + b*b + c*c + e*e + 2 * abs(a*e - b*c)
        w = chart(z)
        bil, herm, orient = invariants(w)
        need(inside(z) == (norm2 <= 1) and inside(z, True) == (norm2 < 1), "norm test")
        need(bil == 0 and dval(w) == 1 and readout(w) == z, "chart normalization")
        statuses.add((norm2 > 1) - (norm2 < 1))
        for scale in (G(1), G(-1, 2)):
            a1 = tuple(scale * t for t in w)
            b1, h1, o1 = invariants(a1)
            d = dval(a1)
            cp = a1[0] + I*a1[1]
            need(4*o1 == d.abs2() - cp.abs2(), "oriented discriminant")
            need(2*h1 == d.abs2() + cp.abs2() - 2*hs(a1[2:]), "Hermitian identity")
            need(b1 == 0 and readout(a1) == z, "scaled chart")
            need((h1 >= 0 and o1 >= 0) == inside(z), "closed component")
        count += 1
    need(statuses == {-1, 0, 1}, "all strata")
    w = (G(1), -I, G(), G())
    need(dval(w) == 0 and invariants(w)[2] < 0, "opposite chart")
    w = (G(), G(), G(1), I)
    need(invariants(w)[0] == 0 and invariants(w)[1] < 0, "null spatial alternative")
    return count


def boost(w, a, b, c, s):
    r = list(w)
    r[a] = c*w[a] + s*w[b]
    r[b] = s*w[a] + c*w[b]
    return tuple(r)


def maximal(z, t):
    v = quad(z)
    gain = (1 - t*t) * (1 + 2*t*z[0] + t*t*v).inv()
    return (t + gain * (z[0] + t*v),) + tuple(gain*k for k in z[1:])


def minimal(z, t, root):
    plus = z[0] - I*z[1]
    minus = z[0] + I*z[1]
    rec = (1 + t*plus).inv()
    a = (t + plus)*rec
    b = (minus + t*quad(z))*rec
    return ((a+b)*half, I*(a-b)*half) + tuple(root*rec*v for v in z[2:])


def mobius_suite():
    count = 0
    for m, n in ((4, 3), (3, 4), (-4, 3)):
        t, root = Q(m, 5), Q(n, 5)
        for k, j, v in itertools.product((-1, 0, 1), repeat=3):
            z = (G(Q(k, 8), Q(j, 9)), G(Q(j, 7), Q(v, 8)), G(Q(v, 6), Q(k, 10)))
            w = chart(z)
            c = Q(1+t*t, 1-t*t)
            s = Q(2*t, 1-t*t)
            w1 = boost(w, 0, 2, c, s)
            need(readout(w1) == maximal(z, t), "maximal transvection")
            c, s = Q(1, root), Q(t, root)
            w2 = boost(boost(w, 0, 2, c, s), 1, 3, c, s)
            need(readout(w2) == minimal(z, t, root), "minimal transvection")
            need(invariants(w2)[:2] == invariants(w)[:2] and inside(readout(w2), True), "lift")
            count += 1
    return count


def tr(a):
    return tuple(zip(*a))


def mm(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(r, c)) for c in tr(b)) for r in a)


def plus(a, b, sign=1):
    return tuple(tuple(x+sign*y for x, y in zip(r, s)) for r, s in zip(a, b))


def times(a, k):
    return tuple(tuple(k*x for x in r) for r in a)


eye = ((1, 0), (0, 1))
zero = ((0, 0), (0, 0))


def det(a):
    return a[0][0]*a[1][1] - a[0][1]*a[1][0]


def inv(a):
    f = Q(1, det(a))
    return times(((a[1][1], -a[0][1]), (-a[1][0], a[0][0])), f)


def graph(x, action):
    # Build image by acting on two actual graph basis vectors.
    columns = [action((u, v, w, z)) for (u, v), (w, z) in zip(eye, tr(x))]
    upper = tr([col[:2] for col in columns])
    lower = tr([col[2:] for col in columns])
    return mm(lower, inv(upper)), upper, lower


def defect(x):
    return plus(eye, mm(tr(x), x), -1)


def positive(a):
    return a[0][0] >= 0 and a[1][1] >= 0 and det(a) >= 0


def graph_suite():
    xs = []
    for vals in itertools.product((-1, 0, 1), repeat=4):
        for k in (1, 2):
            a, b, c, d = (Q(v, k) for v in vals)
            x = ((a, b), (c, d))
            if positive(defect(x)):
                xs.append(x)

    def action(col):
        u, v, y, z = boost(boost(col, 0, 2, Q(5, 3), Q(4, 3)), 1, 3, Q(13, 5), Q(-12, 5))
        return -v, u, z, -y

    for x in xs:
        y, m, n = graph(x, action)
        need(det(m) > 0 and mm(y, m) == n, "graph placement")
        need(positive(defect(y)), "contraction")
        need(mm(mm(tr(m), defect(y)), m) == defect(x), "transport of Gram form")
    return len(xs)


def join(x, v):
    return v + tuple(sum(k*t for k, t in zip(row, v)) for row in x)


def rank_suite():
    def rotation(w):
        return -w[1], w[0], w[2], w[3]

    def axial(w):
        return boost(w, 0, 2, Q(5, 3), Q(4, 3))

    for rank, x, op, u, lam in (
            (2, zero, rotation, (G(1), I), -I),
            (1, ((1, 0), (0, 0)), axial, (G(1), G()), G(3)),
            (0, eye, axial, (G(1), G()), G(3))):
        w = join(x, u)
        y, a, b = graph(x, op)
        f = defect(x)
        actual = 2 if det(f) != 0 else int(any(t for row in f for t in row))
        need(actual == rank and y == x and det(a) > 0, "invariant rank")
        need(op(w) == tuple(lam*j for j in w), "real or rotational eigenline")
        bi, he, ori = invariants(w)
        need(bi == 0 and he >= 0 and ori >= 0 and inside(readout(w)), "rank chart")
        need(inside(readout(w), True) == (rank == 2), "rank stratum")

    # Prescribe R on the diagonal null graph and its inverse transpose on the dual null graph.
    s = ((0, -1), (4, 0))

    def lift(w):
        u = tuple((a+b)*half for a, b in zip(w[:2], w[2:]))
        v = tuple((a-b)*half for a, b in zip(w[:2], w[2:]))
        m = mm(s, tr([u]))
        n = mm(tr(inv(s)), tr([v]))
        return tr(plus(m, n))[0] + tr(plus(m, n, -1))[0]

    for spatial in ((0, 0), (2, -1)):
        test = (G(1), G(2)) + tuple(G(k) for k in spatial)
        need(invariants(lift(test))[:2] == invariants(test)[:2], "dual null pairing")
    y, a, b = graph(eye, lift)
    need(y == eye and a == s, "null action")
    for sign in (-1, 1):
        v = (G(1), sign*2*I)
        w = join(eye, v)
        need(lift(w) == tuple((-sign*2*I)*k for k in w), "conjugate eigenvectors")
        bi, he, ori = invariants(w)
        need(bi == 0 and he == 0 and sign*ori > 0, "conjugate orientation")
        need(inside(readout(w)) == (sign == 1), "unique closed-chart choice")
    return 5


def shifts():
    # Untwisted: verify the geometric tail without replacing the infinite shift by a cycle.
    t = Q(2, 3)
    r, s = Q(1-t*t, 1+t*t), Q(2*t, 1+t*t)
    for n in range(1, 13):
        rows = [s*r**k for k in range(n)]
        need(sum(k*k for k in rows) + r**(2*n) == 1, "shift tail norm")
        need(rows == [s] + [r*k for k in rows[:-1]], "shift recurrence")

    # c=4, s0=sqrt(15). Store every spatial row divided by the common factor s0.
    # Only s0^2 occurs in Gram forms. sqrt(c)=2 is exact, and t=s0*(1/5).
    count = 0
    for co, si in ((0, 1), (Q(3, 5), Q(4, 5)), (Q(-3, 5), Q(4, 5))):
        a = ((4*co, -si), (4*si, co))
        j = inv(a)
        power, gram, prev = eye, zero, ((1, 0),)
        v = (G(1), 2*I)
        full_q, full_h = G(Q(-1, 3)), Q(5, 9)
        q_partial, h_partial = G(), Q(0)
        old_z = G()
        for n in range(1, 15):
            power = mm(power, j)
            row = (power[0],)
            need(mm(row, a) == prev, "twisted shift intertwining")
            prev = row
            gram = plus(gram, times(mm(tr(row), row), 15))
            tail = mm(tr(power), power)
            need(plus(gram, tail) == eye, "twisted Gram telescope")
            if co == 0:
                # xi is the coordinate z_n divided by s0; direct i U g_te recurrence.
                xi = (row[0][0]*v[0] + row[0][1]*v[1])*Q(1, 3)
                tsq = Q(3, 5)
                gain = (1-tsq)*(1 + tsq*full_q).inv()
                direct = I*(Q(1, 5)*(1 + gain*full_q) if n == 1 else gain*old_z)
                need(xi == direct, "twisted Mobius fixed chart")
                old_z = xi
                q_partial += 15*xi*xi
                h_partial += 15*xi.abs2()
                tv = tuple(t[0]*Q(1, 3) for t in mm(power, tr([v])))
                need(q_partial + quad(tv) == full_q, "mixed quadratic tail")
                need(h_partial + hs(tv) == full_h, "mixed Hilbert tail")
                need(2*full_h == 1 + full_q.abs2() and 0 < full_q.abs2() < 1, "mixed boundary")
            count += 1
    return count


def baseline():
    print("grid=%d mobius=%d graphs=%d eigenlines=%d telescopes=%d" %
          (chart_suite(), mobius_suite(), graph_suite(), rank_suite(), shifts()))


def mutations():
    # Each anchor is matched only among executable lines above the mutation driver.
    changes = (
        ("sum(v * v for v in z)", "sum(v.conj() * v for v in z)"),
        ("I * (1 - w) * half", "I * (1 + w) * half"),
        ("w[0] - I * w[1]", "w[0] + I * w[1]"),
        ("u.a * v.b - u.b * v.a", "u.b * v.a - u.a * v.b"),
        ("u.abs2() + v.abs2() - hs", "u.abs2() - v.abs2() - hs"),
        ("u * u + v * v - quad", "u * u - v * v - quad"),
        ("qc <= 1 and 2 * hs(z)", "qc <= 1 or 2 * hs(z)"),
        ("qc < 1 and 2 * hs(z) <", "qc < 1 and 2 * hs(z) <="),
        ("2 * abs(a*e - b*c)", "abs(a*e - b*c)"),
        ("r[a] = c*w[a] + s*w[b]", "r[a] = c*w[a] - s*w[b]"),
        ("r[b] = s*w[a] + c*w[b]", "r[b] = s*w[a] - c*w[b]"),
        ("1 + 2*t*z[0]", "1 + t*z[0]"),
        ("z[0] + t*v", "z[0] - t*v"),
        ("plus = z[0] - I*z[1]", "plus = z[0] + I*z[1]"),
        ("minus + t*quad(z)", "minus - t*quad(z)"),
        ("root*rec*v for v", "rec*v for v"),
        ("return mm(lower, inv(upper))", "return mm(inv(upper), lower)"),
        ("mm(tr(x), x), -1", "mm(x, tr(x)), -1"),
        ("det(m) > 0 and mm", "det(m) < 0 and mm"),
        ("rank == 2),", "rank == 1),"),
        ("tr(inv(s)), tr([v])", "s, tr([v])"),
        ("sign*ori > 0", "sign*ori < 0"),
        ("== (sign == 1)", "== (sign == -1)"),
        ("Q(2*t, 1+t*t)", "Q(t, 1+t*t)"),
        ("s*r**k for k in range(n)", "s*r**(k+1) for k in range(n)"),
        ("a = ((4*co, -si), (4*si, co))", "a = ((4*co, si), (4*si, co))"),
        ("row = (power[0],)", "row = (power[1],)"),
        ("mm(tr(row), row), 15", "mm(tr(row), row), 16"),
        ("mm(tr(power), power)", "mm(power, tr(power))"),
        ("full_q, full_h = G(Q(-1, 3))", "full_q, full_h = G(Q(1, 3))"),
        ("else gain*old_z)", "else old_z)"),
        ("h_partial += 15*xi.abs2()", "h_partial += 14*xi.abs2()"),
    )
    with open(__file__, "rb") as src:
        raw = src.read()
    need(raw.isascii() and b"\r" not in raw and max(map(len, raw.splitlines())) <= 115, "format")
    top, marker, bot = raw.decode("ascii").partition("\ndef mutations():")
    need(marker != "", "driver delimiter")
    with tempfile.TemporaryDirectory() as tmp:
        for k, (old, new) in enumerate(changes):
            need(top.count(old) == 1, "anchor: " + old)
            name = os.path.join(tmp, "change_%02d.py" % k)
            modified = top.replace(old, new) + marker + bot
            need(sum(a != b for a, b in zip(raw.decode("ascii").splitlines(), modified.splitlines())) == 1,
                 "one changed physical line")
            with open(name, "wb") as fp:
                fp.write(modified.encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            proc = subprocess.run([sys.executable] + flags + [name, "--child"], capture_output=True)
            need(proc.returncode == 42 and proc.stdout == b"witness refused\n" and not proc.stderr,
                 "surviving or invalid mutant: " + old)
    print("refused=%d fresh exact-math mutants" % len(changes))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] == ["--mutate"]:
        mutations()
    elif sys.argv[1:] == ["--child"]:
        try:
            baseline()
        except (ValueError, ZeroDivisionError):
            print("witness refused")
            sys.exit(42)
    elif not sys.argv[1:]:
        baseline()
    else:
        sys.exit(2)
