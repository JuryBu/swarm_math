"""Independent finite tests of the faithful-root and infinitesimal-polar arguments."""
import itertools
import json
import sys


class CheckError(Exception):
    pass


def need(ok, message):
    if not ok:
        raise CheckError(message)


class Scalars:
    zero, one = 0, 1

    def add(self, a, b):
        return (a + b) % 5

    def mul(self, a, b):
        return (a * b) % 5

    def neg(self, a):
        return (-a) % 5


class Quadratic:
    def __init__(self, base, u, v):
        self.base, self.u, self.v = base, u, v
        self.zero = self.inc(base.zero)
        self.one = self.inc(base.one)
        self.t = (base.zero, base.one)

    def inc(self, a):
        return a, self.base.zero

    def add(self, a, b):
        return tuple(self.base.add(x, y) for x, y in zip(a, b))

    def mul(self, a, b):
        op = self.base
        p = op.mul(a[1], b[1])
        l = op.add(op.mul(a[0], b[0]), op.mul(self.v, p))
        h = op.add(op.add(op.mul(a[0], b[1]), op.mul(a[1], b[0])), op.mul(self.u, p))
        return l, h

    def neg(self, a):
        return tuple(self.base.neg(x) for x in a)


def open_root(a, b, c, ring):
    k = pow(c, 3, 5)
    if a == 0:
        h = pow(b, 3, 5)
        z, w = (-h * c) % 5, (-k * b) % 5
        r, emb = ring, lambda x: x % 5
    else:
        h = pow(a, 3, 5)
        r = Quadratic(ring, (-h * b) % 5, (-h * c) % 5)
        z, w = r.t, ((-k * b) % 5, (-k * a) % 5)
        emb = lambda x: r.inc(x % 5)
    q = Quadratic(r, r.zero, z)
    f = lambda x: q.inc(emb(x))
    return q, f, q.t, q.mul(q.inc(w), q.t)


def nagata(op, x, y, z):
    a, m, n = op.add, op.mul, op.neg
    d = a(m(x, z), m(y, y))
    return a(a(x, n(m(a(y, y), d))), n(m(m(z, d), d))), a(y, m(z, d))


def derivative(op, x, y, z, row):
    dual = Quadratic(op, op.zero, op.zero)
    return tuple(nagata(dual, *[(v, op.one if j == i else op.zero) for j, v in enumerate((x, y, z))])[row][1] for i in range(3))


def mixed(A, B, C):
    coeff, lin, con, p = ((-(2 * B * B + C), B, 4, 2) if A == 2 else (-(3 * B * B + C), 3 * B, 3, 4))
    op, f, z, w = open_root(coeff % 5, lin % 5, con, Scalars())
    a, m, n = op.add, op.mul, op.neg
    Z = m(z, z)
    need(m(w, z) == op.one, "explicit unit")
    need(a(a(m(f(coeff), m(Z, Z)), m(f(lin), Z)), f(con)) == op.zero, "lifted root")
    q = a(f(1), m(m(f(4), f(B)), Z)) if A == 2 else a(f(3), m(f(B), Z))
    x = m(a(a(f(p), n(q)), n(m(q, q))), m(w, m(w, w)))
    need(derivative(op, x, m(q, w), z, 0) == (f(A), f(B), f(C)), "original x differential")
    return 1


def shear(pair, z, moves, reverse=False):
    x, y = pair
    for axis, scale, a, b, c in (reversed(moves) if reverse else moves):
        old, other = (x, y) if axis == 0 else (y, x)
        corr = a * other * other + b * z * other + c * z * z
        if reverse:
            val = (pow(scale, 3, 5) * (old - corr)) % 5
        else:
            val = (scale * old + corr) % 5
        x, y = (val, y) if axis == 0 else (x, val)
    return x, y


def extension_checks():
    count = 0
    for j, x, y, z in itertools.product(range(2), range(5), range(5), range(5)):
        row = (lambda u, v: v) if j else (lambda u, v: (u - 2 * v ** 3) % 5)
        moves = [(0, 2, 1, 3, 1), (1, 4, 1, 2, 3), (0, 3, 4, 1, 0)]
        affine = lambda a, b, t: ((a + b + 3 + t) % 5, (a + 2 * b + 1 + 4 * t) % 5)
        def to_zero(pair):
            u, v = shear(pair, 3, moves, True)
            yy = (v - u + 2) % 5
            xx = (u - 3 - yy) % 5
            return xx, yy
        h = shear(affine(x, y, z), (3 + 2 * z) % 5, moves)
        u, v = to_zero(h)
        need(shear(affine(u, v, 0), 3, moves) == h, "actual zero-fiber inverse")
        p = (row(u, v) - 4 * 3) % 5
        f = (p + 4 * (3 + 2 * z)) % 5
        need(f == (row(u, v) + 3 * z) % 5, "zero-fiber extension")
        a, b = nagata(Scalars(), 0, y, z)
        out = nagata(Scalars(), a, (-b) % 5, z)
        need(out == (0, -y % 5), "signed inverse slab")
        count += 1
    words = list(itertools.product(range(3), repeat=5))
    need(all(min(w.count(i) for i in range(3)) <= 1 for w in words), "axis capacity")
    strict = [w for w in words if all(a != b for a, b in zip(w, w[1:]))]
    need(len(strict) == 48, "adjacent distinct count")
    return count, len(words), len(strict)


def verify():
    ring = Scalars()
    count = sum(mixed(a, b, c) for a, b, c in itertools.product((2, 3), range(5), range(5)) if b or c)
    ycases = xcases = 0
    for b in range(1, 5):
        for c in range(5):
            h = pow(b, 3, 5)
            k = Quadratic(ring, 0, h * c % 5)
            op = Quadratic(k, k.zero, k.zero)
            x, y, z = op.inc(k.mul(k.inc(h * c % 5), k.t)), op.inc(k.t), op.t
            slope = k.inc(h), k.mul(k.add(k.t, k.t), k.inc(h))
            target = tuple(op.mul(slope, op.inc(k.inc(j))) for j in (0, b, c))
            need(derivative(op, x, y, z, 1) == target and slope[1][1] != 0, "nonconstant y polar")
            ycases += 1
            for zz in (1, 2):
                u = pow(zz, 3, 5)
                slope = -h * u * u % 5
                q = 3 * (slope * c - 3) % 5
                xx, yy = (3 - q - q * q) * pow(u, 3, 5) % 5, q * u % 5
                need(derivative(ring, xx, yy, zz, 0) == tuple((slope * j) % 5 for j in (0, b, c)), "x transverse")
                xcases += 1
    op = Quadratic(ring, 0, 0)
    need(derivative(op, op.zero, op.t, op.one, 0) == ((1, 3), op.zero, op.zero), "x infinitesimal")
    n, words, strict = extension_checks()
    return dict(mixed=count, y_towers=ycases, x_transverse=xcases, x_axis=1, zero_fibers=n, axis_words=words, strict=strict)


def main():
    from pathlib import Path
    source = Path(__file__).read_text(encoding="utf-8").split("def main():")[0]
    result = verify()
    changes = (
        ("op.mul(self.v, p)", "op.mul(self.u, p)"),
        ("op.mul(self.u, p)", "op.mul(self.v, p)"),
        ("(-k * a) % 5", "(k * a) % 5"),
        ("(-k * b) % 5", "(k * b) % 5"),
        ("a(m(x, z), m(y, y))", "a(m(x, z), m(z, y))"),
        ("a(y, m(z, d))", "a(y, n(m(z, d)))"),
        ("op.one if j == i", "op.one if j != i"),
        ("a(f(1), m(m(f(4), f(B)), Z))", "a(f(2), m(m(f(4), f(B)), Z))"),
        ("3 * (slope * c - 3)", "3 * (slope * c - 2)"),
        ("slope = k.inc(h), k.mul(k.add(k.t, k.t), k.inc(h))", "slope = k.inc(h), k.zero"),
        ("(old - corr)", "(old + corr)"),
        ("(v - u + 2) % 5", "(v - u + 1) % 5"),
        ("(row(u, v) + 3 * z) % 5", "(row(u, v) + 2 * z) % 5"),
        ("a, (-b) % 5, z", "a, b % 5, z"),
    )
    for before, after in changes:
        need(before in source, "control site")
        env = {"__name__": "changed"}
        exec(compile(source.replace(before, after), "changed", "exec"), env)
        try:
            env["verify"]()
        except env["CheckError"]:
            continue
        raise CheckError("control survived: " + before)
    result["rejected"] = len(changes)
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    main()
