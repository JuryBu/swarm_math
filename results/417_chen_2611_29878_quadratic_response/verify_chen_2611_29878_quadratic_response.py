from __future__ import annotations

import ast
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

Z = (F(0), F(0))
ONE = (F(1), F(0))


def need(test, message):
    if not test:
        raise RuntimeError(message)


def cadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cscale(a, s):
    return (s * a[0], s * a[1])


def put(out, k, c):
    w = cadd(out.get(k, Z), c)
    if w != Z:
        out[k] = w
    else:
        out.pop(k, None)


def add(a, b):
    out = dict(a)
    for k, c in b.items():
        put(out, k, c)
    return out


def scale(a, s):
    return {k: cscale(c, s) for k, c in a.items() if s}


def sub(a, b):
    return add(a, scale(b, -1))


def mul(a, b):
    out = {}
    for i, c in a.items():
        for j, e in b.items():
            put(out, i + j, cmul(c, e))
    return out


def derivative(a):
    return {k: cmul((0, k), c) for k, c in a.items() if k}


def primitive(a):
    need(0 not in a, "nonzero primitive mean")
    return {k: cmul((0, F(-1, k)), c) for k, c in a.items()}


def transfer(a, d):
    return {k // d: c for k, c in a.items() if k % d == 0}


def pull(a, d):
    return {k * d: c for k, c in a.items()}


def inverse(a, d):
    need(0 not in a, "nonzero resolvent mean")
    out = {}
    while a:
        out = add(out, a)
        a = transfer(a, d)
    return out


def differential(a, d):
    return scale(derivative(transfer(a, d)), -1)


def quadratic(u, v, h, d):
    a = derivative(derivative(transfer(mul(u, u), d)))
    b = derivative(transfer(mul(h, u), d))
    return sub(add(differential(v, d), scale(a, F(1, 2))), b)


def lifts(h, k, e, w, d):
    m = primitive(sub(transfer(h, d), h))
    u = add(pull(m, d), e)
    second = primitive(sub(transfer(k, d), k))
    square = scale(derivative(transfer(mul(u, u), d)), F(1, 2))
    flux = sub(add(second, square), transfer(mul(h, u), d))
    return u, add(w, pull(flux, d))


def mode(k, real, imag):
    return {k: (F(real), F(imag)), -k: (F(real), -F(imag))}


def direct_product_at(a, b, n):
    result = Z
    for i, (r, s) in a.items():
        t, u = b.get(n - i, Z)
        result = (result[0] + r * t - s * u, result[1] + s * t + r * u)
    return result


def weak(a, b, h, n, d):
    # Test the transfer expansion against exp(-i*n*x) in the angle coordinate.
    p = a.get(n * d, Z)
    v = b.get(n * d, Z)
    sq = direct_product_at(a, a, n * d)
    cross = direct_product_at(h, a, n * d)
    linear = (n * p[1], -n * p[0])
    t = F(-(n * n), 2)
    quad = (n * (v[1] + cross[1]) + t * sq[0], -n * (v[0] + cross[0]) + t * sq[1])
    return linear, quad


def slope(level, index):
    # Exact Takagi slope of a dyadic chord; all omitted terms vanish at its endpoints.
    left = F(index, 1 << level)
    right = F(index + 1, 1 << level)

    def tent(x):
        r = x % 1
        return min(r, 1 - r)

    delta = sum(F(1, 1 << j) * (tent((1 << j) * right) - tent((1 << j) * left))
                for j in range(level))
    return (1 << level) * delta


def lacunary(j, order):
    return F(1, 2 * (1 << j) ** order)


def local_weights(a, b):
    # An unnormalized centered direction in a two-point weighted fiber.
    return b, -a


def scalar_flux(B, s, b):
    return sub(add(B, mul(s, derivative(s))), mul(b, s))


def zero_jet(K, b0):
    return K * K - K * b0


def threshold_checks():
    for d in (3, 4, 5, -3, -5):
        direction = mode(1, 1, 0)
        variance = transfer(mul(direction, direction), d)
        need(variance == {0: (F(2), F(0))}, "global direction has constant positive variance")
    # In the doubled target coordinate s and b use only odd frequencies (antiperiodic).
    s = mode(1, 0, -1)
    b = mode(3, 2, 1)
    prescribed = mode(4, 1, -1)
    B = add(prescribed, sub(mul(b, s), mul(s, derivative(s))))
    need(all(k % 2 == 0 for k in B), "periodic scalar residual")
    need(scalar_flux(B, s, b) == prescribed, "scalar construction")
    for K in range(2, 9):
        for b0 in range(-2, 3):
            h0 = zero_jet(K, b0)
            need(F(h0, K) + b0 - K == 0, "simple-zero compatibility")
            need(F(h0, K * K) + 1 == 2 - F(b0, K), "singular linearization")


def checks():
    threshold_checks()
    count = 0
    for d in (-4, -3, -2, 2, 3, 4):
        for p in (1, 3, 5):
            h = add(mode(p, 2, -1), mode(2 * abs(d), -3, p))
            k = add(mode(2, -p, 3), mode(d * d, 4, 1))
            e = mode(abs(d) + 1, 1, p)
            w = mode(2 * abs(d) + 1, -2, 1)
            need(transfer(e, d) == transfer(w, d) == {}, "kernel")
            u, v = lifts(h, k, e, w, d)
            need(sub(u, pull(transfer(u, d), d)) == e, "first free component")
            need(sub(v, pull(transfer(v, d), d)) == w, "second free component")
            first = differential(u, d)
            second = quadratic(u, v, h, d)
            need(inverse(first, d) == h and inverse(second, d) == k, "target recovery")
            need(transfer(pull(h, d), d) == h, "right inverse")
            need(derivative(primitive(k)) == k, "primitive")
            need(sub(h, transfer(h, d)) == first, "first residual")
            need(sub(k, transfer(k, d)) == second, "second residual")
            coeffs = set(first) | set(second)
            upper = max([abs(n) for n in u] + [abs(n) for n in v] + [abs(n) for n in h])
            for n in range(-2 * upper - 1, 2 * upper + 2):
                a, b = weak(u, v, h, n, d)
                need(a == first.get(n, Z) and b == second.get(n, Z), "duality")
                coeffs.discard(n)
                count += 1
            need(not coeffs, "frequency coverage")
    u = mode(1, 1, 0)
    q = quadratic(u, {}, {}, 2)
    need(q == mode(1, F(-1, 2), 0), "zero-first square")
    _, v = lifts({}, {}, u, {}, 2)
    need(not quadratic(u, v, {}, 2) and not quadratic(scale(u, -1), v, {}, 2), "two solutions")
    need(bool(quadratic({}, v, {}, 2)), "midpoint obstruction")
    for n in range(1, 9):
        for i in range(1 << n):
            old = slope(n, i)
            need(slope(n + 1, 2 * i) == old + 1, "left dyadic slope")
            need(slope(n + 1, 2 * i + 1) == old - 1, "right dyadic slope")
    for j in range(1, 41):
        for order in (3, 4, 5):
            frequency = 1 << j
            coef = lacunary(j, order)
            need(frequency ** order * coef == F(1, 2), "Fourier nondecay")
            need(frequency ** (order - 1) * coef == F(1, 2 * frequency), "uniform lower derivative")
    for a in range(1, 8):
        for b in range(1, 8):
            p, t = local_weights(a, b)
            need(a * p + b * t == 0 and a * p * p + b * t * t == a * b * (a + b), "fiber variance")
    print("duality modes=%d; both orientations; 510 dyadic parents; 120 lacunary endpoints; 49 fibers" % count)


def mutations():
    # Each replacement changes a physical copy of an operative expression, not the expected result.
    return [
        ("a[1] + b[1]", "a[1] - b[1]"),
        ("a[1] * b[1], a[0]", "(-a[1]) * b[1], a[0]"),
        ("s * a[1])", "-s * a[1])"),
        ("out.pop(k, None)", "out[k] = Z"),
        ("put(out, i + j,", "put(out, i - j,"),
        ("cmul((0, k), c)", "cmul((0, -k), c)"),
        ("F(-1, k)", "F(1, k)"),
        ("k // d: c", "k // abs(d): c"),
        ("k % d == 0", "k % d != 0"),
        ("k * d: c", "k * abs(d): c"),
        ("out = add(out, a)", "out = sub(out, a)"),
        ("derivative(transfer(a, d)), -1", "derivative(transfer(a, d)), 1"),
        ("mul(u, u), d)))", "mul(u, v), d)))"),
        ("scale(a, F(1, 2))), b)", "scale(a, F(1, 3))), b)"),
        ("return sub(add(differential", "return add(add(differential"),
        ("primitive(sub(transfer(h, d), h))", "primitive(sub(h, transfer(h, d)))"),
        ("u = add(pull(m, d), e)", "u = add(pull(m, d), w)"),
        ("primitive(sub(transfer(k, d), k))", "primitive(sub(k, transfer(k, d)))"),
        ("d)), F(1, 2))\n    flux", "d)), F(1, 3))\n    flux"),
        ("flux = sub(add(second", "flux = add(add(second"),
        ("a.get(n * d, Z)", "a.get(n + d, Z)"),
        ("t = F(-(n * n), 2)", "t = F(n * n, 2)"),
        ("return (1 << level) * delta", "return (1 << (level + 1)) * delta"),
        ("return F(1, 2 * (1 << j) ** order)", "return F(1, 3 * (1 << j) ** order)"),
        ("return b, -a", "return a, -b"),
        ("return sub(add(B, mul(s, derivative(s))),", "return add(add(B, mul(s, derivative(s))),"),
        ("return K * K - K * b0", "return K * K + K * b0"),

    ]


def suite():
    here = Path(__file__)
    src = here.read_bytes()
    need(b"\r" not in src and src.startswith(b"from __future__ import annotations\n"), "ASCII LF header")
    code = src.decode("ascii")
    need(all(len(line) <= 115 for line in code.splitlines()), "width")
    tree = ast.parse(code)
    need(not any(isinstance(x, (ast.Assert, ast.Div)) for x in ast.walk(tree)), "forbidden syntax")
    need(not any(isinstance(x, ast.Constant) and isinstance(x.value, float) for x in ast.walk(tree)), "float")
    checks()
    head, tail = code.split("\ndef mutations():", 1)
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as td:
        for i, (before, after) in enumerate(mutations()):
            need(head.count(before) == 1, "ambiguous mutation %d" % i)
            mutant = head.replace(before, after) + "\ndef mutations():" + tail
            path = Path(os.path.join(td, "variant_%02d.py" % i))
            path.write_bytes(mutant.encode("ascii"))
            r = subprocess.run([sys.executable] + flags + [str(path), "core"], capture_output=True, timeout=30)
            need(r.returncode != 0 and b"RuntimeError:" in r.stderr, "surviving or invalid mutation %d" % i)
    print("physical source mutants killed: %d" % len(mutations()))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] == ["core"]:
        checks()
    else:
        suite()
