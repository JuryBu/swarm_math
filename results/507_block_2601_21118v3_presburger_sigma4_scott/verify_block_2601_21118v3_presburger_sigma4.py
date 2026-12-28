"""Finite exact certificates for simple-pole dilation in a split Presburger group."""
import ast
import hashlib
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from itertools import product

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(test, note):
    if not test:
        raise ValueError(note)


def trim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return tuple(a)


def make(p, c):
    return trim(p), tuple(sorted((i, x) for i, x in c.items() if x != 0))


def ev(p, x):
    y = 0
    for a in reversed(p):
        y = y * x + a
    return y


def linear(p, n):
    v = [0] * (len(p) + 1)
    for k, a in enumerate(p):
        v[k] += n * a
        v[k + 1] += a
    return trim(v)


def value(a, x):
    p, c = a
    return ev(p, x) + sum(F(v, x + i) for i, v in c)


def add(a, b):
    p, c = a
    q, d = b
    u = [0] * max(len(p), len(q))
    for h in (p, q):
        for k, v in enumerate(h):
            u[k] += v
    m = dict(c)
    for i, v in d:
        m[i] = m.get(i, 0) + v
    return make(u, m)


def mul(a, n):
    p, c = a
    q = list(linear(p, n)) or [0]
    q[0] += sum(v for _, v in c)
    return make(q, {i: (n - i) * v for i, v in c})


def div_linear(a, n):
    p, c = a
    if dict(c).get(n, 0):
        return None
    q = [0] * max(0, len(p) - 1)
    carry = 0
    for k in range(len(p) - 1, 0, -1):
        carry = p[k] - n * carry
        q[k - 1] = carry
    r = (p[0] if p else 0) - n * carry
    d = {i: F(v, n - i) for i, v in c}
    d[n] = r - sum(d.values())
    return make(q, d)


def fresh(xs):
    forbidden = {i for (_, c), _ in xs for i, _ in c}
    n = 1
    while n in forbidden:
        n += 1
    return n


def emb(x, n):
    u, z = x
    return mul(u, n), z


def lift(x, n):
    u, z = x
    v = div_linear(u, n)
    return None if v is None else (v, z)


def residue(x, m):
    return x[1] % m


def numerator(a):
    p, c = a
    q = p
    for i, _ in c:
        q = linear(q, i)
    out = list(q) + [0] * max(0, len(c) - len(q))
    for i, v in c:
        term = (v,)
        for j, _ in c:
            if j != i:
                term = linear(term, j)
        for k, coeff in enumerate(term):
            out[k] += coeff
    return trim(out)


def esign(a):
    p = numerator(a)
    if not p:
        return 0
    bottom = F(1)
    fac = 1
    for k in range(1, 301):
        fac *= k
        bottom += F(1, fac)
        top = bottom + F(1, k * fac)
        low = sum(t * (bottom if t >= 0 else top) ** j for j, t in enumerate(p))
        high = sum(t * (top if t >= 0 else bottom) ** j for j, t in enumerate(p))
        if low > 0:
            return 1
        if high < 0:
            return -1
    raise ValueError("unresolved interval")


def sign_pair(x):
    a, z = x
    return esign(a) or ((z > 0) - (z < 0))


def suite():
    base = [make(p, poles) for p in [(), (1,), (0, 1), (2, -3, 1), (-2718, 1000), (2719, -1000)]
            for poles in [{}, {1: 1}, {2: -2}, {1: -1, 3: 2}]]
    one = make((1,), {})
    zero = make((), {})
    check(trim([0, 1, 0]) == (0, 1), "trim")
    check(make([], {5: 0}) == ((), ()), "cancel")
    check(ev((1, 2, 3), 2) == 17 and linear((2, 3), 4) == (8, 14, 3), "poly")
    check(value(make((1, 2), {3: 4}), 1) == 4, "eval")
    check(esign(make((-2718282, 1000000), {})) == -1, "tight upper cut")
    check(esign(make((-2718281, 1000000), {})) == 1, "tight lower cut")
    check(esign(make((), {1: 1, 2: -1})) == 1, "pole difference")
    check(esign(make((), {1: -1, 2: 1})) == -1, "negative pole difference")
    for n in range(1, 6):
        pole = make((), {n: 1})
        check(div_linear(one, n) == pole and div_linear(pole, n) is None, "orbit breaker")
        check(mul(pole, n) == one and mul(zero, n) == zero, "image")
    checked = 0
    for a, n in product(base, range(1, 6)):
        u = mul(a, n)
        check(div_linear(u, n) == a, "injective inverse")
        d = div_linear(a, n)
        check((d is None) == (n in dict(a[1])), "hyperplane")
        if d is not None:
            check(mul(d, n) == a, "right inverse")
        for x in (F(1, 3), F(4, 5), F(7, 2)):
            check(value(u, x) == (x + n) * value(a, x), "evaluation")
            den = 1
            for i, _ in a[1]:
                den *= x + i
            check(ev(numerator(a), x) == den * value(a, x), "common denominator")
        for z in (-9, 0, 7):
            b = (a, z)
            check(lift(emb(b, n), n) == b and emb(b, n)[1] == z, "integer fiber")
            check(sign_pair(emb(b, n)) == sign_pair(b), "order")
            for m in (2, 3, 5, 12):
                check(residue(emb(b, n), m) == z % m, "congruence")
        checked += 1
    pairs = 0
    for a, b in product(base, repeat=2):
        xs = ((a, 5), (b, -4), (one, 0))
        i = fresh(xs)
        occupied = set(dict(a[1])) | set(dict(b[1]))
        check(i == min(set(range(1, 8)) - occupied), "freshness")
        pre = [lift(v, i) for v in xs]
        check(all(w is not None and emb(w, i) == v for w, v in zip(pre, xs)), "finite witnesses")
        c = add(a, b)
        check(value(c, 4) == value(a, 4) + value(b, 4), "addition")
        check(mul(c, i) == add(mul(a, i), mul(b, i)), "linearity")
        pairs += 1
    for k in range(-4, 5):
        check(sign_pair((zero, k)) == (k > 0) - (k < 0), "kernel order")
    return checked, pairs


# Entries below alter one expression on one line of the executed core.
MUT = [
    ("a[-1] == 0", "a[-1] != 0"), ("if x != 0", "if x == 0"),
    ("y * x + a", "y * x - a"), ("v[k] += n * a", "v[k] -= n * a"),
    ("v[k + 1] += a", "v[k + 1] -= a"), ("F(v, x + i)", "F(v, x + i + 1)"),
    ("u[k] += v", "u[k] -= v"), ("m.get(i, 0) + v", "m.get(i, 0) - v"),
    ("q[0] += sum", "q[0] -= sum"), ("(n - i) * v", "(n + i) * v"),
    ("if dict(c).get(n, 0):", "if not dict(c).get(n, 0):"),
    ("p[k] - n * carry", "p[k] + n * carry"), ("q[k - 1] = carry", "q[k - 1] = -carry"),
    ("if p else 0) - n", "if p else 0) + n"), ("F(v, n - i)", "F(v, i - n)"),
    ("r - sum(d.values())", "r + sum(d.values())"), ("n = 1\n    while", "n = 2\n    while"),
    ("return mul(u, n), z", "return mul(u, n), z + 1"),
    ("else (v, z)", "else (v, -z)"), ("return x[1] % m", "return (x[1] + 1) % m"),
    ("q = linear(q, i)", "q = linear(q, i + 1)"), ("if j != i:", "if j == i:"),
    ("out[k] += coeff", "out[k] -= coeff"), ("bottom += F(1, fac)", "bottom -= F(1, fac)"),
    ("if low > 0:", "if low < 0:"), ("if high < 0:", "if high > 0:"),
    ("((z > 0) - (z < 0))", "((z < 0) - (z > 0))"),
]


def main():
    checked, pairs = suite()
    if len(sys.argv) > 1:
        return
    with open(__file__, encoding="ascii", newline="") as f:
        src = f.read()
    cp, rest = src.split("# Entries below", 1)
    check("\r" not in src and src.endswith("\n") and max(map(len, src.splitlines())) <= 115, "format")
    check(all(not isinstance(a, (ast.Div, ast.Assert)) for a in ast.walk(ast.parse(src))), "syntax")
    with tempfile.TemporaryDirectory() as td:
        file = os.path.join(td, "changed.py")
        for old, new in MUT:
            check(cp.count(old) == 1 and old.count("\n") == new.count("\n"), old)
            fixed = cp.replace(old, new, 1)
            check(sum(a != b for a, b in zip(cp.splitlines(), fixed.splitlines())) == 1, "physical")
            with open(file, "w", encoding="ascii", newline="\n") as f:
                f.write(fixed + "# Entries below" + rest)
            for flags in ([], ["-O"]):
                res = subprocess.run([sys.executable, "-B", "-S"] + flags + [file, "case"], capture_output=True)
                check(res.returncode != 0 and b"ValueError" in res.stderr, "missed: " + old)
    print("simple-pole dilation: %d bank/factor pairs; %d joint witness pairs" % (checked, pairs))
    print("bounded rational cuts, lexicographic signs, residues, hyperplanes and inverse lifts checked")
    print("physical mutants rejected in both modes:", len(MUT))


if __name__ == "__main__":
    main()
