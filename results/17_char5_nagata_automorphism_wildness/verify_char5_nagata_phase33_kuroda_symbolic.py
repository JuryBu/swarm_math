import inspect
import itertools
import json
import sys


class CheckError(Exception):
    pass


def need(ok, tag):
    if not ok:
        raise CheckError(tag)


# Canonical dictionaries over F5: first two exponents are unbounded,
# and the third exponent is killed exactly at two.
def add(a, b):
    d = dict(a)
    for k, v in b.items():
        d[k] = (d.get(k, 0) + v) % 5
    return {k: v for k, v in d.items() if v}


def neg(a):
    return {k: -v % 5 for k, v in a.items()}


def mul(a, b):
    d = {}
    for (i, j, k), c in a.items():
        for (r, s, t), h in b.items():
            if k + t < 2:
                n = (i + r, j + s, k + t)
                d[n] = (d.get(n, 0) + c * h) % 5
    return {k: v for k, v in d.items() if v}


def const(n):
    return {(0, 0, 0): n % 5} if n % 5 else {}


def pw(a, n):
    b = const(1)
    while n:
        if n % 2:
            b = mul(b, a)
        a = mul(a, a)
        n //= 2
    return b


def bi(tab, a, b):
    total = {}
    for (i, j), c in tab:
        total = add(total, mul(const(c), mul(pw(a, i), pw(b, j))))
    return total


def nagata(v, sign):
    x, y, z = v
    d = add(mul(x, z), mul(y, y))
    return (add(add(x, mul(const(-2 * sign), mul(y, d))), neg(mul(z, mul(d, d)))),
            add(y, mul(const(sign), mul(z, d))), z)


def tail(k, c, p, v, reverse):
    a, b = (0, 1) if k == "x" else (1, 0)
    v = list(v)
    q = bi(p, v[b], v[2])
    if reverse:
        v[a] = mul(const(pow(c, -1, 5)), add(v[a], neg(q)))
    else:
        v[a] = add(mul(const(c), v[a]), q)
    return tuple(v)


def slope(p, s):
    return bi([((i, 0), c) for (i, j), c in p if j == 1], s, {})


def stationary(A, B, C, s, t, z):
    E = (1 - A) % 5
    return ((E - 2 * t * z) % 5, (-E + 2 * A * s * z - B * z * z) % 5,
            (-2 * E * (t - s) + z * (t * t - A * s * s) - C * z ** 3) % 5)


def elimination(A, B, C, z):
    Z = z * z
    return ((4 * A * C + B * B) * Z * Z + 2 * B * (A - 1) * Z + 3 * (A - 1) ** 3) % 5


def polar_cases():
    count, normalized = 0, 0
    for A, B, C, x, y in itertools.product(range(5), repeat=5):
        for z in range(1, 5):
            D = (x * z + y * y) % 5
            t = (y + z * D) % 5
            # Differentiate X in the original coordinates, separately from
            # the charted equations in stationary().
            gradient = ((1 - 2 * y * z - 2 * z * z * D) % 5,
                        (-2 * D - 4 * y * y - 4 * z * D * y) % 5,
                        (-2 * x * y - D * D - 2 * z * D * x) % 5)
            equations = stationary(A, B, C, y, t, z)
            need((gradient == (A, B, C)) == (equations == (0, 0, 0)), "critical chart")
            if equations[:2] == (0, 0):
                need((4 * A * z * equations[2] + elimination(A, B, C, z)) % 5 == 0, "elimination")
                normalized += 1
            count += 1
    return count, normalized


def cases():
    ts = [[((0, 0), 3)], [((0, 1), 1)], [((1, 1), 2), ((0, 5), 3)],
          [((0, 1), 4), ((3, 1), 2), ((5, 0), 3), ((1, 3), 1)],
          [((2, 0), 3), ((2, 1), 1), ((2, 1), 4)], [((5, 1), 3), ((1, 5), 2)]]
    X, Y, Z = ({(1, 0, 0): 1}, {(0, 1, 0): 1}, {(0, 0, 1): 1})
    v = (X, Y, Z)
    p = [((2, 0), 3), ((0, 1), 1)]
    need(add(X, X) == {(1, 0, 0): 2} and add(X, neg(X)) == {}, "add")
    need(neg(X) == {(1, 0, 0): 4} and neg(const(2)) == const(3), "neg")
    need(mul(X, Y) == {(1, 1, 0): 1} and mul(Y, Z) == {(0, 1, 1): 1} and mul(Z, Z) == {}, "mul")
    need(const(5) == {} and const(7) == {(0, 0, 0): 2}, "const")
    need(pw(X, 0) == {(0, 0, 0): 1} and pw(X, 5) == {(5, 0, 0): 1}, "pow")
    need(bi(p, X, Y) == {(2, 0, 0): 3, (0, 1, 0): 1}, "bi")
    n = nagata(v, 1)
    need(n[0] == {(1, 0, 0): 1, (0, 3, 0): 3, (1, 1, 1): 3, (0, 4, 1): 4}
         and n[1] == {(0, 1, 0): 1, (0, 2, 1): 1} and nagata(n, -1) == v, "nagata")
    need(tail("x", 2, p, v, False)[0] == {(1, 0, 0): 2, (0, 2, 0): 3, (0, 0, 1): 1}
         and tail("x", 2, p, tail("x", 2, p, v, False), True) == v, "tail")
    need(slope([((2, 1), 3), ((1, 5), 2)], X) == {(2, 0, 0): 3}, "slope")
    count = 0
    for axis, scale, terms in itertools.product(("x", "y", ""), range(1, 5), ts):
        b = tail(axis, scale, terms, n, True) if axis else n
        j = (b[0], b[1], {})
        if axis:
            j = tail(axis, scale, terms, j, False)
        d = nagata(j, -1)
        y2 = pw(Y, 2)
        dx = mul(const(-2), mul(X, Y))
        dy = y2
        if axis == "x":
            dx = add(dx, neg(slope(terms, Y)))
        if axis == "y":
            r = slope(terms, add(X, mul(const(-2), pw(Y, 3))))
            dx, dy = add(dx, neg(mul(y2, r))), add(dy, neg(r))
        need(d == (add(X, mul(Z, dx)), add(Y, mul(Z, dy)), {}), "formal fiber")
        count += 1
    # Every digit up to three in all three exponent positions; nontrivial
    # test directions, including formal polynomials rather than field points.
    chain = 0
    b, c = add(X, pw(Y, 2)), add(Y, pw(X, 2))
    for i, j, k in itertools.product(range(4), repeat=3):
        obs = mul(mul(pw(add(X, mul(b, Z)), i), pw(add(Y, mul(c, Z)), j)), pw(Z, k))
        di = mul(const(i), mul(pw(X, max(0, i - 1)), pw(Y, j)))
        dj = mul(const(j), mul(pw(X, i), pw(Y, max(0, j - 1))))
        want = add(mul(b, di), mul(c, dj)) if k == 0 else mul(pw(X, i), pw(Y, j)) if k == 1 else {}
        need({(i, j, 0): v for (i, j, k), v in obs.items() if k == 1} == want, "chain")
        chain += 1
    return (count, chain) + polar_cases()


CHANGES = {
    "add": [("+ v)", "- v)"), ("if v}", "if not v}")],
    "neg": [("-v % 5", "v % 5"), ("% 5", "% 3")],
    "mul": [("k + t < 2", "k + t < 1"), ("j + s", "i + s")],
    "const": [("if n % 5", "if n"), ("n % 5}", "n % 3}")],
    "pw": [("b = const(1)", "b = const(2)"), ("if n % 2:", "if not n % 2:")],
    "bi": [("pw(a, i)", "pw(a, j)"), ("pw(b, j)", "pw(b, i)")],
    "nagata": [("-2 * sign", "2 * sign"), ("mul(z, d))), z)", "mul(y, d))), z)")],
    "tail": [("pow(c, -1, 5)", "pow(c, 1, 5)"), ("v[b], v[2]", "v[a], v[2]")],
    "stationary": [("E - 2 * t", "E + 2 * t"), ("(t - s)", "(t + s)")],
    "elimination": [("4 * A * C + B * B", "4 * A * C - B * B"), ("3 * (A - 1)", "2 * (A - 1)")],
    "slope": [("j == 1", "j == 0"), ("((i, 0), c)", "((0, i), c)")],
}


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    need(sys.version_info[:2] >= (3, 9), "Python 3.9+")
    count, chain, polar, norm = cases()
    kills = 0
    for name, pairs in CHANGES.items():
        original = globals()[name]
        src = inspect.getsource(original)
        for old, new in pairs:
            need(src.count(old) == 1, "mutation site")
            try:
                exec(compile(src.replace(old, new), "<changed>", "exec"), globals())
                try:
                    cases()
                except CheckError:
                    kills += 1
                else:
                    raise CheckError("surviving control " + name)
            finally:
                globals()[name] = original
    print(json.dumps({"chain_monomials": chain, "formal_fibers": count,
                      "polar_points": polar, "normalized_points": norm, "functions": len(CHANGES), "mutants": kills}, sort_keys=True))


if __name__ == "__main__":
    main()
