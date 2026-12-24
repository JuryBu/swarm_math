"""Integer-only polynomial and path cross-checks; invoke with Python 3.9 or later."""
import sys


class CheckError(Exception):
    pass


def require(ok, tag):
    if not ok:
        raise CheckError(tag)


O = (0, 0, 0)
X, Y, Z = ({tuple(int(i == j) for j in range(3)): 1} for i in range(3))


def clean(p):
    return {u: a % 5 for u, a in p.items() if a % 5}


def add(p, q):
    out = p.copy()
    for u, c in q.items():
        out[u] = out.get(u, 0) + c
    return clean(out)


def scale(c, p):
    return clean({u: c * a for u, a in p.items()})


def mul(p, q):
    out = {}
    for u, a in p.items():
        for v, b in q.items():
            k = tuple(i + j for i, j in zip(u, v))
            out[k] = out.get(k, 0) + a * b
    return clean(out)


def power(p, n):
    b = {O: 1}
    for _ in range(n):
        b = mul(b, p)
    return b


def subst(p, frame):
    out = {}
    for u, a in p.items():
        term = {O: a}
        for v, n in zip(frame, u):
            term = mul(term, power(v, n))
        out = add(out, term)
    return out


def weight(u, w):
    return sum(i * j for i, j in zip(u, w))


def deg(p, w):
    return max((weight(u, w) for u in p), default=0)


def face(p, w):
    d = deg(p, w)
    return {u: a for u, a in p.items() if weight(u, w) == d}


def letter(F, axis, c, p):
    f = list(F)
    f[axis] = add(scale(c, F[axis]), subst(p, F))
    return tuple(f)


def invert(letter_data):
    i, s, p = letter_data
    inv = pow(s, 3, 5)
    return i, inv, scale(-inv, p)


def pull(p, b):
    inv = letter((X, Y, Z), *invert(b))
    return subst(p, inv)


def merged(a, c, current):
    return (0, (a[1] * c[1]) % 5, add(scale(c[1], current), c[2]))


def plateau(h):
    m = max(h)
    last = len(h) - 1 - h[::-1].index(m)
    first = last
    while first > 0 and h[first - 1] == m:
        first -= 1
    return m, first, last


def run_checks():
    require(add(X, scale(4, X)) == {}, "add")
    require(mul(add(X, Y), add(X, scale(4, Y))) == {(2, 0, 0): 1, (0, 2, 0): 4}, "convolution")
    require(power(Y, 0) == {O: 1} and power(Y, 3) == {(0, 3, 0): 1}, "power")
    require(subst(add(Y, scale(2, Z)), (X, Z, Y)) == add(Z, scale(2, Y)), "substitution")
    require(deg({}, (1, 2, 3)) == 0 and deg(add(X, power(Z, 2)), (1, 2, 3)) == 6, "wdeg")
    require(face(add(X, power(Z, 2)), (1, 2, 3)) == power(Z, 2), "lead")
    delta = add(mul(X, Z), power(Y, 2))
    N = (add(add(X, scale(-2, mul(Y, delta))), scale(-1, mul(Z, power(delta, 2)))), add(Y, mul(Z, delta)), Z)
    require(tuple(deg(p, (1, 1, 1)) for p in N) == (5, 3, 1), "profile")
    require(subst(delta, N) == delta, "invariant")
    for w in ((1, 1, 1), (4, 1, 2), (1, 4, 2), (1, 3, 5)):
        B = face(delta, w)
        require(face(N[0], w) == scale(-1, mul(Z, power(B, 2))) and face(N[1], w) == mul(Z, B), "negative-square")
    require(plateau([3, 11, 11, 5, 11, 11, 11, 9]) == (11, 4, 6), "last-component")
    require(plateau([3, 11, 10, 9]) == (11, 1, 1), "isolated-peak")
    require(plateau([3, 4, 5, 5, 2]) == (5, 2, 3), "left-boundary")
    counts = 0
    for size in (0, 1, 2, 5, 13, 41):
        for first_scale in (1, 3):
            p = add(power(Y, 3), scale(2, power(Z, 2)))
            a = (0, first_scale, p)
            seed = (X, Y, Z)
            orig = letter(seed, *a)
            shifted = seed
            middle = [(1, 2, power(Z, 2) if (j == 0 and size <= 5) else Z) if j % 2 == 0 else (2, 3, Y) for j in range(size)]
            for b in [None] + middle:
                if b is not None:
                    require(letter(letter(shifted, *b), *invert(b)) == shifted, "inverse")
                    orig, shifted, p = letter(orig, *b), letter(shifted, *b), pull(p, b)
                require(orig == letter(shifted, 0, first_scale, p), "transport")
                require(orig[1:] == shifted[1:], "side-rows")
                for w in ((1, 1, 1), (2, 3, 4)):
                    old = sum(deg(v, w) for v in orig)
                    new = sum(deg(v, w) for v in shifted)
                    lo = deg(seed[0], w)
                    hi = deg(letter(seed, *a)[0], w)
                    require(old + lo == new + hi and hi > lo, "prefix-saving")
                counts += 1
            c = (0, 4, add(power(Y, 2), Z))
            require(letter(orig, *c) == letter(shifted, *merged(a, c, p)), "merge")
    require(counts == 136, "prefix-count")
    return counts


SITES = (
    ("if a % 5}", "if a % 5 == 0}"),
    ("out.get(u, 0) + c", "out.get(u, 0) - c"),
    ("i + j for i, j", "i + 2 * j for i, j"),
    ("range(n):", "range(n + 1):"),
    ("zip(frame, u)", "zip(frame[::-1], u)"),
    ("i * j for i, j", "i + j for i, j"),
    ("default=0", "default=1"),
    ("if weight(u, w) == d", "if weight(u, w) < d"),
    ("pow(s, 3, 5)", "pow(s, 2, 5)"),
    ("scale(-inv, p)", "scale(inv, p)"),
    ("return subst(p, inv)", "return subst(p, (X, Y, Z))"),
    ("add(scale(c[1], current), c[2])", "add(current, c[2])"),
    ("- 1 - h[::-1].index(m)", "- 1 - h.index(m)"),
    ("h[first - 1] == m", "h[first - 1] > m"),
    ("scale(-2, mul(Y, delta))", "scale(2, mul(Y, delta))"),
    ("scale(-1, mul(Z, power(delta, 2)))", "scale(1, mul(Z, power(delta, 2)))"),
)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if sys.version_info[:2] < (3, 9):
        raise RuntimeError("Python 3.9+ required")
    with open(__file__, encoding="utf-8") as src:
        program = src.read().split("\nSITES =", 1)[0]
    n = run_checks()
    for i, (old, new) in enumerate(SITES):
        require(program.count(old) == 1, "unique mutation site " + str(i))
        space = {}
        exec(compile(program.replace(old, new), "<mutant>", "exec"), space)
        try:
            space["run_checks"]()
        except space["CheckError"]:
            continue
        raise CheckError("surviving mutation " + str(i))
    print("PROFILE=5,3,1 WEIGHTS=4 CORRIDORS=12 PREFIXES={} CHECKERROR={}".format(n, len(SITES)))


if __name__ == "__main__":
    main()
