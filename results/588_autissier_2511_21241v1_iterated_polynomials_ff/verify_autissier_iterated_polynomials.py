"""Exact finite-field checks for counts of compositional powers."""
import ast
import collections
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(value):
    if not value:
        raise ArithmeticError("certificate mismatch")


def add(a, b, q):
    if q == 4:
        return a ^ b
    return (a + b) % q


def mul(a, b, q):
    if q != 4:
        return (a * b) % q
    z = (a if b & 1 else 0) ^ ((a << 1) if b & 2 else 0)
    return z ^ (7 if z & 4 else 0)


def neg(a, q):
    return a if q == 4 else (-a) % q


def trim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return tuple(a)


def plus(a, b, q):
    z = list(a) + [0] * max(0, len(b) - len(a))
    for i, c in enumerate(b):
        z[i] = add(z[i], c, q)
    return trim(z)


def prod(a, b, q):
    if not a or not b:
        return ()
    z = [0] * (len(a) + len(b) - 1)
    for i, c in enumerate(a):
        if c:
            for j, e in enumerate(b):
                if e:
                    z[i + j] = add(z[i + j], mul(c, e, q), q)
    return trim(z)


def scale(a, c, q):
    return trim(mul(x, c, q) for x in a)


def compose(a, b, q):
    z = ()
    for c in reversed(a):
        z = plus(prod(z, b, q), (c,), q)
    return z


def iterate(a, r, q):
    z = (0, 1)
    for _ in range(r):
        z = compose(a, z, q)
    return z


def remove(a, b, q):
    """Exact right division: return A with a=A(b), or None."""
    n = len(b) - 1
    z = []
    while len(a) > 1:
        j, e = divmod(len(a) - 1, n)
        if e:
            return None
        term = (0,) * j + (1,)
        t = compose(term, b, q)
        c = next(h for h in range(1, q) if mul(h, t[-1], q) == a[-1])
        if len(z) <= j:
            z += [0] * (j + 1 - len(z))
        z[j] = c
        old = len(a)
        a = plus(a, scale(t, neg(c, q), q), q)
        check(len(a) < old)
    return plus(trim(z), a, q)


def remainder(a, b, q):
    while len(a) >= len(b):
        gap = len(a) - len(b)
        c = neg(a[-1], q)
        a = plus(a, (0,) * gap + scale(b, c, q), q)
        check(len(a) < len(b) + gap)
    return a


def root_list(image, r, n, q):
    """Enumerate all monic origin-zero degree-n divisors, then strip affine twists."""
    shift = plus(image, (neg(image[0], q),), q)
    roots = set()
    for mid in itertools.product(range(q), repeat=n - 1):
        b = (0,) + mid + (1,)
        if remainder(shift, b, q):
            continue
        for c in range(1, q):
            for e in range(q):
                h = plus(scale(b, c, q), (e,), q)
                f = image
                for _ in range(r):
                    f = remove(f, h, q)
                    if f is None:
                        break
                if f == (0, 1):
                    roots.add(h)
    return roots


def tame(h, n, r, q):
    p = 2 if q == 4 else q
    v = next(a for a in range(q) if mul(mul(n % p, h[-1], q), a, q) == neg(h[-2], q))
    g = plus(compose(h, (v, 1), q), (neg(v, q),), q)
    s = sum(n ** i for i in range(r))
    m = math.gcd(q - 1, s)
    for i, c in enumerate(g):
        if c:
            m = math.gcd(m, n - i)
    return m


def aggregate(n, r, q):
    m = math.gcd(q - 1, sum(n ** i for i in range(r)))
    counts = {}
    for s in reversed(range(1, m + 1)):
        if m % s:
            continue
        a = (q - 1) * q ** n if s == 1 else q * (q - 1) * q ** (n // s)
        counts[s] = a - sum(v for k, v in counts.items() if not k % s)
    return sum(v // k for k, v in counts.items())


def polys(q, n):
    for t in itertools.product(range(q), repeat=n + 1):
        yield trim(t)


def affine_images(q, r):
    d = collections.Counter()
    for a in range(1, q):
        u, v = 1, 0
        for _ in range(r):
            u, v = mul(u, a, q), add(mul(a, v, q), 1, q)
        for b in range(q):
            d[(mul(b, v, q), u)] += 1
    return d


def field_test(q):
    values = range(q)
    for a, b, c in itertools.product(values, repeat=3):
        check(add(a, 0, q) == a and mul(a, 1, q) == a)
        check(add(a, neg(a, q), q) == 0)
        check(mul(a, b, q) == mul(b, a, q))
        check(mul(a, add(b, c, q), q) == add(mul(a, b, q), mul(a, c, q), q))
        check(bool(mul(a, b, q)) == bool(a and b))
    check(trim([0, 0]) == () and trim([1, 0]) == (1,))
    check(plus((1,), (0, 1), q) == (1, 1))
    check(prod((0, 1), (1, 1), q) == (0, 1, 1))
    check(scale((0, 1), 1, q) == (0, 1))
    check(compose((0, 0, 1), (0, 0, 1), q) == (0, 0, 0, 0, 1))
    check(iterate((0, 0, 1), 3, q) == (0,) * 8 + (1,))
    check(remove((0, 1), (0, 0, 1), q) is None)
    check(remove((0, 0, 1), (0, 0, 1), q) == (0, 1))
    check(remove((1, 0, 1), (0, 0, 1), q) == (1, 1))
    check(remainder((1, 1, 1), (0, 0, 1), q) == (1, 1))


def runrow(q, n, r, deep):
    p = 2 if q == 4 else q
    fib = collections.defaultdict(list)
    for h in polys(q, n):
        a = iterate(h, r, q)
        if len(h) >= 2:
            check(len(a) == (len(h) - 1) ** r + 1)
        fib[a].append(h)
    check(sum(map(len, fib.values())) == q ** (n + 1))
    aff = affine_images(q, r)
    check(aff == {a: len(hs) for a, hs in fib.items() if len(a) == 2})
    for a, hs in fib.items():
        h = hs[0]
        k = len(h) - 1
        if k < 1:
            check(hs == [a])
        if k > 1 and k % p:
            for h in hs:
                check(tame(h, k, r, q) == len(hs))
        if deep and k == 2 and r == 2:
            check(root_list(a, r, k, q) == set(hs))
    for k in range(2, n + 1):
        if k % p:
            check(sum(len(a) == k ** r + 1 for a in fib) == aggregate(k, r, q))
    hist = sorted(collections.Counter(map(len, fib.values())).items())
    pairs = sum(k * (k - 1) * v // 2 for k, v in hist)
    check(sum(v for k, v in hist) == len(fib))
    check(pairs == sum(len(h) * (len(h) - 1) // 2 for h in fib.values()))
    return (len(fib), pairs, hist)


def special():
    q = 4
    f, g = (0, 1, 1), (0, 1, 2)
    check(iterate(f, 2, q) == iterate(g, 2, q) == (0, 1, 0, 0, 1))
    check(root_list((0, 1, 0, 0, 1), 2, 2, 4) == {(0, 1, 1), (0, 1, 2), (0, 1, 3)})
    check(tame((0, 0, 0, 1), 3, 2, 5) == 4)
    check(tame((0, 1, 0, 1), 3, 2, 5) == 2)
    check(tame((1, 1, 0, 1), 3, 2, 5) == 1)
    check(aggregate(3, 2, 5) == 445)
    check(affine_images(3, 2) == {(0, 1): 4, (1, 1): 1, (2, 1): 1})


def chaincheck(q, n, r):
    p = 2 if q == 4 else q
    power = 1
    while n % (p * power) == 0:
        power *= p
    check(n > power ** (r - 1))
    hs = [h for h in polys(q, n) if len(h) == n + 1]
    decomp = set()
    for v in range(2, n):
        if n % v:
            continue
        inners = [(0,) + t + (1,) for t in itertools.product(range(q), repeat=v - 1)]
        for f in polys(q, n // v):
            if len(f) == n // v + 1:
                decomp.update(compose(f, h, q) for h in inners)
    fibers = collections.defaultdict(set)
    vals = {h: iterate(h, r, q) for h in hs}
    for h in hs:
        fibers[vals[h]].add(h)
    aff = [(v, u) for v in range(q) for u in range(1, q)]
    for h in hs:
        if h in decomp:
            continue
        post = {compose(a, h, q): a for a in aff}
        result = set()
        for g, curr in post.items():
            for _ in range(1, r):
                curr = post.get(compose(g, curr, q))
                if curr is None:
                    break
            if curr == (0, 1):
                result.add(g)
        check(result == fibers[vals[h]])


def geometric_example():
    # u^3 = u+1 in the field of eight elements.
    def times(a, b):
        z = 0
        while b:
            if b & 1:
                z ^= a
            a <<= 1
            if a & 8:
                a ^= 11
            b >>= 1
        return z

    def val(poly, t):
        v = 0
        for c in reversed(poly):
            v = times(v, t) ^ c
        return v

    h = (0, 1, 0, 1, 0, 0, 0, 1, 1)
    derivative = trim((j & 1) * h[j] for j in range(1, len(h)))
    second = trim((math.comb(j, 2) & 1) * h[j] for j in range(2, len(h)))
    check(derivative == prod((1, 1, 0, 1), (1, 1, 0, 1), 2))
    crit = [t for t in range(8) if not val(derivative, t)]
    check(len(crit) == 3 and len({val(h, t) for t in crit}) == 3)
    check(all(val(second, t) for t in crit))
    check(compose(h, (1, 1), 2) != plus(h, (1,), 2))
    for u, v in [(2, 4), (4, 2)]:
        check(all(compose(a, b, 2) != h for a in polys(2, u) for b in polys(2, v)))
    check(sum(iterate(a, 2, 2) == iterate(h, 2, 2) for a in polys(2, 8)) == 1)


def translation_check(q, n):
    p = 2 if q == 4 else q
    z = (0, neg(1, q)) + (0,) * (p - 2) + (1,)
    fam = {plus((0, 1), compose(a, z, q), q) for a in polys(q, n // p)}
    check(len(fam) == q ** (n // p + 1))
    for h in fam:
        check(compose(h, (1, 1), q) == plus(h, (1,), q))
    roots = {iterate(h, p, q) for h in fam}
    check(len(roots) * p <= len(fam))


def exercises(quick):
    for q in (2, 3, 4, 5):
        field_test(q)
    special()
    if quick:
        return
    geometric_example()
    for q, n, r in ((2, 6, 2), (2, 6, 3), (3, 6, 2)):
        chaincheck(q, n, r)
    for q in (2, 3, 4):
        translation_check(q, 3)
    for q in (2, 3, 4, 5):
        for r in (2, 3, 4):
            for n in ((1, 2, 3, 4) if q == 2 else (1, 2, 3)):
                row = runrow(q, n, r, True)
                print("q=%d r=%d d=%d image=%d pairs=%d histogram=%s" % ((q, r, n) + row))
    for n in range(1, 9):
        row = runrow(2, n, 2, False)
        check(row[0] == 2 ** (n + 1) - 2 ** (n // 2))
    print("Binary square counts through d=8 agree with the proposed expression (finite check only).")


def changes():
    # Fragments must identify precisely one mathematical line in the implementation.
    return [
        ("return a ^ b", "return a | b"),
        ("return (a + b) % q", "return (a * b) % q"),
        ("return (a * b) % q", "return (a + b) % q"),
        ("if b & 1 else 0", "if b & 2 else 0"),
        ("return z ^ (7 if z & 4 else 0)", "return z ^ (5 if z & 4 else 0)"),
        ("else (-a) % q", "else a % q"),
        ("while a and a[-1] == 0:", "while len(a) > 1 and a[-1] == 0:"),
        ("len(b) - len(a))", "len(b) - len(a) - 1)"),
        ("z[i] = add(z[i], c, q)", "z[i] = mul(z[i], c, q)"),
        ("if not a or not b:", "if a or not b:"),
        ("z[i + j] = add", "z[j] = add"),
        ("trim(mul(x, c, q) for x in a)", "trim(add(x, c, q) for x in a)"),
        ("for c in reversed(a):", "for c in a:"),
        ("z = compose(a, z, q)", "z = compose(a, (0, 1), q)"),
        ("j, e = divmod(len(a) - 1, n)", "j, e = divmod(len(a), n)"),
        ("if e:\n            return None", "if not e:\n            return None"),
        ("z[j] = c", "z[j] = 0"),
        ("return plus(trim(z), a, q)", "return trim(z)"),
        ("while len(a) >= len(b):", "while len(a) > len(b):"),
        ("shift = plus(image, (neg(image[0], q),), q)", "shift = plus(image, (1,), q)"),
        ("if remainder(shift, b, q):", "if not remainder(shift, b, q):"),
        ("for c in range(1, q):", "for c in range(1, q - 1):"),
        ("h = plus(scale(b, c, q), (e,), q)", "h = plus(scale(b, c, q), (1,), q)"),
        ("if f == (0, 1):", "if f == (1, 1):"),
        ("s = sum(n ** i for i in range(r))", "s = sum(n ** i for i in range(r - 1))"),
        ("m = math.gcd(m, n - i)", "m = math.gcd(m, n - i + 1)"),
        ("q ** (n // s)", "q ** (n // s + 1)"),
        ("if not k % s)", "if k % s)"),
        ("v // k for k, v", "v * k for k, v"),
        ("add(mul(a, v, q), 1, q)", "add(mul(a, v, q), 0, q)"),
    ]


def mutate():
    path = pathlib.Path(__file__)
    main, tail = path.read_text(encoding="ascii").split("\ndef changes():", 1)
    with tempfile.TemporaryDirectory() as td:
        for i, (a, b) in enumerate(changes(), 1):
            check(main.count(a) == 1 and a != b)
            new = main.replace(a, b, 1) + "\ndef changes():" + tail
            count = sum(x != y for x, y in zip(new.splitlines(), (main + "\ndef changes():" + tail).splitlines()))
            check(count == 1 and len(new.splitlines()) == len((main + "\ndef changes():" + tail).splitlines()))
            f = pathlib.Path(td, "m%02d.py" % i)
            f.write_bytes(new.encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if not __debug__ else [])
            proc = subprocess.run(args + [str(f), "--child"], capture_output=True, timeout=20, check=False)
            if (proc.returncode, proc.stdout, proc.stderr) != (13, b"", b""):
                raise ValueError("survived or unexpected failure: %d %r" % (i, proc.returncode))
    n = len(changes())
    print("physical single-line mathematical mutants: %d/%d rejected with code 13" % (n, n))


def lint():
    b = pathlib.Path(__file__).read_bytes()
    check(b.endswith(b"\n") and b"\r" not in b and b.isascii())
    check(max(map(len, b.splitlines())) <= 115)
    for node in ast.walk(ast.parse(b)):
        check(not isinstance(node, (ast.Div, ast.Assert)))
        check(not isinstance(node, ast.Constant) or not isinstance(node.value, float))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--child"]:
            exercises(True)
        elif sys.argv[1:] == ["--mutate"]:
            lint()
            exercises(True)
            mutate()
        elif not sys.argv[1:]:
            lint()
            exercises(False)
        else:
            raise ValueError("unknown arguments")
    except (ArithmeticError, IndexError, StopIteration):
        sys.exit(13)
