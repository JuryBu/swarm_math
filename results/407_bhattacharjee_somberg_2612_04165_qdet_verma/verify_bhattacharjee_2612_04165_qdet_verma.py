"""Exact quantum-matrix and parabolic-module checks, with optional physical mutation testing."""
import functools
import itertools
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
cache = functools.lru_cache(None)
one = {((), 0): 1}


def check(test, name):
    if not test:
        raise ArithmeticError(name)


def put(p, key, value):
    value += p.get(key, 0)
    if value:
        p[key] = value
    elif key in p:
        del p[key]


def add(p, b, h=0, c=1):
    result = p.copy()
    for (w, e), a in b.items():
        put(result, (w, e + h), c * a)
    return result


def mix(p, f):
    result = {}
    for (w, e), a in p.items():
        for (v, h), b in f(w).items():
            put(result, (v, h + e), a * b)
    return result


def letter(i, j):
    return {(((i, j),), 0): 1}


@cache
def straight(w):
    for h, (b, a) in enumerate(zip(w, w[1:])):
        if b <= a:
            continue
        prefix, suffix = w[:h], w[h + 2:]
        base = straight(prefix + (a, b) + suffix)
        if a[0] == b[0] or a[1] == b[1]:
            return add({}, base, 1)
        if a[1] < b[1]:
            cross = straight(prefix + ((a[0], b[1]), (b[0], a[1])) + suffix)
            return add(add(base, cross, 1), cross, -1, -1)
        return base
    return {(w, 0): 1}


def prod(p, b):
    return mix(p, lambda w: mix(b, lambda v: straight(w + v)))


def inv(r):
    return sum(x > y for i, x in enumerate(r) for y in r[i + 1:])


def sign(i):
    return 1 if i % 2 == 0 else -1


def det(n):
    out = {}
    for s in itertools.permutations(range(n)):
        w = tuple(enumerate(s))
        out = add(out, straight(w), -inv(s), sign(inv(s)))
    return out


def doubles(n):
    lit, cor, scalar, different = {}, {}, {}, 0
    for r in itertools.permutations(range(n)):
        scalar = add(scalar, det(n), -2 * inv(r))
        for s in itertools.permutations(range(n)):
            cols = tuple(s[i] for i in r)
            a = inv(s) * sign(inv(r))
            b = inv(cols) - inv(r)
            different += a != b
            w = tuple((i, n - 1 - j) for i, j in zip(r, cols))
            lit = add(lit, straight(w), a, sign(a))
            cor = add(cor, straight(w), b, sign(b))
    top = n * (n - 1) // 2
    check(cor == add({}, scalar, top, sign(top)), "double alternation")
    check(different == {2: 0, 3: 16}[n], "mismatch count")
    return lit, cor


def axis(n, j):
    return (0, j - n - 1) if j > n else (1, n - j - 1)


def wt(n, j, x):
    if j == n:
        return -int(x[0] == 0) - int(x[1] == 0)
    dim, h = axis(n, j)
    return int(x[dim] == h) - int(x[dim] == h + 1)


def qnum(t, w):
    return {(w, h): (1 if t >= 0 else -1) for h in range(1 - abs(t), abs(t), 2)}


@cache
def levi(n, j, raising, w):
    dim, h = axis(n, j)
    out = {}
    for i, x in enumerate(w):
        if x[dim] != h + int(raising):
            continue
        y = list(x)
        y[dim] += -1 if raising else 1
        shift = sum(wt(n, j, z) for z in w[i + 1:]) if raising else -sum(wt(n, j, z) for z in w[:i])
        out = add(out, straight(w[:i] + (tuple(y),) + w[i + 1:]), shift)
    return out


def predecessor(n, a, b):
    if a:
        return n + a, a - 1, b
    return n - b, a, b - 1


@cache
def box(n, t, a, b, w):
    if a == b == 0:
        return qnum(t + sum(wt(n, n, x) for x in w), w)
    j, aa, bb = predecessor(n, a, b)
    left = mix(box(n, t, aa, bb, w), lambda u: levi(n, j, False, u))
    right = mix(levi(n, j, False, w), lambda u: box(n, t, aa, bb, u))
    return add(left, right, -1, -1)


@cache
def middle(n, t, w):
    if not w:
        return {}
    a, b = w[0]
    return add(prod(letter(a, b), middle(n, t, w[1:])), box(n, t, a, b, w[1:]))


def op(n, t, j, name, p):
    if name == 'K':
        return mix(p, lambda w: {(w, (t if j == n else 0) + sum(wt(n, j, x) for x in w)): 1})
    if j != n:
        return mix(p, lambda w: levi(n, j, name == 'E', w))
    if name == 'F':
        return prod(letter(0, 0), p)
    return mix(p, lambda w: middle(n, t, w))


def rad(n, t, a, b, p):
    if a == b == 0:
        return op(n, t, n, 'E', p)
    j, aa, bb = predecessor(n, a, b)
    left = op(n, t, j, 'E', rad(n, t, aa, bb, p))
    right = rad(n, t, aa, bb, op(n, t, j, 'E', p))
    return add(left, right, -1, -1)


def classical(p):
    out = {}
    for (w, e), a in p.items():
        put(out, w, a)
    return out


def klass(a, b, t, w):
    out = {}
    for i, (r, c) in enumerate(w):
        if (r, c) == (a, b):
            put(out, w[:i] + w[i + 1:], -t)
        if r != a:
            continue
        for j, (s, d) in enumerate(w):
            if j == i or d != b:
                continue
            v = [x for h, x in enumerate(w) if h not in (i, j)] + [(s, c)]
            put(out, tuple(sorted(v)), 1)
    return out


def algebra(n):
    t = 2
    samples = [one, letter(0, 0), letter(n - 1, n - 1)]
    samples += [prod(letter(0, n - 1), letter(n - 1, 0)), prod(letter(0, 0), letter(0, 0))]
    for p in samples:
        for i in range(1, 2 * n):
            for j in range(1, 2 * n):
                ef = op(n, t, i, 'E', op(n, t, j, 'F', p))
                fe = op(n, t, j, 'F', op(n, t, i, 'E', p))
                rhs = mix(p, lambda w: qnum((t if i == n else 0) + sum(wt(n, i, x) for x in w), w))
                check(add(ef, fe, 0, -1) == (rhs if i == j else {}), "Chevalley commutator")
                for name, sg in [('E', 1), ('F', -1)]:
                    ku = op(n, t, i, 'K', op(n, t, j, name, p))
                    uk = op(n, t, j, name, op(n, t, i, 'K', p))
                    cartan = 2 * int(i == j) - int(abs(i - j) == 1)
                    check(ku == add({}, uk, sg * cartan), "Cartan conjugation")
        for z in ('E', 'F'):
            for i in range(1, 2 * n):
                for j in range(1, 2 * n):
                    if i == j:
                        continue
                    ii = lambda v: op(n, t, i, z, v)
                    jj = lambda v: op(n, t, j, z, v)
                    if abs(i - j) > 1:
                        check(ii(jj(p)) == jj(ii(p)), "distant roots")
                    else:
                        mid = ii(jj(ii(p)))
                        lhs = add(ii(ii(jj(p))), jj(ii(ii(p))))
                        check(lhs == add(add({}, mid, 1), mid, -1), "quantum Serre")
        for a, b in itertools.product(range(n), repeat=2):
            actual = classical(rad(n, t, a, b, p))
            test = {}
            for (w, e), c in p.items():
                for v, h in klass(a, b, t, w).items():
                    put(test, v, sign(a + b + 1) * c * h)
            check(actual == test, "classical second-order limit")


def run():
    for n in (2, 3):
        d = det(n)
        lit, cor = doubles(n)
        for x in itertools.product(range(n), repeat=2):
            g = letter(*x)
            check(prod(g, cor) == prod(cor, g), "central corrected element")
        if n == 3:
            g = letter(0, 1)
            check(prod(g, lit) != prod(lit, g), "literal commutator")
            image = op(3, 0, 4, 'E', lit)
            check(bool(image), "literal Levi raising")
            print("literal E4 first PBW coefficient:", sorted(image.items())[0])
        for k in (1, 2):
            p = d if k == 1 else prod(d, d)
            t = k - n
            for j in range(1, 2 * n):
                check(not op(n, t, j, 'E', p), "singular determinant power")
                if j != n:
                    check(not op(n, t, j, 'F', p), "Levi invariant")
                else:
                    check(bool(op(n, t, j, 'F', p)), "noncompact lowering")
                r = (t - 2 * k) if j == n else 0
                check(op(n, t, j, 'K', p) == add({}, p, r), "singular vector weight")
            cofactor = mix(det(n - 1), lambda w: {((tuple((a + 1, b + 1) for a, b in w)), 0): 1})
            target = prod(d if k == 2 else one, cofactor)
            series = {}
            for z in range(k):
                series = add(series, target, -2 * z)
            for u in range(-3, 3):
                image = op(n, u, n, 'E', p)
                lhs = add(add({}, image, 1), image, -1, -1)
                rhs = add(add({}, series, u), series, 2 * (k - n) - u, -1)
                check(lhs == rhs, "closed E-middle coefficient")
            check(bool(op(n, t + 1, n, 'E', p)), "shifted weight")
            for a, b in itertools.product(range(n), repeat=2):
                check(not rad(n, t, a, b, p), "radical equation")
        algebra(n)
        for a, b in itertools.product(range(n), repeat=2):
            check(bool(rad(n, 2, a, b, letter(a, b))), "nonzero individual radical operator")
        if n == 3:
            w = ((0, 2), (1, 1), (2, 0))
            v = ((1, 2), (2, 1))
            u = ((1, 1), (2, 2))
            for t in (-2, 0, 1):
                want = {(v, -t - 1): 1, (v, 1 - t): -1, (u, -t): -1}
                check(middle(n, t, w) == want, "three removed coordinates")
        for r in range(1, n + 1):
            t = 0
            h = one
            for a in range(r):
                h = prod(h, det(r))
            for a, b in itertools.product(range(n), repeat=2):
                check(not rad(n, t, a, b, h), "rectangular components in the kernel")
        print("rank", n, "PBW, EF/K, singular powers 1,2, radical and classical limits: PASS")


def mutations():
    # Mutate only the implementation above this function. No syntax or infrastructure failure is a kill.
    edits = [
        ("if b <= a:", "if b >= a:"),
        ("return add({}, base, 1)", "return add({}, base, -1)"),
        ("if a[1] < b[1]:", "if a[1] > b[1]:"),
        ("cross, -1, -1)", "cross, -1, 1)"),
        ("cross, 1), cross", "cross, 2), cross"),
        ("straight(w + v)", "straight(v + w)"),
        ("sum(x > y for", "sum(x < y for"),
        ("i % 2 == 0", "i % 2 == 1"),
        ("straight(w), -inv(s)", "straight(w), inv(s)"),
        ("-2 * inv(r)", "-inv(r)"),
        ("inv(s) * sign(inv(r))", "inv(s) + sign(inv(r))"),
        ("inv(cols) - inv(r)", "inv(cols) + inv(r)"),
        ("n - 1 - j) for i", "j) for i"),
        ("j - n - 1) if j", "j - n) if j"),
        ("n - j - 1)", "n - j)"),
        ("-int(x[0] == 0) - int", "-int(x[0] == 0) + int"),
        ("int(x[dim] == h) - int", "int(x[dim] == h) + int"),
        ("(1 if t >= 0 else -1)", "(1 if t >= 0 else 1)"),
        ("abs(t), 2)", "abs(t), 1)"),
        ("h + int(raising)", "h + int(not raising)"),
        ("if raising else -sum", "if raising else sum"),
        ("for z in w[i + 1:])", "for z in w[:i])"),
        ("return n + a, a - 1, b", "return n - a, a - 1, b"),
        ("return n - b, a, b - 1", "return n + b, a, b - 1"),
        ("return qnum(t + sum", "return qnum(t - sum"),
        ("return add(left, right, -1, -1)", "return add(left, right, 1, -1)"),
        ("if j == n else 0) + sum", "if j == n else 1) + sum"),
        ("prod(letter(0, 0), p)", "prod(letter(0, 1), p)"),
        ("if r != a:", "if r == a:"),
        ("if j == i or d != b:", "if j != i or d != b:"),
    ]
    src = pathlib.Path(__file__).read_text(encoding="ascii")
    head, tail = src.split("def mutations():", 1)
    with tempfile.TemporaryDirectory() as tmp:
        for i, (before, after) in enumerate(edits):
            check(before in head and before != after, "mutation target")
            # The shared skew bracket is mutated at its first implementation site only.
            altered = head.replace(before, after, 1) + "def mutations():" + tail
            py = pathlib.Path(tmp, "change_%02d.py" % i)
            py.write_bytes(altered.encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [str(py)]
            code = subprocess.run(args, capture_output=True, timeout=30)
            check(code.returncode != 0 and b"ArithmeticError:" in code.stderr, "surviving change %d" % i)
    print("physical semantic mutations:", len(edits), "killed")


if __name__ == '__main__':
    run()
    if sys.argv[1:] == ["--mutate"]:
        mutations()
