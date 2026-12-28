"""Exact finite controls for hulls, degree orientations and grid kernels (Python 3.9+)."""
import ast
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Reject(Exception):
    pass


def need(ok, label):
    if not ok:
        raise Reject(label)


def plus(a, b):
    return (a[0] + b[0], a[1] | b[1])


def times(a, b):
    color = 0
    for i, j in itertools.product(range(2), repeat=2):
        if (a[1] & (1 << i)) and (b[1] & (1 << j)):
            color |= 1 << (i ^ j)
    return a[0] * b[0], color


ZERO, WHITE, RED = (0, 0), (1, 1), (1, 2)


def image(a, b):
    return a + b, int(a > 0) + 2 * int(b > 0)


def polyadd(f, h):
    return {j: plus(f.get(j, ZERO), h.get(j, ZERO)) for j in set(f) | set(h)}


def polymul(f, h):
    c = {}
    for i, a in f.items():
        for j, b in h.items():
            c[i + j] = plus(c.get(i + j, ZERO), times(a, b))
    return c


def shift(f, n):
    return {i + n: a for i, a in f.items()}


def integral(f):
    return all(j >= 0 for j in f)


def white(f):
    return all(v[1] == 1 for v in f.values())


def band(f):
    return all((i >= 0 and a[1] == 1) or (i < 0 and a[1] == 2) for i, a in f.items())


def local_member(f):
    d = max([0] + [-i for i in f])
    numer = shift(f, d)
    return integral(numer) and band(numer)


def coefficients():
    vals = sorted({image(a, b) for a, b in itertools.product(range(4), repeat=2)})
    for a, b, c in itertools.product(vals, repeat=3):
        need(plus(plus(a, b), c) == plus(a, plus(b, c)), "add-assoc")
        need(times(times(a, b), c) == times(a, times(b, c)), "mul-assoc")
        need(times(a, plus(b, c)) == plus(times(a, b), times(a, c)), "distribute")
    for a, b in itertools.product(vals, repeat=2):
        need(plus(a, b) == plus(b, a) and times(a, b) == times(b, a), "commute")
        need(plus(a, ZERO) == times(a, WHITE) == a and times(a, ZERO) == ZERO, "units")
        need((times(a, b) == ZERO) == (ZERO in (a, b)), "no-zero-divisors")
        need(b == ZERO or plus(a, b)[0] > a[0], "upper-bound")
    for a, b, c, d in itertools.product(range(4), repeat=4):
        left, right = image(a, b), image(c, d)
        need(plus(left, right) == image(a + c, b + d), "group-semiring-sum")
        need(times(left, right) == image(a * c + b * d, a * d + b * c), "group-semiring-product")
    need(plus(WHITE, RED) == (2, 3), "mixed")
    for j, cp in itertools.product(range(2), vals):
        axis = 1 << j
        if cp[1] not in (0, axis):
            continue
        for cq in vals:
            if cq[1] not in (0, axis):
                continue
            diffs = [z for z in vals if plus(cp, z) == cq]
            need(len(diffs) <= 1 and all(z[1] in (0, axis) for z in diffs), "axis-subtractive-as")
    return len(vals)


def polys():
    mx = plus(WHITE, RED)
    f, h = {-1: RED, 1: WHITE}, {0: RED, 2: RED}
    need(shift(f, 1) == {0: RED, 2: WHITE}, "shift")
    need(polyadd(f, h) == dict(list(f.items()) + list(h.items())), "polyadd")
    need(polymul(f, h) == {-1: WHITE, 1: mx, 3: RED}, "polymul")
    need(not integral(f) and integral(shift(f, 1)), "polynomial-ring")
    need(not white(f) and band(f) and not local_member(f), "extension-not-localized")
    need(not band({-1: WHITE}) and local_member({-1: WHITE}), "localized-not-extension")
    need(not local_member({-2: RED}), "localized-denominator")
    need(band({-2: RED}) and band({-1: RED, 0: WHITE}), "permitted-degrees")
    vals = (ZERO, WHITE, RED, (2, 1), (2, 2), mx)
    fs = [{i: a for i, a in zip((-1, 0, 1), row) if a != ZERO}
          for row in itertools.product(vals, repeat=3)]
    for x in fs:
        need((not integral(x) or (band(x) == white(x))), "contraction")
        need(local_member(x) == white(x), "fraction-classification")
        for d in range(4):
            need(shift(shift(x, d), -d) == x, "fraction-shift")
            need(polymul(x, {d: WHITE}) == shift(x, d), "denominator-action")
        ambiguous = False
        for j, a in x.items():
            if a[1] == 3:
                w = dict(x)
                w[j] = (a[0], 1)
                need(w != x and polyadd(x, w) == polyadd(x, x), "mixed-coefficient-witness")
                ambiguous = True
        need(ambiguous == any(a[1] == 3 for a in x.values()), "orientation")
    for x, y in itertools.product(fs[::13], fs[::11]):
        s, t = 2, 3
        a, b = shift(x, s), shift(y, t)
        need(integral(a) and integral(b), "representatives")
        need(shift(polyadd(shift(a, t), shift(b, s)), -s - t) == polyadd(x, y), "fractions-add")
        need(shift(polymul(a, b), -s - t) == polymul(x, y), "fractions-multiply")
        need((not x or not y) == (not polymul(x, y)), "laurent-no-zero-divisors")
    p, a, b = {-1: mx}, {-1: WHITE}, {-1: RED}
    need(a != b and p == polyadd(a, b) and polyadd(p, a) == polyadd(p, b), "obstruction")
    raw = lambda x: len(x) <= 1 and all(i <= 0 for i in x) and white(x)
    need(raw({0: WHITE}) and raw(a) and not raw(polyadd(a, {0: WHITE})), "raw-fractions-not-closed")
    return len(fs)


def closed(t, h):
    return 0 in h and all(t[x][y] in h for x in h for y in h)


def hull(t, h):
    return frozenset(z for z in range(len(t)) if any(t[a][z] in h for a in h))


def subtractive(t, h):
    return all(z in h or t[a][z] not in h for a in h for z in range(len(t)))


def unique(t, h):
    return all(sum(t[a][z] == b for z in range(len(t))) <= 1 for a in h for b in h)


def cancel(t, h):
    return all(len({t[a][z] for z in h}) == len(h) for a in h)


def upper(t):
    return all(x == y or y not in t[x] or x not in t[y] for x in range(len(t)) for y in range(len(t)))


def finite():
    total = [0] * 7
    for n in range(1, 5):
        cells = list(itertools.combinations_with_replacement(range(1, n), 2))
        subs = [frozenset(i for i in range(n) if b & (1 << i)) for b in range(1, 1 << n, 2)]
        for entries in itertools.product(range(n), repeat=len(cells)):
            total[0] += 1
            t = [[0] * n for _ in range(n)]
            for i in range(n):
                t[0][i] = t[i][0] = i
            for (i, j), v in zip(cells, entries):
                t[i][j] = t[j][i] = v
            if not all(t[t[i][j]][k] == t[i][t[j][k]] for i, j, k in itertools.product(range(n), repeat=3)):
                continue
            total[1] += 1
            ub = upper(t)
            total[2] += int(ub)
            hs = [h for h in subs if closed(t, h)]
            need(frozenset(range(n)) in hs, "whole-monoid")
            good = [h for h in hs if unique(t, h)]
            maximal = [h for h in good if not any(h < j for j in good)]
            for h in hs:
                d = hull(t, h)
                need(closed(t, d) and subtractive(t, d) and h <= d, "subtractive-hull")
                need(d == frozenset.intersection(*(j for j in hs if h <= j and subtractive(t, j))), "least")
                need((h in good) == cancel(t, d), "hull-criterion")
                need((not ub) or h not in good or len(h) == 1, "finite-upper-bound")
                total[3] += 1
                total[4] += int(h in good)
            for x, y in itertools.product(hs, repeat=2):
                join = frozenset(t[a][b] for a in x for b in y)
                answer = any(x <= j and y <= j for j in maximal)
                need(answer == cancel(t, hull(t, join)), "maximal-criterion")
                total[5] += 1
                total[6] += int(answer)
    return tuple(total)


def trace(word):
    a = b = 0
    path = [(a, b)]
    for step in word:
        if step == "N":
            a += 1
        else:
            b += 1
        path.append((a, b))
    return path


def dual(word):
    return "".join("N" if x == "E" else "E" for x in word)


def prefix(ms):
    v = [0]
    for m in ms:
        v.append(v[-1] + m)
    return v


def related(dx, dy, kernel):
    if kernel is None:
        return dx == 0 and dy == 0
    r, t = kernel
    return dx % r == 0 and dx * t == -dy * r


def bounded_kernel(xlim, ylim, value):
    hits = [(x, y) for x in range(1, xlim + 1) for y in range(1, ylim + 1) if value(x, 0) == value(0, y)]
    return min(hits) if hits else None


def kernel_checks():
    for m, n, torsion in itertools.product(range(1, 5), range(1, 5), range(1, 5)):
        for g, h in [(1, 1), (2, 3), (4, 2)]:
            v = lambda x, y: (m * g * x + n * h * y, h * y % torsion)
            vraw = lambda x, y: (m * x + n * y, y % torsion)
            ms = [2 * g, 3 * g, 2 * g]
            ns = [2 * h, 3 * h, 4 * h]
            xx = [x // math.gcd(*ms) for x in prefix(ms)]
            yy = [y // math.gcd(*ns) for y in prefix(ns)]
            kernel = bounded_kernel(xx[-1], yy[-1], v)
            for i, j, k, l in itertools.product(range(4), repeat=4):
                test = related(xx[i] - xx[k], yy[j] - yy[l], kernel)
                p = vraw(prefix(ms)[i], prefix(ns)[j])
                q = vraw(prefix(ms)[k], prefix(ns)[l])
                need(test == (p == q), "bounded-normalization")
    need(bounded_kernel(4, 4, lambda i, j: (i + j, j % 2)) == (2, 2), "minimal-period")
    need(bounded_kernel(1, 1, lambda i, j: (i + j, j % 2)) is None, "box-only")
    return 192


def checked_walks():
    paths = {}
    for n in range(1, 8):
        for word in itertools.product("NE", repeat=n):
            w = "".join(word)
            a, b = trace(w), trace(dual(w))
            need(all((x, y) == (v, u) for (x, y), (u, v) in zip(a, b)), "transpose")
            meet = {i for i in range(1, n + 1) if w[:i].count("N") * 2 == i}
            need({i for i in range(1, n + 1) if a[i] in b} == meet, "balanced")
            need((set(a[1:-1]) & set(b[1:-1])) == {a[i] for i in meet if i < n}, "interior")
            paths[w] = a, b
    need(prefix([2, 3, 1]) == [0, 2, 5, 6], "prefix")
    need(dual("NNENE") == "EENEN", "dual")
    need(trace("NEE") == [(0, 0), (1, 0), (1, 1), (1, 2)], "north-east")
    for w, (a, b) in paths.items():
        for steps_n, steps_e in [([1] * 7, [1] * 7), ([2, 3, 1, 1, 2, 4, 2], [3, 2, 1, 1, 1, 2, 2])]:
            x, y = prefix(steps_n), prefix(steps_e)
            for kernel, val in [
                    (None, lambda i, j: (i, j)),
                    ((3, 2), lambda i, j: (2 * i + 3 * j,)),
                    ((2, 2), lambda i, j: (i + j, j % 2))]:
                for i, j in a:
                    for k, l in b:
                        test = related(x[i] - x[k], y[j] - y[l], kernel)
                        need(test == (val(x[i], y[j]) == val(x[k], y[l])), "relation-lattice")
    aa, bb = paths["NNNN"]
    ab = {4 + 2 * i + 3 * j for i, j in aa[1:-1]} & {4 + 2 * i + 3 * j for i, j in bb[1:-1]}
    need(ab == {10}, "asynchronous")
    need(not related(1, -1, (2, 2)) and related(2, -2, (2, 2)), "torsion")
    need(related(3, -2, (3, 2)) and not related(2, -3, (3, 2)), "asymmetric-weights")
    for d, s, t in [(4, 2, 3), (5, 2, 3)]:
        seed = d
        in_u = lambda h: h == 0 or h >= d
        need(not in_u(s) and not in_u(t) and in_u(seed), "gap")
        for i, j in itertools.product(range(6), repeat=2):
            v = seed + i * s + j * t
            need(in_u(v) and in_u(v + s) and in_u(v + t), "stable-first-return")
            need((v + s) + t == (v + t) + s, "mesh")
    return len(paths)


def main_checks():
    a, b = coefficients(), polys()
    c = finite()
    need(c == (4126, 106, 42, 562, 147, 3234, 247), "finite-census")
    n = checked_walks()
    kernel_checks()
    print("PASS coefficients=%s Laurent-window=%s finite=%s NE-words=%s" % (a, b, c, n))


# Physical mutations below. Only the implementation above this line is mutated.
MUTANTS = [
    ("a[0] + b[0], a[1]", "a[0] * b[0], a[1]"),
    ("a[1] | b[1]", "a[1] ^ b[1]"),
    ("(i ^ j)", "(i | j)"),
    ("a[0] * b[0], color", "a[0] + b[0], color"),
    ("(1 << j)):", "(1 << i)):"),
    ("2 * int(b > 0)", "int(b > 0)"),
    ("(0, 0), (1, 1), (1, 2)", "(0, 0), (1, 2), (1, 1)"),
    ("set(f) | set(h)", "set(f) & set(h)"),
    ("c[i + j] = plus", "c[i - j] = plus"),
    ("i + n: a", "i - n: a"),
    ("j >= 0 for j in f", "j > 0 for j in f"),
    ("v[1] == 1 for v", "v[1] != 2 for v"),
    ("i < 0 and a[1] == 2", "i == -1 and a[1] == 2"),
    ("i >= 0 and a[1] == 1", "i > 0 and a[1] == 1"),
    ("[-i for i in f]", "[i for i in f]"),
    ("integral(numer) and band(numer)", "integral(numer) or band(numer)"),
    ("t[a][z] in h for a in h", "t[a][z] == 0 for a in h"),
    ("z in h or t[a][z] not in h", "z not in h or t[a][z] not in h"),
    ("<= 1 for a in h for b in h", "< 1 for a in h for b in h"),
    ("t[a][z] for z in h", "t[z][z] for z in h"),
    ("or y not in t[x] or", "or y in t[x] or"),
    ("not any(h < j for j in good)", "not any(h <= j for j in good)"),
    ("if closed(t, h)", "if closed(t, h) and len(h) < n"),
    ("a += 1", "b += 1"),
    ("b += 1\n        path", "a += 1\n        path"),
    ('"N" if x == "E" else "E"', '"N" if x == "N" else "E"'),
    ("v[-1] + m", "v[-1] + 1"),
    ("dx == 0 and dy == 0", "dx == 0 or dy == 0"),
    ("dx % r == 0 and", "True and"),
    ("dx * t == -dy * r", "dx * r == -dy * t"),
    ("count(\"N\") * 2 == i", "count(\"N\") * 2 != i"),
    ("a[i] for i in meet if i < n", "a[i] for i in meet if i <= n"),
    ("return min(hits) if hits", "return max(hits) if hits"),
    ("x // math.gcd(*ms)", "x // 1"),
    ("y // math.gcd(*ns)", "y // 1"),
    ("t[a][b] for a in x for b in y", "t[a][a] for a in x for b in y"),
]


def mutations():
    text = pathlib.Path(__file__).read_bytes().decode("ascii")
    head, tail = text.split("# Physical mutations below.", 1)
    with tempfile.TemporaryDirectory() as d:
        for i, (old, new) in enumerate(MUTANTS, 1):
            need(head.count(old) == 1, "mutation-target-%d" % i)
            path = pathlib.Path(d).joinpath("m%d.py" % i)
            body = head.replace(old, new) + "# Physical mutations below." + tail
            path.write_bytes(body.encode("ascii"))
            out = []
            for flags in [[], ["-O"]]:
                p = subprocess.run([sys.executable, "-B", "-S"] + flags + [str(path)], capture_output=True)
                need(p.returncode == 1 and not p.stderr and p.stdout.startswith(b"FAIL "), "survivor-%d" % i)
                out.append(p.stdout)
            need(out[0] == out[1], "mode-mismatch-%d" % i)
            print("KILL %02d %s" % (i, out[0].decode("ascii").strip()))
    print("PASS mutations=%d both modes" % len(MUTANTS))


def source_check():
    raw = pathlib.Path(__file__).read_bytes()
    t = raw.decode("ascii")
    need(not t.startswith("#!") and "\r" not in t and t.endswith("\n"), "format")
    need(max(map(len, t.splitlines())) <= 115, "columns")
    tree = ast.parse(t, feature_version=(3, 9))
    for z in ast.walk(tree):
        need(not isinstance(z, (ast.Assert, ast.Div)), "syntax")
        need(not isinstance(z, ast.Constant) or not isinstance(z.value, float), "float")


if __name__ == "__main__":
    try:
        source_check()
        if sys.argv[1:] == ["--mutations"]:
            mutations()
        elif not sys.argv[1:]:
            main_checks()
        else:
            raise Reject("arguments")
    except Reject as ex:
        print("FAIL", ex)
        sys.exit(1)
