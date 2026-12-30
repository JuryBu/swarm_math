"""Exact certificates for meridian covers of spherical charts."""
import ast
import hashlib
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def require(ok, label):
    if not ok:
        raise ValueError(label)


def det(rows):
    if not rows:
        return 1
    if len(rows) == 1:
        return rows[0][0]
    total = 0
    for j, a in enumerate(rows[0]):
        minor = [r[:j] + r[j + 1:] for r in rows[1:]]
        total += (-1) ** j * a * det(minor)
    return total


def factors(rows, n):
    last = 1
    seq = []
    for k in range(1, min(n, len(rows)) + 1):
        delta = 0
        for rr in itertools.combinations(rows, k):
            for cc in itertools.combinations(range(n), k):
                minor = [[r[j] for j in cc] for r in rr]
                delta = math.gcd(delta, abs(det(minor)))
        if not delta:
            break
        seq.append(delta // last)
        last = delta
    return tuple(seq)


def invariants(rows, n):
    f = factors(rows, n)
    return n - len(f), math.prod(f), (f[-1] if f else 1)


def pairing(v, w):
    return sum(a * b for a, b in zip(v, w))


def veronese_rows(d):
    return [(d, -2), (0, 1)]


def exponent_to_cover(a, b, d):
    return (d * a - 2 * b, b)


def is_invariant(a, b, d):
    return (a + 2 * b) % d == 0


def quotient_root(m):
    h = math.gcd(2, m)
    return (2 // h, -m // h)


def weights(m):
    h = math.gcd(2, m)
    return m // h, 2 // h


def polynomial_coeff(n, wv, wz, degree):
    if degree < 0:
        return 0
    s = 0
    for b in range(degree // wz + 1):
        a = degree - b * wz
        if a % wv == 0:
            s += math.comb(a // wv + n - 1, n - 1)
    return s


def hyper_coeff(n, m, degree):
    wv, wz = weights(m)
    relation = 2 * wv
    return polynomial_coeff(n, wv, wz, degree) - polynomial_coeff(n, wv, wz, degree - relation)


def normal_form_coeff(n, m, degree):
    wv, wz = weights(m)
    s = 0
    for j in range(m):
        rest = degree - j * wz
        if rest >= 0 and rest % wv == 0:
            s += math.comb(rest // wv + n - 1, n - 1)
    return s


def tangent_dimension(n, m):
    return n if m == 1 else n + 1


def hilbert_veronese(n, d, k):
    return math.comb(d * k + n - 1, n - 1)


def compositions(total, n):
    if n == 1:
        yield (total,)
        return
    for i in range(total + 1):
        for t in compositions(total - i, n - 1):
            yield (i,) + t


def regular_vectors(rows, n):
    f = factors(rows, n)
    return len(f) == len(rows) and all(v == 1 for v in f)


def split_roots(down, up):
    return down == 2 and up == 1


def color_count(old, split):
    return old + int(split)


def lp_one_root(bound, coefficients, constants, gap):
    lo, hi = Fraction(0), Fraction(bound)
    for a, b in zip(coefficients, constants):
        if a < 0:
            hi = min(hi, Fraction(b, -a))
        elif a > 0:
            lo = max(lo, Fraction(-b, a))
        else:
            require(b >= 0, "constant inequality")
    require(lo <= hi, "infeasible")
    pos = hi if sum(coefficients) > 0 else lo
    return gap - sum(b - 1 + a * pos for a, b in zip(coefficients, constants))


def check():
    cases = 0
    for rows, n, want in [
        ([], 2, (2, 1, 1)),
        ([(2, 0), (0, 4)], 2, (0, 8, 4)),
        ([(6, 0, 0), (0, 10, 0)], 3, (1, 60, 30)),
        ([(1, 0, 0), (1, 2, 0), (1, 4, 0)], 3, (1, 2, 2)),
        ([(1, 2), (1, 3)], 2, (0, 1, 1)),
    ]:
        require(invariants(rows, n) == want, "Smith invariants")
        cases += 1
    require(det([[2, 4], [1, 3]]) == 2 and det([]) == 1, "orientation")
    for d in range(1, 13):
        rows = veronese_rows(d)
        require(invariants(rows, 2) == (0, d, d), "scalar cover")
        require(pairing(rows[0], (0, -1)) == 2 and pairing(rows[1], (0, -1)) == -1, "quadric tails")
        for a, b in itertools.product(range(-4, 5), repeat=2):
            x, y = exponent_to_cover(a, b, d)
            require((x, y) == (d * a - 2 * b, b) and is_invariant(x, y, d), "cover pullback")
            require(is_invariant(a, b, d) == (a % d == (-2 * b) % d), "weight parity")
            cases += 1
    for m, n, k in itertools.product(range(1, 10), (5, 6, 7), range(27)):
        wv, wz = weights(m)
        require(2 * wv == m * wz and math.gcd(wv, wz) == 1, "weighted degree")
        ra, rb = quotient_root(m)
        require(ra > 0 and rb < 0 and math.gcd(ra, -rb) == 1, "primitive root")
        require(ra * wv + rb * wz == 0, "central character")
        require(hyper_coeff(n, m, k) == normal_form_coeff(n, m, k), "Hilbert coefficients")
        require(tangent_dimension(n, m) - n == int(m >= 2), "cotangent dimension")
        cases += 1
    for d, k in itertools.product(range(1, 5), range(4)):
        s = sum(1 for a in compositions(k * d, 5) if sum(a) == k * d)
        require(hilbert_veronese(5, d, k) == s, "Veronese Hilbert series")
        cases += 1
    outside = [(2, 0), (0, 1)]
    inside = [(1, 0), (1, 0), (0, 1)]
    require(invariants(outside, 2) == (0, 2, 2), "quotient of the node")
    require(invariants(inside, 2) == (0, 1, 1), "node has trivial regional group")
    require(not regular_vectors(inside, 2) and regular_vectors([(1, 0), (0, 1)], 2), "color labels")
    require(not regular_vectors([(2, 0)], 2), "vector primitivity")
    require(split_roots(2, 1) and not split_roots(1, 1) and not split_roots(2, 2), "type change")
    require(color_count(1, True) == 2 and color_count(1, False) == 1, "paired colors")
    require(pairing((1, 0), (1, -1)) == 1 and pairing((0, 1), (1, -1)) == -1, "upstairs pair")
    require(lp_one_root(10, [2, -1], [1, 1], 1) == 0, "smooth conic chart")
    require(lp_one_root(10, [2, -3], [1, 1], 1) == 1, "negative LP slope")
    require(lp_one_root(10, [3, -2], [1, 1], 2) == Fraction(3, 2), "fractional vertex")
    return cases


MUTATIONS = [
    ("return rows[0][0]", "return -rows[0][0]"),
    ("(-1) ** j * a", "1 ** j * a"),
    ("math.gcd(delta, abs(det(minor)))", "max(delta, abs(det(minor)))"),
    ("seq.append(delta // last)", "seq.append(delta)"),
    ("last = delta", "last = 1"),
    ("n - len(f), math.prod(f)", "n, math.prod(f)"),
    ("math.prod(f), (f[-1]", "sum(f), (f[-1]"),
    ("(f[-1] if f", "(f[0] if f"),
    ("a * b for a, b", "a + b for a, b"),
    ("[(d, -2), (0, 1)]", "[(d, -1), (0, 1)]"),
    ("d * a - 2 * b, b)", "d * a + 2 * b, b)"),
    ("(a + 2 * b) % d", "(a + b) % d"),
    ("(2 // h, -m // h)", "(2, -m)"),
    ("return m // h, 2 // h", "return m, 2"),
    ("range(degree // wz + 1)", "range(degree // wz)"),
    ("a = degree - b * wz", "a = degree + b * wz"),
    ("relation = 2 * wv", "relation = wv"),
    ("for j in range(m):", "for j in range(m + 1):"),
    ("if m == 1 else n + 1", "if m <= 2 else n + 1"),
    ("d * k + n - 1, n - 1", "d * k + n, n - 1"),
    ("len(f) == len(rows) and", "len(f) <= len(rows) and"),
    ("all(v == 1 for v in f)", "all(v >= 1 for v in f)"),
    ("down == 2 and up == 1", "down == 2 or up == 1"),
    ("old + int(split)", "old - int(split)"),
    ("min(hi, Fraction(b, -a))", "max(hi, Fraction(b, -a))"),
    ("sum(coefficients) > 0", "sum(coefficients) < 0"),
]


def mutation_suite():
    raw = pathlib.Path(__file__).read_bytes()
    require(b"\r" not in raw and raw.endswith(b"\n"), "line endings")
    source = raw.decode("ascii")
    require(max(map(len, source.splitlines())) <= 115, "line width")
    t = ast.parse(source)
    require(not any(isinstance(x, (ast.Assert, ast.Div)) for x in ast.walk(t)), "syntax")
    require(not any(isinstance(x, ast.Constant) and isinstance(x.value, float) for x in ast.walk(t)), "exact")
    pre, mark, rest = source.partition("\nMUTATIONS = ")
    require(mark != "", "mutation table")
    digest = hashlib.sha256()
    with tempfile.TemporaryDirectory() as folder:
        path = pathlib.Path(folder, "variant.py")
        for index, (before, after) in enumerate(MUTATIONS):
            hit = [i for i, line in enumerate(pre.splitlines()) if before in line]
            require(len(hit) >= 1, "missing mutant")
            lines = pre.splitlines(keepends=True)
            j = hit[0]
            lines[j] = lines[j].replace(before, after, 1)
            variant = "".join(lines) + mark + rest
            require(sum(x != y for x, y in zip(source.splitlines(), variant.splitlines())) == 1, "physical line")
            path.write_bytes(variant.encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            p = subprocess.run([sys.executable] + flags + [str(path)], capture_output=True, timeout=30)
            valid = p.returncode != 0 and b"ValueError:" in p.stderr
            require(valid, "survived or accidental error: " + str(index))
            require(not p.stdout, "partial pass")
            digest.update(hashlib.sha256(path.read_bytes()).digest())
    print("physical mathematical mutants killed:", len(MUTATIONS), "of", len(MUTATIONS))
    print("mutant source digest:", digest.hexdigest())


if __name__ == "__main__":
    case_count = check()
    if sys.argv[1:] == ["--mutate"]:
        mutation_suite()
    elif not sys.argv[1:]:
        print("exact parameter cases:", case_count)
        print("node downstairs and upstairs regional orders: 2, 1")
        print("scalar covers, quadrics, root pairs, Smith groups and Hilbert series: PASS")
    else:
        raise ValueError("unsupported option")
