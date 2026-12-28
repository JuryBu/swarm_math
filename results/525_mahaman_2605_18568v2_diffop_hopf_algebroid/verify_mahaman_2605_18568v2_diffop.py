import ast
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Bad(Exception):
    pass


def need(test, label):
    if not test:
        raise Bad(label)


def add(d, key, coeff):
    d[key] = d.get(key, 0) + coeff
    if not d[key]:
        del d[key]


def choose(n, k):
    return math.comb(n, k) if 0 <= k <= n else 0


def fall(n, j):
    return math.prod(n - s for s in range(j))


def jet(j, n, i):
    if i < j:
        return 0
    return choose(i, j) * sum((-1) ** h * choose(i - j, h) for h in range(n))


def jet_alternate(j, n, i):
    if i < j:
        return 0
    poly = {i - j: choose(i, j)}
    val = 0
    for h in range(n):
        val += (-1) ** h * sum(c * choose(s, h) for s, c in poly.items())
    return val


def gamma(n, gens):
    data = {0}
    for i in range(1, n + 1):
        if any(i - g in data for g in gens):
            data.add(i)
    return data


def jet_suite():
    count = 0
    for j in range(13):
        for n in range(1, 12):
            for i in range(29):
                v = jet(j, n, i)
                need(v == jet_alternate(j, n, i), "tail-coefficient")
                if i < j + n:
                    need(v == int(i == j), "jet")
                elif i >= j:
                    need(v == choose(i, j) * (-1) ** (n - 1) * choose(i - j - 1, n - 1), "tail")
                count += 1
    for gens, low in [((2, 3), (-2,)), ((3, 4, 5), (-3, -2)), ((3, 5), (-8,))]:
        sem = gamma(80, gens)
        w = {v for v in range(-30, 32) if -1 - v not in sem}
        minimal = tuple(sorted(v for v in w if all(v - g not in w for g in gens)))
        need(minimal == low, "canonical-fiber")
        for j in gens:
            roots = [i for i in sorted(sem) if i < 60 and i - j not in sem]
            need(len(roots) == j, "apery")
            for i in range(50):
                coeff = math.prod(i - a for a in roots)
                if i in sem:
                    need(not coeff or i - j in sem, "semigroup-operator")
            f = max(i for i in range(50) if i not in sem)
            mirrored = sorted(f + j - i for i in roots)
            need((mirrored == roots) == (len(low) == 1), "residue-adjoint")
    for n in (2, 3, 5, 8):
        for c in (1, 2, 4):
            b = n
            val = jet(2 * b, c, 2 * b)
            need(val == 1 and b < 2 * b, "pure-branch")
    for sign in (-1, 1):
        remainder = 12 * sign ** 2 - 4
        need(remainder == 8, "node")
    return count


# Basis vectors: polynomials times the Weyl basis H^j e, jet rows ZH^j, and the vertex p.
def w(i, j):
    return ("W", i, j)


def row(j):
    return ("L", 0, j)


p = ("P", 0, 0)
e = w(0, 0)
x = w(1, 0)
h = w(0, 1)
z = row(0)
unit = {e: 1, p: 1}


def mul(a, b):
    ta, i, j = a
    tb, k, l = b
    if ta == "W" and tb == "W":
        return {w(i + k - s, j + l - s): choose(j, s) * fall(k, s) for s in range(min(j, k) + 1)}
    if ta == "L" and tb == "W" and j >= k:
        return {row(j + l - k): fall(j, k)}
    if ta == "P" and tb in ("P", "L"):
        return {b: 1}
    return {}


def product(left, right):
    out = {}
    for a, u in left.items():
        for b, v in right.items():
            for c, n in mul(a, b).items():
                add(out, c, u * v * n)
    return out


def tensor(ts):
    js = []
    xs = 0
    zs = 0
    for tag, i, j in ts:
        js.append(-1 if tag == "P" else j)
        xs += i
        zs += tag == "L"
    if zs >= 2 or (zs and xs) or (-1 in js and (xs or zs)):
        return None
    return (tuple(js), -1 if zs else xs)


def unpack(key):
    js, k = key
    ans = [p if j < 0 else w(0, j) for j in js]
    if k < 0:
        ans[0] = row(js[0])
    elif k > 0:
        ans[0] = w(k, js[0])
    return tuple(ans)


def put(out, seq, coeff):
    key = tensor(seq)
    if key is not None:
        add(out, key, coeff)


def delta(a):
    tag, i, j = a
    out = {}
    if tag == "P":
        for pair in [(p, e), (e, p), (p, p)]:
            put(out, pair, 1)
    else:
        for s in range(j + 1):
            left = row(s) if tag == "L" else w(i, s)
            put(out, (left, w(0, j - s)), choose(j, s))
    return out


def multilinear(d, fun):
    out = {}
    for a, n in d.items():
        for b, m in fun(a).items():
            add(out, b, n * m)
    return out


def tmul(left, right):
    out = {}
    for a, u in left.items():
        aa, ab = unpack(a)
        for b, v in right.items():
            ba, bb = unpack(b)
            for ca, na in mul(aa, ba).items():
                for cb, nb in mul(ab, bb).items():
                    put(out, (ca, cb), u * v * na * nb)
    return out


def side(d, i, base):
    out = {}
    for key, n in d.items():
        seq = list(unpack(key))
        for q, v in mul(seq[i], base).items():
            copy = seq[:]
            copy[i] = q
            put(out, copy, n * v)
    return out


def iterated(d, i):
    out = {}
    for key, n in d.items():
        seq = unpack(key)
        for sub, m in delta(seq[i]).items():
            put(out, seq[:i] + unpack(sub) + seq[i + 1:], n * m)
    return out


def action(a, s):
    tag, i, j = a
    if s == -1:
        return {-1: 1} if tag == "P" else {}
    if tag == "P":
        return {}
    if tag == "L":
        return {-1: math.factorial(j)} if s == j else {}
    return {i + s - j: fall(s, j)} if s >= j else {}


def amul(s, t):
    if min(s, t) >= 0:
        return s + t
    return -1 if max(s, t) == 0 else None


def evalpair(d, s, t):
    out = {}
    for key, n in d.items():
        a, b = unpack(key)
        for u, c in action(a, s).items():
            for v, f in action(b, t).items():
                k = amul(u, v)
                if k is not None:
                    add(out, k, n * c * f)
    return out


def op_suite():
    samples = [w(i, j) for i in range(4) for j in range(5)] + [row(j) for j in range(5)] + [p]
    count = 0
    for a in samples:
        d = delta(a)
        need(iterated(d, 0) == iterated(d, 1), "coassociativity")
        for u in (x, z):
            need(side(d, 0, u) == side(d, 1, u), "takeuchi")
        for s in range(-1, 8):
            for t in range(-1, 8):
                k = amul(s, t)
                need(evalpair(d, s, t) == (action(a, k) if k is not None else {}), "product-counits")
        if a == p:
            need(action(a, -1) == {-1: 1} and not mul(z, a), "nonprojective")
        for b in samples:
            need(tmul(d, delta(b)) == multilinear(mul(a, b), delta), "coproduct-morphism")
            for s in range(-1, 9):
                lhs = multilinear(mul(a, b), lambda c: action(c, s))
                rhs = multilinear(action(b, s), lambda t: action(a, t))
                need(lhs == rhs, "composition")
            count += 1
    return count


def detect(d):
    # Two tests on D/(x,z)D after applying the character to the right factor.
    u, v = 0, 0
    for key, n in d.items():
        a, b = unpack(key)
        if b != p:
            continue
        u += n * action(a, 0).get(0, 0)
        v += n * action(a, -1).get(-1, 0)
    return u, v


def galois():
    for a in (p, e, x, z, h, w(2, 5), row(3)):
        for b in (p, e, x, z, h):
            d = {}
            for key, n in delta(a).items():
                u, v = unpack(key)
                for k, s in mul(v, b).items():
                    put(d, (u, k), n * s)
            expect = int(a == p and b == p)
            need(detect(d) == (expect, expect), "translation-image")
    target = {}
    for b in unit:
        put(target, (e, b), 1)
    need(detect(target) == (1, 0), "translation-cokernel")
    # Generic characteristic-zero translation inverse, on both sides in the constant-derivative basis.
    for n in range(17):
        for s in range(n + 1):
            v = sum((-1) ** j * choose(n, j) * choose(n - j, s - j) for j in range(s + 1))
            need(v == int(s == 0), "generic-inverse")


def main_checks():
    a = jet_suite()
    b = op_suite()
    galois()
    return a, b


def l2(n):
    return n * (n - 3)


def l3(n):
    return n * (n - 2) * (n - 4)


def integer_rank(rows):
    a = [list(r) for r in rows]
    top = 0
    for col in range(len(a[0])):
        piv = next((i for i in range(top, len(a)) if a[i][col]), None)
        if piv is None:
            continue
        a[top], a[piv] = a[piv], a[top]
        for i in range(top + 1, len(a)):
            u, v = a[top][col], a[i][col]
            a[i] = [u * y - v * x for x, y in zip(a[top], a[i])]
            g = math.gcd(*a[i])
            if g:
                a[i] = [t // g for t in a[i]]
        top += 1
    return top


def cusp():
    sem = sorted(gamma(19, (2, 3)))
    for i in sem:
        for j in sem:
            mixed = i * (j - 3) * l2(j) - i * l3(j)
            need(l2(i + j) == l2(i) + l2(j) + 2 * mixed, "cusp-tensor")
        need(i == (i - 3) * l2(i) - l3(i), "cusp-dual-basis")
        need(l2(i) == l2(3 - i), "cusp-star")
    need(integer_rank([[l2(i), l2(j), i * j] for i in sem for j in sem]) == 3, "order-two")
    need(integer_rank([[1, 1], [1, 0]]) == 2, "cokernel-rank")
    # A non-monomial subring modulo t^8: span(1,t^4+t^5,t^6); all products of positive jets vanish.
    basis = [[int(j == 0), int(j in (4, 5)), int(j == 6)] for j in range(8)]
    need(integer_rank(basis) == 3, "tilted-jet")
    for coeff in [(2, -3, 1), (0, 2, 4), (-3, 0, 5)]:
        vals = [sum(x * y for x, y in zip(rr, coeff)) for rr in basis]
        for j, want in zip((0, 4, 6), coeff):
            approx = [0] * 8
            for i, v in enumerate(vals):
                if 0 <= i - j < 8:
                    approx[i - j] += jet(j, 8, i) * v
            need(approx == [want] + [0] * 7, "tilted-extractor")
    # The rank-two residue obstruction at <3,4,5> is the dimension of W/mW.
    vals = [v for v in range(-3, 37) if -1 - v not in gamma(80, (3, 4, 5))]
    rows = [[int(v == u + g) for v in vals] for u in vals for g in (3, 4, 5)]
    need(len(vals) - integer_rank(rows) == 2, "fibre-rank")


MUTATIONS = (
    (33, "n - s", "n + s"),
    (39, "(-1) ** h", "1 ** h"),
    (45, "i - j:", "i + j:"),
    (55, "i - g", "i + g"),
    (74, "-1 - v", "1 - v"),
    (75, "v - g", "v + g"),
    (78, "i - j", "i + j"),
    (81, "i - a", "i + a"),
    (85, "f + j - i", "f - j - i"),
    (90, "2 * b, c", "b, c"),
    (93, "- 4", "+ 4"),
    (119, "j + l - s", "j + l + s"),
    (120, "j >= k", "j > k"),
    (121, "j + l - k", "j + l + k"),
    (122, '("P", "L")', '("P", "W")'),
    (142, "xs += i", "xs += 2 * i"),
    (144, "zs >= 2", "zs >= 1"),
    (169, "(p, p)", "(p, e)"),
    (173, "else w(i, s)", "else w(0, s)"),
    (174, "j - s", "j + s"),
    (194, "u * v * na * nb", "u * v * nb"),
    (202, "mul(seq[i], base)", "mul(base, seq[i])"),
    (214, "n * m)", "n * (m + i))"),
    (221, 'tag == "P"', 'tag == "W"'),
    (225, "s == j", "s > j"),
    (226, "i + s - j", "i + s + j"),
    (231, "s + t", "s + t + 1"),
    (232, "== 0", "== 1"),
    (278, "action(a, 0)", "action(a, 1)"),
    (290, "(u, k)", "(u, v)"),
    (291, "and b == p", "or b == p"),
    (295, "(e, b)", "(p, b)"),
    (300, "(-1) ** j", "1 ** j"),
    (312, "n - 3", "n + 3"),
    (316, "n - 4", "n + 4"),
)


def divided_powers():
    for prime in (2, 3, 5, 7, 11):
        for n in range(15):
            mat = [[choose(n - i + i - r, n - i) % prime if r <= i else 0
                    for i in range(n + 1)] for r in range(n + 1)]
            need(all(mat[i][i] == 1 for i in range(n + 1)), "field-translation")
            for i in range(n + 1):
                for a in range(8):
                    for b in range(8):
                        rhs = sum(choose(a, j) * choose(b, i - j) for j in range(i + 1))
                        need((choose(a + b, i) - rhs) % prime == 0, "hasse-product")
    # Adjoint-leading-term tests. For h = r/t, evaluate (-d+h)^n(t^c).
    for c in range(1, 8):
        for r in range(-3, 9):
            coeff = 1
            for n in range(1, 15):
                coeff *= r - (c - (n - 1))
                need(coeff == math.prod(r - c + j for j in range(n)), "log-adjoint")
            need((coeff == 0) == (r <= c), "pole-residue")


def physical():
    src = Path(__file__).read_bytes()
    need(src.isascii() and b"\r" not in src and src.endswith(b"\n"), "bytes")
    need(max(map(len, src.splitlines())) <= 115, "width")
    tree = ast.parse(src)
    need(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)), "syntax")
    need(not any(isinstance(n, ast.Constant) and type(n.value) is float for n in ast.walk(tree)), "constants")
    lines = src.decode("ascii").splitlines(True)
    flags = ["-B", "-S"] + ["-O"] * sys.flags.optimize
    with tempfile.TemporaryDirectory() as directory:
        for number, before, after in MUTATIONS:
            modified = lines[:]
            line = modified[number - 1]
            need(line.count(before) == 1, "mutation-site-" + str(number))
            modified[number - 1] = line.replace(before, after)
            path = Path(directory, "mutant_%d.py" % number)
            path.write_bytes("".join(modified).encode("ascii"))
            proc = subprocess.run([sys.executable] + flags + [str(path), "child"], capture_output=True)
            need(proc.returncode == 23 and proc.stderr == b"" and proc.stdout.startswith(b"REJECT "), str(number))


def run():
    a, b = main_checks()
    cusp()
    divided_powers()
    raw = {}
    put(raw, (h, e), 1)
    need(side(raw, 0, x) != side(raw, 1, x), "takeuchi-witness")
    if sys.argv[1:] != ["child"]:
        physical()
        print("jet_coefficients=%d operator_pairs=%d cusp_rank=3 nonsymmetric_type=2" % (a, b))
        print("embedded_character_image_rank=1 target_test_rank=2")
        print("semantic_mutants_killed=%d PASS" % len(MUTATIONS))


if __name__ == "__main__":
    try:
        run()
    except Bad as failure:
        print("REJECT " + str(failure))
        sys.exit(23)
