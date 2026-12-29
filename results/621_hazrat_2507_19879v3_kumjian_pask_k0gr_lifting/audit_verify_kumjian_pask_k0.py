"""Independent finite witnesses; no author code, downloads or optional packages."""
import ast
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")

prod = itertools.product
bits = (0, 1)


class Fail(Exception):
    pass


def need(test, name):
    if not test:
        raise Fail(name)


def theta(z, a, b):
    if z == 0:
        return b, a  # M01
    return 1 - a, 1 - b  # M02


# Literal RHS after numbering edges f and e by the digits in the paper.
EQS = (
    ("11", "33"), ("12", "43"), ("21", "34"), ("22", "44"),
    ("33", "22"), ("34", "21"), ("43", "12"), ("44", "11"),
)


def normalize(z, colors, word, right=False):
    colors, word = list(colors), list(word)
    while True:
        js = [j for j in range(len(word) - 1) if colors[j:j + 2] == ['B', 'R']]
        if not js:
            return tuple(word)
        j = js[-1] if right else js[0]
        site = z ^ (j % 2)  # M03
        word[j:j + 2] = theta(site, *word[j:j + 2])
        colors[j:j + 2] = ['R', 'B']


def h(z, pair):
    a, b = pair
    if z:
        return 1 - a, 1 - b  # M04
    return 1 - b, 1 - a  # M05


def section_two():
    for idx, (a, b) in enumerate(EQS):
        z = idx // 4
        i, j = (int(n) for n in a)
        v, w = theta(z, (i - 1) % 2, (j - 1) % 2)
        rhs = str(3 - 2 * z + v) + str(3 - 2 * z + w)  # M06
        need(rhs == b, "printed-source")
    fail_counts = []
    for u, v, s, t in prod(bits, repeat=4):
        blue, red = (u, v), (s, t)
        fails = 0
        for z, i, j in prod(bits, repeat=3):
            raw = (i ^ blue[1 - z], j ^ red[z])  # M07
            other = (j ^ red[1 - z], i ^ blue[z])  # M08
            # Independently replay two routes as named target edges of the printed table.
            def cross(color, bit, terminal):
                flips = blue if color == 'f' else red
                base = (1, 3) if color == 'f' else (3, 1)
                letter = tuple(reversed(bits))[bit] if flips[terminal] else bit
                return str(base[1 - terminal] + letter)

            br = cross('f', i, 1 - z) + cross('e', j, z)
            rb = cross('e', j, 1 - z) + cross('f', i, z)
            agree = dict(EQS)[br] == rb
            need(agree == (theta(z, *raw) == other), "flip-diagram")
            fails += not agree
        fail_counts.append(fails)
    need(len(fail_counts) == 16 and min(fail_counts) >= 1, "no-state-flip")
    pairs = list(prod(bits, repeat=2))
    count = 0
    for z in bits:
        for n in range(1, 6):
            for colors in prod("BR", repeat=n):
                outs = set()
                for b in prod(bits, repeat=n):
                    word = normalize(z, colors, b)
                    need(normalize(z, colors, b, True) == word, "diamond")
                    outs.add(word)
                need(len(outs) == 2 ** n, "unique")
        for p, q in prod(pairs, repeat=2):
            w = normalize(z, "BBRR", p + q)
            need(w == h(z, p) + h(z, q), "block")
            # RB normal form folds by applying h to the red block.
            folded = h(z, w[:2]) + w[2:]  # M09
            need(folded == p + h(z, q), "KP2-fold")
            count += 1
    for i, j in prod(range(4), repeat=2):
        images = set()
        for w in prod(pairs, repeat=i + j):
            # RB normal form, j red letters. Gram/dual resolution = permutation.
            out = tuple(h(0, a) for a in w[:j]) + w[j:]  # M10
            images.add(out)
        need(images == set(prod(pairs, repeat=i + j)), "fold-KP3-4")
    # Mixed ghost-real commutation on product prefix modules. Check both sides
    # on every nonempty blue prefix, including cancellation failure.
    def ghost(i, state):
        if state is None or state[0][0] != i:
            return None
        return state[0][1:], state[1]

    def red(j, state):
        if state is None:
            return None
        return state[0], (j,) + state[1]

    for i, j, a, b, c in prod(bits, repeat=5):
        state = ((a, b), (c,))
        need(ghost(i, red(j, state)) == red(j, ghost(i, state)), "mixed-KP")
    return count, tuple(sorted(set(fail_counts)))


def u_perm(w, n, inverse):
    # Prefix map U:(i,c)->(c,i+1); multiplication on left prefix, not suffix.
    scale = 4 ** (n - 2)
    (i, c), tail = divmod(w // scale, 4), w % scale
    if inverse:
        first = 4 * ((c - 1) % 4) + i  # M11
    else:
        first = 4 * c + ((i + 1) % 4)  # M12
    return first * scale + tail


def core(m):
    # z in C_m. Equality z=sum_i x_i z y_i as matrices at level m+1.
    n = 4 ** m
    null = n * n
    root = list(range(null + 1))

    def find(i):
        while i != root[i]:
            root[i] = root[root[i]]
            i = root[i]
        return i

    def unite(i, j):
        a, b = find(i), find(j)
        if a != b:
            root[a] = b

    for row in range(4 * n):
        rr = u_perm(row, m + 1, True)
        need(u_perm(rr, m + 1, False) == row, "unit")
        for col in range(4 * n):
            cc = u_perm(col, m + 1, True)
            # Compare right-letter inclusion with conjugated leading-letter amplification.
            lhs = (row // 4) * n + col // 4 if row % 4 == col % 4 else null  # M13
            rhs = (rr % n) * n + cc % n if rr // n == cc // n else null  # M14
            unite(lhs, rhs)
    dim = len({find(i) for i in range(null + 1)}) - 1
    need(dim == 16, "M4-commutant")
    # A spanning basis of 16 independent solutions z=E_ab tensor I.
    # Compute t_0 V z U s_0 at level m-1 for all of them, then include it back.
    low = n // 4
    ub = [u_perm(i, m, False) for i in range(low)]
    for a, b in prod(range(4), repeat=2):
        def coeff(i, j):
            return int((i // low, j // low) == (a, b) and i % low == j % low)

        for i, j in prod(range(n), repeat=2):
            value = coeff(ub[i // 4], ub[j // 4]) if i % 4 == j % 4 else 0  # M15
            need(coeff(i, j) == value, "contraction")
            if coeff(i, j):
                need(find(i * n + j) != find(null), "nonzero-coeff")
    return dim


def dot(c, g):
    return ((c & g & 1) + ((c & g) >> 1)) % 2  # M16


def action(side, g, letter):
    if side == 0:
        return (g ^ letter) if letter < 4 else letter  # M17
    if letter == 6:
        return 6
    return letter ^ dot(1 + letter // 2, g)  # M18


def mat(n, fn):
    return [[fn(i, j) for j in range(n)] for i in range(n)]


def mul(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def inv(a):
    n = len(a)
    rows = [[Q(x) for x in row] + [Q(i == j) for j in range(n)] for i, row in enumerate(a)]
    for i in range(n):
        r = next(j for j in range(i, n) if rows[j][i])
        rows[i], rows[r] = rows[r], rows[i]
        aii = rows[i][i]
        rows[i] = [v * Q(aii.denominator, aii.numerator) for v in rows[i]]
        for j in range(n):
            if i != j:
                s = rows[j][i]
                rows[j] = [x - s * y for x, y in zip(rows[j], rows[i])]
    return [r[n:] for r in rows]


def bv(i, j):
    if i < 4 and j < 4:
        return (-1) ** dot(j, i)  # M19
    return int(i == j and i >= 4)


def bw(i, j):
    if i == 6:
        return int(j == 6)
    orbit, loc = divmod(i, 2)
    if j == 1 + orbit:
        return (-1) ** loc  # M20
    sums = (0, 4, 5)
    return int(j == sums[orbit])  # M21


def pg(side, g):
    return mat(7, lambda i, j: int(i == action(side, g, j)))


def twisted(side, path, other):
    w, a, b = path
    v, c, d = other
    g = (a % 2) + 2 * (b % 2)  # M22
    word = w + tuple(action(side, g, x) for x in v)  # M23
    return word, a + c, b + d  # M24


def split(side, path, d, i, j):
    w, a, b = path
    g = i % 2 + 2 * (j % 2)  # M25
    v = tuple(action(side, g, x) for x in w[d:])
    return (w[:d], i, j), (v, a - i, b - j)


def brauer():
    v, w = mat(7, bv), mat(7, bw)
    for g in range(4):
        need([dot(g, i) for i in range(4)] == [[0, 0, 0, 0], [0, 1, 0, 1],
                                                 [0, 0, 1, 1], [0, 1, 1, 0]][g], "character")
    c, d = mul(w, inv(v)), mul(v, inv(w))
    ident = mat(7, lambda i, j: int(i == j))
    need(mul(c, d) == mul(d, c) == ident, "KP3-4")
    sample = [Q(1, 2), 0, Q(1, 4), Q(-1, 4), Q(1, 4), Q(-1, 4), 0]
    need([r[0] for r in c] == sample, "C-column")
    need([r[4] for r in c] == [0, 0, 1, 1, 0, 0, 0], "C-trivial")
    for g in range(4):
        p, q = pg(0, g), pg(1, g)
        need(mul(c, p) == mul(q, c) and mul(d, q) == mul(p, d), "real-ghost-intertwiner")
    for side in (0, 1):
        generators = [((u,), 0, 0) for u in range(7)] + [((), 1, 0), ((), 0, 1)]
        for a, b, e in prod(generators, repeat=3):
            left = twisted(side, twisted(side, a, b), e)
            need(left == twisted(side, a, twisted(side, b, e)), "cube-assoc")
            for l in range(len(left[0]) + 1):
                for i, j in prod(range(left[1] + 1), range(left[2] + 1)):
                    pair = split(side, left, l, i, j)
                    need(twisted(side, *pair) == left, "split")
        for x in range(7):
            a, b = generators[-2:]
            sx = generators[x]
            for g, det in ((1, a), (2, b)):
                flipped = generators[action(side, g, x)]
                need(twisted(side, det, sx) == twisted(side, flipped, det), "edge-square")
            need(twisted(side, a, b) == twisted(side, b, a), "unit-square")
    # Two-blue path frames. Sum over intermediate ordered words by Fubini.
    for e, f, h, k in prod(range(7), repeat=4):
        val = sum(d[e][t] * c[t][h] for t in range(7))  # M26
        val *= sum(d[f][t] * c[t][k] for t in range(7))  # M27
        need(val == int((e, f) == (h, k)), "path-Gram")
        val = sum(c[e][t] * d[t][h] for t in range(7))
        val *= sum(c[f][t] * d[t][k] for t in range(7))
        need(val == int((e, f) == (h, k)), "path-resolution")
    for j in range(-5, 6):
        multiplier = Q(7) ** j
        state_count = Q(7) ** (-j)
        need(multiplier * state_count == 1 and (state_count.denominator == 1) == (j <= 0), "shift-sign")
    return sum(x != 0 for r in c for x in r), sum(x != 0 for r in d for x in r)


def compose(a, b):
    return tuple(a[i] for i in b)


def perm_order(p):
    ids = tuple(range(len(p)))
    q, count = p, 1
    while q != ids:
        q = compose(q, p)
        count += 1
    return count


def odd(n):
    while n % 2 == 0:
        n //= 2
    return n


def power(p, m):
    q = tuple(range(len(p)))
    for _ in range(m):
        q = compose(p, q)
    return q


def fixed_points():
    hist = []
    for size in (1, 3, 5):
        perms = list(itertools.permutations(range(size)))
        orders = {p: perm_order(p) for p in perms}
        good = 0
        for p, q in prod(perms, repeat=2):
            if compose(p, q) != compose(q, p):
                continue
            good += 1
            m = math.lcm(odd(orders[p]), odd(orders[q]))  # M28
            need(m % 2 == 1, "odd-m")
            pp, qq = power(p, m), power(q, m)
            for r in (pp, qq):
                need(odd(orders[r]) == 1, "2-primary")
            s = sum(pp[i] == qq[i] == i for i in range(size))
            need(s % 2 == 1, "odd-fixed")
            counts = []
            for side in (0, 1):
                n = 0
                for i, x in prod(range(size), range(7)):
                    a = (pp[i], action(side, m % 2, x))  # M29
                    b = (qq[i], action(side, 2 * (m % 2), x))  # M30
                    n += a == b == (i, x)
                counts.append(n)
            need(counts == [3 * s, s], "fixed-count")
        hist.append(good)
    need(hist == [1, 18, 840], "commuting-pairs")
    return tuple(hist)


def differential(w, exp):
    for i, axis in enumerate(w):
        shorter = w[:i] + w[i + 1:]  # M31
        step = list(exp)
        step[axis] += 1  # M32
        sign = (-1) ** i  # M33
        yield (shorter, tuple(step)), sign
        yield (shorter, exp), -sign  # M34


def koszul():
    all_dims = []
    for k in range(1, 5):
        zero = (0,) * k
        dims = []
        for j in range(k + 1):
            wedges = list(itertools.combinations(range(k), j))
            dims.append(len(wedges))
            for w in wedges:
                twice, aug = {}, {}
                for (u, a), coeff in differential(w, zero):
                    need(len(u) == j - 1 and a in [zero] + [tuple(int(z == y) for z in range(k))
                                                            for y in w if y not in u], "Koszul-support")
                    aug[u] = aug.get(u, 0) + coeff
                    for key, sub in differential(u, a):
                        twice[key] = twice.get(key, 0) + coeff * sub  # M35
                need(not any(twice.values()), "d-squared")
                need(not any(aug.values()), "tensor-with-F")
                if w:
                    top, c = next(differential(w, zero))
                    need(c == 1 and top[1][w[0]] == 1, "orientation")
        need(dims == [math.comb(k, j) for j in range(k + 1)] and dims[-1] == 1, "Tor")
        all_dims.append(tuple(dims))
    return all_dims


def mainmath():
    blocks, defects = section_two()
    dims = [core(n) for n in (2, 3)]
    mats = brauer()
    fixed = fixed_points()
    tor = koszul()
    return ("printed=8 flips=16 defects=%s block-squares=%d fold-bidegrees=16\n"
            "core-dimensions=%s matrix-nnz=%s commuting-state-pairs=%s\n"
            "Koszul-Tor-dimensions=%s\n" % (defects, blocks, dims, mats, fixed, tor))


# A tag identifies exactly one physical source line. Both old/new snippets contain math.
EDITS = [
    ("b, a", "a, b"), ("1 - a, 1 - b", "1 - b, 1 - a"), ("z ^ (j % 2)", "z"),
    ("1 - a, 1 - b", "1 - b, 1 - a"), ("1 - b, 1 - a", "b, a"), ("+ w)", "+ v)"),
    ("red[z]", "red[1 - z]"), ("blue[z]", "blue[1 - z]"), ("h(z, w[:2])", "w[:2]"),
    ("+ w[j:]", "+ w[:i]"), ("c - 1", "c + 1"), ("i + 1", "i + 2"),
    ("row % 4 == col % 4", "row % 4 != col % 4"), ("rr // n == cc // n", "rr // n != cc // n"),
    ("i % 4 == j % 4", "i % 4 != j % 4"), ("(c & g) >> 1", "(c & g) >> 0"),
    ("g ^ letter", "letter"), ("1 + letter // 2", "1"), ("** dot(j, i)", "** (1 + dot(j, i))"),
    ("** loc", "** (1 - loc)"), ("sums[orbit]", "sums[2 - orbit]"), ("2 * (b % 2)", "b % 2"),
    ("action(side, g, x)", "action(side, 0, x)"), ("b + d", "b + d + 1"),
    ("2 * (j % 2)", "(j % 2)"), ("c[t][h]", "c[t][(h + 1) % 7]"), ("c[t][k]", "c[t][(k + 1) % 7]"),
    ("math.lcm(odd(", "2 * math.lcm(odd("), ("m % 2, x", "0, x"), ("2 * (m % 2)", "m % 2"),
    ("w[i + 1:]", "w[i:]"), ("+= 1", "-= 1"), ("(-1) ** i", "1"), ("), -sign", "), sign"),
    ("+ coeff * sub", "+ coeff + sub"),
]


def safety(src):
    src.encode("ascii")
    need("\r" not in src and src.endswith("\n") and not src.startswith("#!"), "format")
    need(max(map(len, src.splitlines())) <= 115, "long-line")
    tree = ast.parse(src)
    need(not any(isinstance(x, (ast.Div, ast.Assert)) for x in ast.walk(tree)), "syntax")
    need(not any(type(x.value) is float for x in ast.walk(tree) if isinstance(x, ast.Constant)), "literal")


def mutate():
    src = Path(__file__).read_bytes().decode("ascii")
    safety(src)
    flags = [sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize]
    argv = [sys.executable] + ["-B"] * flags[0] + ["-S"] * flags[1] + ["-O"] * flags[2]
    mode = ",".join(str(int(x)) for x in flags)
    with tempfile.TemporaryDirectory() as folder:
        target = Path(folder, "trial.py")
        for i, (old, new) in enumerate(EDITS, 1):
            tag = "  # M%02d" % i
            lines = src.splitlines(True)
            ix = [j for j, line in enumerate(lines) if line.rstrip().endswith(tag)]
            need(len(ix) == 1, "ambiguous-line")
            j = ix[0]
            need(lines[j].count(old) == 1, "not-unique:" + tag)
            lines[j] = lines[j].replace(old, new)
            body = "".join(lines)
            compile(body, "mutant", "exec")
            target.write_bytes(body.encode("ascii"))
            run = subprocess.run(argv + [str(target), "--child", mode], capture_output=True)
            need(run.returncode == 73 and run.stdout.startswith(b"math:") and not run.stderr,
                 "survived-or-crashed:" + tag + ":" + str((run.returncode, run.stdout, run.stderr)))


if __name__ == "__main__":
    args = sys.argv[1:]
    if args[:1] == ["--child"]:
        observed = [sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize]
        if args[1:] != [",".join(str(int(v)) for v in observed)]:
            sys.exit(82)
        try:
            mainmath()
        except Fail as err:
            print("math:" + str(err))
            sys.exit(73)
    else:
        need(args in ([], ["--mutate"]), "usage")
        sys.stdout.write(mainmath())
        if args:
            mutate()
            print("physical-single-line-mathematical-mutants-killed=%d/%d" % (len(EDITS), len(EDITS)))
