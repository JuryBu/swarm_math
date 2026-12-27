from __future__ import annotations

import ast
import itertools
import os
import subprocess
import sys
import tempfile
from pathlib import Path


def ck(ok, label):
    if not ok:
        raise RuntimeError("math: " + label)


def blank(n):
    return [[0] * n for _ in range(n)]


def diag(ds):
    a = blank(len(ds))
    for i, d in enumerate(ds):
        a[i][i] = d
    return a


def sc(a, c):
    return [[c * x for x in row] for row in a]


def add(a, b):
    return [[x + y for x, y in zip(r, s)] for r, s in zip(a, b)]


def mm(a, b):
    out = blank(len(a))
    for i, row in enumerate(a):
        for j, e in enumerate(row):
            if e:
                for k, f in enumerate(b[j]):
                    if f:
                        out[i][k] += e * f
    return out


def eye(n):
    return diag([1] * n)


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def power(a, n):
    ans = eye(len(a))
    for _ in range(n):
        ans = mm(ans, a)
    return ans


def orbit_matrices(a, b, c):
    x, y = blank(8), blank(8)
    for i in (0, 2, 4, 6):
        x[i + 1][i] = 1
        x[i][i + 1] = a
    y[2][0] = 1
    y[4][1] = 1
    y[0][2] = b
    y[6][3] = 1
    y[1][4] = b
    y[0][5] = c
    y[7][5] = -1
    y[3][6] = b
    y[2][7] = c
    y[5][7] = -b
    g = diag([1, -1, -1, 1, 1, -1, -1, 1])
    h = diag([1, 1, -1, -1, -1, -1, 1, 1])
    return x, y, g, h


def verify_rep(x, y, g, h, a, b, c):
    n = len(x)
    unit = eye(n)
    ck(power(g, 2) == unit and power(h, 2) == unit and mm(g, h) == mm(h, g), "weight involutions")
    for op in (x, y):
        ck(mm(g, op) == sc(mm(op, g), -1), "pivot anticommutation")
    ck(mm(h, x) == mm(x, h) and mm(h, y) == sc(mm(y, h), -1), "second group sign")
    ck(power(x, 2) == sc(unit, a) and power(y, 2) == sc(unit, b), "quadratic relations")
    ck(add(power(mm(x, y), 2), power(mm(y, x), 2)) == sc(unit, c), "quartic relation")


def odd_certificate(x, y, a, b, c):
    if a:
        return x, 2, a
    if b:
        return y, 2, b
    return add(x, y), 4, c


def test_parameters():
    grid = (-3, 0, 2)
    for a, b, c in itertools.product(grid, repeat=3):
        x, y, g, h = orbit_matrices(a, b, c)
        verify_rep(x, y, g, h, a, b, c)
        ck(trace(g) == 0, "projective balance")
        if a or b or c:
            op, k, scalar = odd_certificate(x, y, a, b, c)
            ck(scalar != 0 and power(op, k) == sc(eye(8), scalar), "invertible odd witness")
            ck(mm(g, op) == sc(mm(op, g), -1), "witness exchanges signs")


WORDS = ("", "x", "y", "xy", "yx", "xyx", "yxy", "xyxy")


def step(v, c):
    return v ^ (1 if c == "x" else 3)


def end(v, w):
    for c in reversed(w):
        v = step(v, c)
    return v


def normalize(w):
    if "xx" in w or "yy" in w or len(w) > 4:
        return None
    if w == "yxyx":
        return -1, "xyxy"
    return 1, w


def mul(p, q):
    v, left = p
    u, right = q
    if end(u, right) != v:
        return None
    t = normalize(left + right)
    return None if t is None else (t[0], (u, t[1]))


def sign(v):
    return 1 if v % 2 == 0 else -1


def test_paths():
    basis = list(itertools.product(range(4), WORDS))
    ck(len(set(basis)) == 32, "basis size")
    gram = blank(32)
    x, y, g, h = orbit_matrices(0, 0, 0)
    for w in range(4):
        for j, s in enumerate(WORDS):
            v = end(w, s)
            ck(g[j][j] * sign(w) == sign(v), "path character on g1")
            ck(h[j][j] * (-1) ** (w >> 1) == (-1) ** (v >> 1), "path character on g2")
            for c, m in (("x", x), ("y", y)):
                t = mul((v, c), (w, s))
                col = [0] * 8
                if t is not None:
                    col[WORDS.index(t[1][1])] = t[0]
                ck(col == [row[j] for row in m], "path regular representation")
        loops = [s for s in WORDS if end(w, s) == w]
        ck(loops == ["", "xyxy"], "endomorphism corner basis")
        ck(mul((w, "xyxy"), (w, "xyxy")) is None, "corner radical square zero")
    for i, p in enumerate(basis):
        for j, q in enumerate(basis):
            t = mul(p, q)
            if t is not None and t[1][1] == "xyxy":
                gram[i][j] = t[0]
    ck(all(sum(abs(v) for v in r) == 1 for r in gram), "Frobenius left complements")
    ck(all(sum(abs(v) for v in r) == 1 for r in zip(*gram)), "Frobenius right complements")
    for i, (vi, _) in enumerate(basis):
        for j, (vj, _) in enumerate(basis):
            ck(sign(vj) * gram[i][j] == sign(vi) * gram[j][i], "signed symmetric pairing")
    for n in range(5, 9):
        for letters in itertools.product("xy", repeat=n):
            ck(normalize("".join(letters)) is None, "all longer paths vanish")


def make_walk(start, labels):
    vs = [start]
    for c in labels:
        vs.append(step(vs[-1], c))
    return vs


def allowed(dirs, cyclic=False):
    if not dirs:
        return not cyclic
    run = tuple(dirs) * (4 if cyclic else 1)
    for i in range(len(run) - 3):
        if len(set(run[i:i + 4])) == 1:
            return False
    return True


def geom(start, dirs, r=1, cycle=False, twist=2):
    l = len(dirs)
    labels = ("xy" * l)[:l]
    vs = make_walk(start, labels)
    if cycle:
        ck(l > 0 and vs[-1] == vs[0] and allowed(dirs, True), "band feasibility")
        vs = vs[:-1]
    else:
        ck(allowed(dirs), "string feasibility")
    n = r * len(vs)
    x, y = blank(n), blank(n)
    for j, (c, direct) in enumerate(zip(labels, dirs)):
        u, v = j, (j + 1) % len(vs)
        if not direct:
            u, v = v, u
        m = x if c == "x" else y
        for k in range(r):
            factor = twist if cycle and j == l - 1 else 1
            m[v * r + k][u * r + k] = factor
            if cycle and j == l - 1 and k:
                m[v * r + k - 1][u * r + k] = 1
    g = diag([sign(v) for v in vs for _ in range(r)])
    h = diag([(-1) ** (v >> 1) for v in vs for _ in range(r)])
    return x, y, g, h


def samples():
    for start in range(4):
        for n in (1, 2, 3, 4, 6, 8, 10, 12, 17):
            dirs = [int(i % 4 != 3) for i in range(n - 1)]
            x, y, g, h = geom(start, dirs)
            verify_rep(x, y, g, h, 0, 0, 0)
            ck(power(mm(x, y), 2) == blank(n) and power(mm(y, x), 2) == blank(n), "string quotient")
            ck(trace(g) == (sign(start) if n % 2 else 0), "string trace")
            if n >= 4:
                ck(any(any(row) for row in mm(x, mm(y, x))), "length-three survived")
        for r in (1, 2, 3):
            for twist in (-3, 2):
                x, y, g, h = geom(start, (1, 0, 1, 0), r, True, twist)
                verify_rep(x, y, g, h, 0, 0, 0)
                ck(len(g) == 4 * r and trace(g) == 0, "band dimension and trace")
                block = [row[0:r] for row in y[3 * r:4 * r]]
                target = [[twist if i == j else int(j == i + 1) for j in range(r)] for i in range(r)]
                ck(block == target, "Jordan gluing")
                nil = add(block, sc(eye(r), -twist))
                ck(power(nil, r) == blank(r) and power(nil, r - 1) != blank(r), "single Jordan block")
    ck(allowed((1, 1, 1)) and not allowed((1, 1, 1, 1)), "string cutoffs")
    ck(not allowed((1, 1, 0, 1, 1), True), "seam cutoff")
    ck(allowed((0, 1, 0, 1), True), "alternating cyclic orientation")


def walk_census():
    strings, closed = 0, 0
    for n in range(13):
        for dirs in itertools.product((0, 1), repeat=n):
            if not allowed(dirs):
                continue
            for start, first in itertools.product(range(4), ("x", "y")):
                if n == 0 and first == "y":
                    continue
                labels = ((first + ("y" if first == "x" else "x")) * n)[:n]
                vs = make_walk(start, labels)
                signs = [sign(v) for v in vs]
                ck(sum(signs) == (sign(start) if n % 2 == 0 else 0), "walk positions")
                strings += 1
                if n and vs[0] == vs[-1] and allowed(dirs, True):
                    ck(sum(signs[:-1]) == 0 and n % 2 == 0, "closed-word parity")
                    closed += 1
    return strings, closed


def insert_blocks(cells):
    k = len(cells[0][0])
    out = blank(len(cells) * k)
    for i, row in enumerate(cells):
        for j, m in enumerate(row):
            for v, r in enumerate(m):
                out[i * k + v][j * k:j * k + k] = r
    return out


def root_fibres():
    # Left multiplication by t on Z[t] modulo the twelfth cyclotomic polynomial t^4 - t^2 + 1.
    t = [[0, 0, 0, -1], [1, 0, 0, 0], [0, 1, 0, 1], [0, 0, 1, 0]]
    one, zero = eye(4), blank(4)
    ck(power(t, 12) == one and power(t, 6) == sc(one, -1), "cyclotomic period")
    for i, j, l1, l2, l3 in [(0, 0, 2, 3, 4), (1, 1, 1, -2, 3), (1, 0, 2, 0, 1),
                              (0, 1, 0, -3, 0), (1, 0, 2, 3, 4), (1, 0, 0, 0, 2)]:
        u, v = power(t, 2 * i), power(t, 3 * j)
        u2, v2 = power(u, 2), power(v, 2)
        a = sc(add(one, sc(u2, -1)), l1)
        b = sc(add(one, sc(v2, -1)), l2)
        c = sc(add(one, sc(mm(u2, v2), -1)), l3)
        c = add(c, sc(mm(add(one, v2), add(one, sc(u2, -1))), -2 * l1 * l2))
        base_x, base_y, sg, sh = orbit_matrices(0, 0, 0)
        _, aa_y, _, _ = orbit_matrices(0, 1, 0)
        _, cc_y, _, _ = orbit_matrices(0, 0, 1)
        aa_x = orbit_matrices(1, 0, 0)[0]
        ax = add(aa_x, sc(base_x, -1))
        by = add(aa_y, sc(base_y, -1))
        cy = add(cc_y, sc(base_y, -1))
        x = insert_blocks([[add(sc(one, base_x[p][q]), sc(a, ax[p][q]))
                            for q in range(8)] for p in range(8)])
        y = insert_blocks([[add(sc(one, base_y[p][q]), add(sc(b, by[p][q]), sc(c, cy[p][q])))
                            for q in range(8)] for p in range(8)])
        g = insert_blocks([[sc(u, sg[p][q]) for q in range(8)] for p in range(8)])
        h = insert_blocks([[sc(v, sh[p][q]) for q in range(8)] for p in range(8)])
        unit = eye(32)
        g2, h2 = power(g, 2), power(h, 2)
        ck(power(g, 6) == unit and power(h, 4) == unit and mm(g, h) == mm(h, g), "group orders")
        ck(power(x, 2) == sc(add(unit, sc(g2, -1)), l1), "original first square")
        ck(power(y, 2) == sc(add(unit, sc(h2, -1)), l2), "original second square")
        quartic = add(power(mm(x, y), 2), power(mm(y, x), 2))
        target = add(sc(add(unit, sc(mm(g2, h2), -1)), l3),
                     sc(mm(add(unit, h2), add(unit, sc(g2, -1))), -2 * l1 * l2))
        ck(quartic == target, "original deformed quartic")
        omega = power(g, 3)
        ck(power(omega, 2) == unit and trace(omega) == 0, "actual spherical pivot")
        ck(mm(g, x) == sc(mm(x, g), -1) and mm(g, y) == sc(mm(y, g), -1), "g1 signs")
        ck(mm(h, x) == mm(x, h) and mm(h, y) == sc(mm(y, h), -1), "g2 signs")
        ck(mm(omega, x) == sc(mm(x, omega), -1) and mm(omega, y) == sc(mm(y, omega), -1), "pivot signs")
        if a == zero and b == zero and c != zero:
            ck(power(add(x, y), 4) == target and target != blank(32), "pure quartic fibre")


def run():
    root_fibres()
    test_parameters()
    test_paths()
    samples()
    return walk_census()


# Negative controls mutate computations, not expected answers.
CONTROLS = (
    ("add(one, sc(u2, -1))), -2 * l1 * l2))", "add(one, sc(u2, -1))), 2 * l1 * l2))"),
    ("omega = power(g, 3)", "omega = power(g, 2)"),
    ("return x, 2, a", "return x, 3, a"),
    ("x[i + 1][i] = 1", "x[i + 1][i] = 0"),
    ("x[i][i + 1] = a", "x[i][i + 1] = -a"),
    ("y[2][0] = 1", "y[2][0] = -1"),
    ("y[4][1] = 1", "y[4][1] = 0"),
    ("y[0][2] = b", "y[0][2] = -b"),
    ("y[6][3] = 1", "y[6][3] = 0"),
    ("y[1][4] = b", "y[1][4] = -b"),
    ("y[0][5] = c", "y[0][5] = 0"),
    ("y[7][5] = -1", "y[7][5] = 1"),
    ("y[3][6] = b", "y[3][6] = -b"),
    ("y[2][7] = c", "y[2][7] = -c"),
    ("y[5][7] = -b", "y[5][7] = b"),
    ("return x, 2, a", "return y, 2, a"),
    ("return y, 2, b", "return x, 2, b"),
    ("return add(x, y), 4, c", "return add(x, y), 2, c"),
    ('return -1, "xyxy"', 'return 1, "xyxy"'),
    ('len(w) > 4', 'len(w) > 3'),
    ('(1 if c == "x" else 3)', '(2 if c == "x" else 3)'),
    ('if end(u, right) != v:', 'if u != v:'),
    ('normalize(left + right)', 'normalize(right + left)'),
    ('if v % 2 == 0 else -1', 'if v % 2 == 0 else 1'),
    ('g = diag([1, -1, -1, 1, 1, -1, -1, 1])', 'g = diag([1, -1, -1, -1, 1, -1, -1, 1])'),
    ('h = diag([1, 1, -1, -1, -1, -1, 1, 1])', 'h = diag([1, 1, -1, -1, -1, 1, 1, 1])'),
    ('return sum(a[i][i] for i in range(len(a)))', 'return sum(row[0] for row in a)'),
    ('m = x if c == "x" else y', 'm = y if c == "x" else x'),
    ('vs = vs[:-1]', 'vs = vs[:]'),
    ('m[v * r + k - 1][u * r + k] = 1', 'm[v * r + k - 1][u * r + k] = 0'),
    ('factor = twist if cycle and j == l - 1 else 1', 'factor = 1'),
    ('run = tuple(dirs) * (4 if cyclic else 1)', 'run = tuple(dirs)'),
)


def physical(source):
    prefix, sep, tail = source.partition("# Negative controls")
    ck(bool(sep), "control source separator")
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(CONTROLS):
            ck(prefix.count(old) == 1, "replacement unique: " + old)
            changed = prefix.replace(old, new, 1) + sep + tail
            name = os.path.join(tmp, "mutant_%02d.py" % i)
            Path(name).write_bytes(changed.encode("ascii"))
            cmd = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                cmd.append("-O")
            proc = subprocess.run(cmd + [name, "--single"], capture_output=True, check=False)
            ck(proc.returncode != 0 and b"RuntimeError: math: " in proc.stderr, "undetected: " + old)
    return len(CONTROLS)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    census = run()
    if sys.argv[1:] == ["--single"]:
        return
    raw = Path(__file__).read_bytes()
    ck(b"\r" not in raw and max(map(len, raw.splitlines())) <= 115, "ASCII LF width")
    src = raw.decode("ascii")
    tree = ast.parse(src, feature_version=(3, 9))
    ck(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)), "forbidden syntax")
    ck(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree)), "float")
    count = physical(src)
    print("PASS: 27 algebra fibres + 6 cyclotomic lifts; 32-path pairing; strings=%d closed=%d; mutants=%d/%d" %
          (census[0], census[1], count, count))


if __name__ == "__main__":
    main()
