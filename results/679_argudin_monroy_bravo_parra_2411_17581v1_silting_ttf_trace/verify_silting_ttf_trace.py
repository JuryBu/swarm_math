"""Finite stress checks for trace recovery and the split telescope. Not a proof over arbitrary rings."""
import ast
import itertools
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def ck(value, what):
    if not value:
        raise ValueError(what)


def span(xs):
    result = {0}
    for x in xs:
        result |= {a ^ x for a in result}
    return result


def prod(x, y):
    a, b, c = x & 1, (x >> 1) & 1, x >> 2
    d, e, f = y & 1, (y >> 1) & 1, y >> 2
    diag1 = a & d
    middle = (a & e) ^ (b & f)
    diag2 = c & f
    return diag1 | (middle << 1) | (diag2 << 2)


def slow(x, y):
    def unpack(z):
        return ((z % 2, (z >> 1) % 2), (0, z >> 2))
    u, v = unpack(x), unpack(y)
    w = [[sum(u[i][k] * v[k][j] for k in range(2)) % 2 for j in range(2)] for i in range(2)]
    return w[0][0] + 2 * w[0][1] + 4 * w[1][1]


def sig(x):
    # P = (e22 R)^3 + R, Q = R + R. Basis bits 0,1,2 are the three copies of e22.
    aa = (x & 1) << 1
    bb = (x & 2) << 1
    tail = x >> 3
    return aa ^ bb ^ (tail << 3)


def eval_at(coeff, x):
    y = prod(coeff[3], x >> 3)
    for j in range(3):
        if (x >> j) & 1:
            y ^= coeff[j]
    return y


def p_times(x, r):
    front = (x & 7) if (r & 4) else 0
    return front ^ (prod(x >> 3, r) << 3)


def left(xs):
    return span(prod(r, x) for r in range(8) for x in xs)


def dots(u, matrix, vbits):
    m = (1 << vbits) - 1
    res = 0
    while u:
        if u & 1:
            res ^= matrix & m
        matrix >>= vbits
        u >>= 1
    return res


def representations():
    count = 0
    falsepos = 0
    for u, v in itertools.product(range(3), repeat=2):
        for a in range(1 << (u * v)):
            count += 1
            # Pullback on Hom for (e22R)^3 -> R, the contractible R-summand cancels.
            pulled = {(dots(i, a, v), j, 0) for i in range(1 << u) for j in range(1 << v)}
            onto = len(pulled) == 1 << (3 * v)
            ck(onto == (v == 0), "silting class")
            bare = {(i, j) for i, j, z in pulled}
            bare_all = len(bare) == 1 << (2 * v)
            if bare_all and v:
                falsepos += 1
            for i in range(1 << u):
                out = dots(i, a, v)
                target = 0
                for j in range(v):
                    total = sum(((i >> k) & 1) * ((a >> (v * k + j)) & 1) for k in range(u))
                    target += (total % 2) << j
                ck(out == target, "right arrow action")
    ck(count == 31 and falsepos == 10, "module census")
    return count, falsepos


def algebra():
    rr = range(8)
    for x, y in itertools.product(rr, repeat=2):
        ck(prod(x, y) == slow(x, y), "ring table")
    ii = {prod(prod(r, 4), s) for r in rr for s in rr}
    ck(ii == {0, 2, 4, 6}, "two-sided trace")
    ck(left([2]) == {0, 2}, "small left ideal")
    ck(left([4]) == ii, "left not right span")
    ck(span(prod(a, b) for a in ii for b in left([2])) == {0}, "order sensitivity")
    ck(span(prod(b, a) for a in ii for b in left([2])) == {0, 2}, "reverse ideal product")
    ck(span(prod(a, b) for a in ii for b in ii) == ii, "idempotence")
    ker = [x for x in range(64) if sig(x) == 0]
    ck(ker == [0, 4], "kernel not image")
    ck({sig(x) for x in range(64)} == {i + 8 * z for i in ii for z in rr}, "presentation image")
    pi = span(p_times(x, i) for x in range(64) for i in ii)
    ck(pi == {x for x in range(64) if (x & 8) == 0}, "projective times ideal")
    fixed = {x & 7 for x in ker}
    ck(fixed == set(ker) and all((z & 7) in pi for z in range(64)), "contraction")
    # Check each map against its generator values and the right action, not just against kernel totals.
    traces = set()
    cs = list(itertools.product(sorted(ii), sorted(ii), sorted(ii), rr))
    for c in cs:
        ck(tuple(eval_at(c, x) for x in [1, 2, 4, 40]) == c, "dual generator values")
        for z in range(64):
            for r in [1, 2, 4]:
                ck(eval_at(c, p_times(z, r)) == prod(eval_at(c, z), r), "right linear")
        traces.update(eval_at(c, x) for x in ker)
    ck(span(traces) == ii, "kernel trace")
    # Compute the full simultaneous pushout kernel by Gaussian elimination on its presentation columns.
    pivots = {}
    for j, c in enumerate(cs):
        for x in (1, 2, 4, 8, 16, 32):
            col = eval_at(c, x) ^ (sig(x) << (3 + 6 * j))
            while col:
                k = col.bit_length() - 1
                if k not in pivots:
                    pivots[k] = col
                    break
                col ^= pivots[k]
    cz = span(x for x in pivots.values() if x < 8)
    ck(cz == ii and len(pivots) == 2562, "universal pushout")
    return len(cs), len(pivots)


def forward(n, x):
    k = n + 1
    kept = (x & ((1 << k) - 1)) << 1
    new = (x >> k) & 1
    return kept | new


def back(n, y):
    k = n + 1
    old = (y >> 1) & ((1 << k) - 1)
    extra = (y & 1) << (k + 1)
    return old | extra


def state(n, m, x):
    if m < n:
        for j in range(m, n):
            x = forward(j, x)
        return x
    x = back(m, forward(m, x))
    for j in reversed(range(n, m)):
        x = back(j, x)
    return x


def telescope():
    cases = 0
    defects = 0
    for m in range(6):
        for x in range(1 << (m + 3)):
            k = m + 1
            f = forward(m, x)
            h = back(m, f)
            ck(f == ((x % (1 << k)) * 2) + ((x >> k) % 2), "transition")
            ck(h == x % (1 << k) + (((x >> k) % 2) << (k + 1)), "backmap")
            if back(m, forward(m, h)) != h:
                defects += 1
            ck(back(m + 1, forward(m + 1, f)) == f, "eventual splitting")
            if x < 1 << k:
                ck(h == x, "fixed kernel")
            for n in range(10):
                w = state(n, m, x)
                ck(w == state(n, m + 1, f), "compatible coordinates")
            coords = [state(0, m, x)]
            for n in range(1, 10):
                here = state(n, m, x)
                prev = forward(n - 1, state(n - 1, m, x))
                coords.append(here ^ prev)
            ck(all(a == 0 for a in coords[m + 2:]), "finite support")
            total = coords[0]
            for n in range(1, 10):
                total = forward(n - 1, total) ^ coords[n]
            natural = x
            for j in range(m, 9):
                natural = forward(j, natural)
            ck(total == natural, "section")
            cases += 1
    ck(cases == 504 and defects == 252, "non-idempotent controls")
    return cases, defects


def ordinary():
    aa, bb = algebra()
    cc, dd = representations()
    ee, ff = telescope()
    print("triangular ring: 64 products; dual maps %d; pushout rank %d" % (aa, bb))
    print("quiver modules %d; bare-presentation false positives %d" % (cc, dd))
    print("telescope elements %d; non-idempotent contractions %d" % (ee, ff))


def mutate():
    source = Path(__file__).read_bytes()
    ck(source.isascii() and b"\r" not in source, "source encoding")
    ck(max(map(len, source.splitlines())) <= 115, "source width")
    tree = ast.parse(source)
    ck(not any(isinstance(n, (ast.Assert, ast.Div)) for n in ast.walk(tree)), "language gates")
    ck(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree)), "constants")
    # Unique executable-line substitutions only. Mutants must fail an explicit mathematical check.
    edits = [
        ("diag1 = a & d", "diag1 = b & d"),
        ("middle = (a & e) ^ (b & f)", "middle = (a & e) ^ (c & f)"),
        ("diag2 = c & f", "diag2 = c & d"),
        ("aa = (x & 1) << 1", "aa = (x & 1) << 2"),
        ("bb = (x & 2) << 1", "bb = (x & 2) >> 1"),
        ("tail = x >> 3", "tail = x >> 4"),
        ("return aa ^ bb ^ (tail << 3)", "return aa ^ bb ^ (tail << 2)"),
        ("y = prod(coeff[3], x >> 3)", "y = prod(x >> 3, coeff[3])"),
        ("y ^= coeff[j]", "y ^= coeff[(j + 1) % 3]"),
        ("front = (x & 7) if (r & 4) else 0", "front = (x & 7) if (r & 1) else 0"),
        ("return front ^ (prod(x >> 3, r) << 3)", "return front ^ (prod(r, x >> 3) << 3)"),
        ("return span(prod(r, x) for r in range(8) for x in xs)",
         "return span(prod(x, r) for r in range(8) for x in xs)"),
        ("res ^= matrix & m", "res ^= (matrix >> 1) & m"),
        ("matrix >>= vbits", "matrix >>= vbits + 1"),
        ("onto = len(pulled) == 1 << (3 * v)", "onto = len(pulled) == 1 << (2 * v)"),
        ("bare_all = len(bare) == 1 << (2 * v)", "bare_all = len(bare) == 1 << v"),
        ("col = eval_at(c, x) ^ (sig(x) << (3 + 6 * j))", "col = eval_at(c, x) ^ (sig(x) << (3 + j))"),
        ("cz = span(x for x in pivots.values() if x < 8)", "cz = span(x for x in pivots.values() if x < 4)"),
        ("kept = (x & ((1 << k) - 1)) << 1", "kept = (x & ((1 << k) - 1)) << 2"),
        ("new = (x >> k) & 1", "new = (x >> (k + 1)) & 1"),
        ("old = (y >> 1) & ((1 << k) - 1)", "old = (y >> 1) & (1 << k)"),
        ("extra = (y & 1) << (k + 1)", "extra = (y & 1) << k"),
        ("x = back(m, forward(m, x))", "x = forward(m, back(m, x))"),
        ("for j in reversed(range(n, m)):", "for j in range(n, m):"),
        ("coords.append(here ^ prev)", "coords.append(here)"),
        ("total = forward(n - 1, total) ^ coords[n]", "total = forward(n - 1, total ^ coords[n])"),
    ]
    flags = (["-B"] if sys.dont_write_bytecode else []) + (["-S"] if sys.flags.no_site else [])
    flags += ["-O"] * sys.flags.optimize
    env = dict(os.environ)
    env["VERIFY_FLAGS"] = "%d%d%d" % (sys.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    with tempfile.TemporaryDirectory() as tmp:
        for i, (a, b) in enumerate(edits):
            lines = source.decode("ascii").splitlines()
            found = [j for j, s in enumerate(lines) if s.strip() == a]
            ck(len(found) == 1, "unique mutation site")
            j = found[0]
            lines[j] = lines[j].replace(a, b)
            path = Path(tmp, "case%d.py" % i)
            path.write_bytes(("\n".join(lines) + "\n").encode("ascii"))
            proc = subprocess.run([sys.executable, *flags, str(path)], capture_output=True, env=env)
            ck(proc.returncode == 23 and proc.stdout.startswith(b"math check: ") and not proc.stderr,
               "survived or invalid: %s" % a)
    print("physical mathematical line mutations: %d/%d detected" % (len(edits), len(edits)))


if __name__ == "__main__":
    expected = os.environ.get("VERIFY_FLAGS")
    actual = "%d%d%d" % (sys.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    if expected is not None and expected != actual:
        sys.exit(94)
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        else:
            ordinary()
    except ValueError as err:
        print("math check: %s" % err)
        sys.exit(23)
