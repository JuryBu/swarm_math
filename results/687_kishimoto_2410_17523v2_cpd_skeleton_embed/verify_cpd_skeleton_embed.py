"""Offline exact verification for equivariant diagonal Thom class on CP^d (d = 2^k - 1)."""
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def geom(d):
    r = d // 2
    rad = 2 * r
    dimprod = 2 * rad
    deg = 2 * d
    comparison = deg > dimprod
    target = 2 * d
    antipodal = (-1) ** target
    metastable = 2 * target >= 3 * (d + 1)
    return r, rad, dimprod, deg, comparison, target, antipodal, metastable


def coeff(d, cap):
    out = {}
    for i in range(d + 1):
        if i > cap:
            continue
        j = d - i
        a = math.comb(d + 1, i)
        if j > 0:
            a %= 2
        if a != 0:
            out[(i, j)] = a
    return out


def odd_indices(m):
    p = {0}
    step = 1
    while m:
        if m & 1:
            p = p | {i + step for i in p}
        m //= 2
        step *= 2
    return p


def star(a, b):
    return (b, a)


def check():
    def test(v):
        if not v:
            raise ValueError("regression")

    for d in range(1, 128):
        r, s, p, n, cmp_ok, t, ap, ms = geom(d)
        test(0 <= r <= d and 2 * r <= d < 2 * (r + 1))
        test(s == d - (d % 2) and p == 2 * s and n == d + d)
        test(cmp_ok == (d % 2 == 1) and t == 2 * d and ap == 1 and ms == (d >= 3))
        oi = odd_indices(d + 1)
        for cap in (0, r, d):
            expect = {(i, d - i): 1 for i in range(min(cap, d - 1) + 1) if i in oi}
            if cap >= d:
                expect[(d, 0)] = d + 1
            test(coeff(d, cap) == expect)
        if d % 2:
            pure = coeff(d, r) == {(0, d): 1}
            test(pure == (((d + 1) & d) == 0))
    for a, b in itertools.product(range(8), repeat=2):
        test(star(a, b) == (b, a))
        test((star(a, b) == (a, b)) == (a == b))
    faces = list(itertools.product(range(1, 8), repeat=2))

    def le(x, y):
        return x != y and all((a & b) == a for a, b in zip(x, y))

    for x, y in itertools.product(faces, repeat=2):
        if le(x, y):
            swapped = {star(*x), star(*y)}
            test((swapped == {x, y}) == (x[0] == x[1] and y[0] == y[1]))
    print("PASS d=1..127; integral/free coefficient, sign, range, flag audits")


MUT = [
    ("r = d // 2", "r = (d + 1) // 2"),
    ("rad = 2 * r", "rad = r"),
    ("dimprod = 2 * rad", "dimprod = rad + 1"),
    ("deg = 2 * d", "deg = 2 * d - 1"),
    ("comparison = deg > dimprod", "comparison = deg >= dimprod"),
    ("target = 2 * d", "target = 2 * d + 1"),
    ("antipodal = (-1) ** target", "antipodal = (-1) ** d"),
    ("metastable = 2 * target >= 3 * (d + 1)", "metastable = 2 * target > 3 * (d + 1)"),
    ("for i in range(d + 1):", "for i in range(d):"),
    ("for i in range(d + 1):", "for i in range(1, d + 1):"),
    ("if i > cap:", "if i >= cap:"),
    ("if i > cap:", "if i < cap:"),
    ("j = d - i", "j = d - i + 1"),
    ("a = math.comb(d + 1, i)", "a = math.comb(d, i)"),
    ("a = math.comb(d + 1, i)", "a = math.comb(d + 2, i)"),
    ("if j > 0:", "if j >= 0:"),
    ("if j > 0:", "if j > 1:"),
    ("a %= 2", "a %= 3"),
    ("a %= 2", "a = abs(a)"),
    ("if a != 0:", "if a == 0:"),
    ("out[(i, j)] = a", "out[(j, i)] = a"),
    ("p = {0}", "p = {1}"),
    ("step = 1", "step = 2"),
    ("if m & 1:", "if not (m & 1):"),
    ("p = p | {i + step for i in p}", "p = {i + step for i in p}"),
    ("m //= 2", "m //= 3"),
    ("step *= 2", "step *= 3"),
    ("return (b, a)", "return (a, b)"),
]


def mutations():
    src = pathlib.Path(__file__).read_text(encoding="utf-8")
    prod, sep, oracle = src.partition("\ndef check():")
    with tempfile.TemporaryDirectory(prefix="cpd_mut_") as td:
        opts = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])

        def child(txt, name):
            fn = pathlib.Path(td, name + ".py")
            fn.write_bytes(txt.encode("utf-8"))
            return subprocess.run(opts + [str(fn)], capture_output=True, text=True)

        baseline = child(src, "original")
        if baseline.returncode != 0 or baseline.stderr:
            raise RuntimeError("baseline failed")
        for i, (old, new) in enumerate(MUT):
            if prod.count(old) != 1:
                raise ValueError("ambiguous edit " + str(i))
            mut = prod.replace(old, new, 1) + sep + oracle
            if sum(x != y for x, y in zip(src.splitlines(), mut.splitlines())) != 1:
                raise ValueError("not one line " + str(i))
            res = child(mut, "mut%02d" % i)
            if res.returncode == 0 or "ValueError: regression" not in res.stderr:
                raise ValueError("survivor or nonsemantic rejection " + str(i))
    print(baseline.stdout.strip())
    print(str(len(MUT)) + "/" + str(len(MUT)) + " single-line physical mutants semantically rejected")


if __name__ == "__main__":
    if sys.argv[1:] == ["--mutate"]:
        mutations()
    elif not sys.argv[1:]:
        check()
    else:
        raise SystemExit("use no args or --mutate")
