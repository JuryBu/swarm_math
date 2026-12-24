"""Independent finite-field, polynomial, and affine-tree checks for the characteristic-2 order-8 family."""
import itertools
import pathlib
import subprocess
import sys
import tempfile


def test(ok, tag):
    if not ok:
        raise ValueError("AUDIT:" + tag)


# GF(8) arithmetic with modulus t^3 + t + 1 (binary 11).
def mul(a, b):
    out = 0
    while b:
        if b & 1:
            out ^= a  # C11
        a = (a << 1) ^ (11 if a & 4 else 0)  # C12
        b = b >> 1
    return out


def power(a, n):
    r = 1
    while n:
        if n & 1:
            r = mul(r, a)
        a = mul(a, a)
        n = n >> 1
    return r


def param(x, j):
    t = power(x, 4) ^ power(x, 2)  # C13
    return (t, power(t, 2), t ^ 1, 1, power(x, 2))[j]


def step(v, r, j):
    x, y, z = v
    b = param(x, j)
    q = mul(b, y) ^ power(z, 2)  # C14
    y1 = y ^ 1 ^ mul(power(b, 2 * r - 1), mul(power(x, 4), power(q, 4)))  # C15
    z1 = z ^ power(x, 2) ^ mul(power(b, r), mul(power(x, 2), power(q, 2)))  # C16
    return x ^ 1, y1, z1  # C17


def advance(v, r, j, n):
    for _ in range(n):
        v = step(v, r, j)
    return v


def closed(v, r, j):
    x, y, z = v
    b = param(x, j)
    return (x, y ^ power(b, 2 * r - 1), z ^ power(b, r))  # C18


def apply_aff(f, p):
    a, b, c, d, e, h = f
    x, y = p
    return ((a * x + b * y + e) % 2, (c * x + d * y + h) % 2)  # C19


def tree_probe():
    pts = list(itertools.product(range(2), repeat=2))
    count = 0
    for f in itertools.product(range(2), repeat=6):
        a, b, c, d, e, h = f
        if (a * d - b * c) % 2 != 1:
            continue
        g = [apply_aff(f, p) for p in pts]
        square = [g[pts.index(p)] for p in g]  # C20
        fourth = [square[pts.index(p)] for p in square]
        if square != pts and fourth == pts:
            lines = sum(((i * a + j * c) % 2, (i * b + j * d) % 2) == (i, j) for i, j in pts[1:])  # C21
            test(lines == 1, "unique-affine-neighbour")
            count += 1
    test(count == 6, "affine-count")


def rootmult(p):
    return (p & -p).bit_length() - 1  # C22


def pm(a, b):
    c = 0
    while b:
        if b & 1:
            c ^= a
        a = a << 1
        b = b >> 1
    return c


def pp(a, n):
    out = 1
    for _ in range(n):
        out = pm(out, a)
    return out


def poly_tests():
    for r in (1, 2, 3, 5):
        test(rootmult(pp(20, r)) == 2 * r and rootmult(pp(272, r)) == 4 * r, "scheme")
    q = 2
    t = pm(q, q) ^ q
    h = pm(q, pp(t, 2)) ^ pp(t, 3)  # C23
    test(h == pp(pm(q, t), 2), "AS-cancellation")
    test(pm(q, t) == 12, "AS-cubic")
    for m in (1, 2, 3, 7, 19):
        test((2 * m) % 2 == 0 and (pp(2, m)).bit_length() == m + 1, "degree")
    for a in range(2, 8):
        test(power(a, 7) == 1 and power(a, 3) != 0, "field")
    test(mul(2, 4) == 3, "field-modulus")
    test(step((2, 0, 0), 1, 4) == (3, 1, 4), "first-iterate")
    test(advance((2, 0, 0), 1, 4, 8) == (2, 1, 5), "illegal-parameter")
    for r in (1, 2, 3):
        for j in range(4):
            for v in ((2, 0, 0), (5, 4, 6), (0, 7, 1), (1, 0, 1), (4, 3, 7), (3, 4, 1)):
                x, y, z = v
                b = param(x, j)
                xp, yp, zp = step(v, r, j)
                qval = mul(b, y) ^ power(z, 2)
                test((mul(b, yp) ^ power(zp, 2)) == (qval ^ b ^ power(x, 4)), "q-update")
                test(advance(v, r, j, 4) == closed(v, r, j), "fourth")
                test(advance(v, r, j, 8) == v, "eighth")
    test(param(2, 0) == 2 and param(2, 1) == 4, "parameter-value")
    tree_probe()


def mutants():
    return [
        ("C11", "out ^= a", "out ^= 0"),
        ("C12", "11 if", "13 if"),
        ("C13", "power(x, 4) ^", "power(x, 2) ^"),
        ("C14", "power(z, 2)", "power(z, 3)"),
        ("C14", "mul(b, y)", "mul(b, z)"),
        ("C15", "power(b, 2 * r - 1)", "power(b, 2 * r)"),
        ("C15", "power(q, 4)", "power(q, 3)"),
        ("C15", "power(x, 4)", "power(x, 2)"),
        ("C16", "power(b, r)", "power(b, r + 1)"),
        ("C16", "power(q, 2)", "power(q, 4)"),
        ("C16", "z ^ power(x, 2)", "z ^ x"),
        ("C17", "x ^ 1", "x"),
        ("C18", "2 * r - 1", "2 * r"),
        ("C18", "power(b, r)", "power(b, r + 1)"),
        ("C19", "b * y + e", "b * y"),
        ("C20", "for p in g", "for p in pts"),
        ("C21", "pts[1:]", "pts"),
        ("C22", "- 1", "- 0"),
        ("C23", "pp(t, 3)", "pp(t, 2)"),
    ]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    poly_tests()
    if sys.argv[1:] == ["check"]:
        return
    src = pathlib.Path(__file__).read_bytes().decode("ascii").splitlines()
    ms = mutants()
    with tempfile.TemporaryDirectory() as tmp:
        for n, (tag, old, new) in enumerate(ms):
            indices = [i for i, line in enumerate(src) if line.endswith("# " + tag)]
            test(len(indices) == 1, "mutation-anchor-" + tag)
            i = indices[0]
            test(src[i].count(old) == 1, "mutation-pattern-" + tag)
            mut = src[:]
            mut[i] = mut[i].replace(old, new)
            p = pathlib.Path(tmp).joinpath("probe" + str(n) + ".py")
            p.write_bytes(bytes([10]).join(x.encode("ascii") for x in mut) + bytes([10]))
            cmd = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                cmd.append("-O")
            a = subprocess.run(cmd + [str(p), "check"], capture_output=True, timeout=45)
            test(a.returncode == 3 and a.stderr.startswith(b"AUDIT:"), "survived-" + str(n + 1) + "-" + tag)
    print(
        "PASS: ADAMUS_2612_39502_CHAR2_ORDER8 FOURTH_EIGHTH_OK "
        "AFFINE_UNIQUE_LINE_OK AS_CUBIC_AND_ROOT_LENGTHS_OK MUTATIONS=" + str(len(ms)) + "_KILLED"
    )


if __name__ == "__main__":
    try:
        main()
    except ValueError as err:
        sys.stderr.buffer.write(str(err).encode("ascii") + bytes([10]))
        sys.exit(3)
