import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def ck(v, label):
    if not v:
        raise SystemExit("CHECK " + label)


def tr(rows):
    return [list(c) for c in zip(*rows)]


def mv(a, x):
    return [sum(u * v for u, v in zip(row, x)) for row in a]


def det(a):
    if not a:
        return 1
    total = 0
    for j, val in enumerate(a[0]):
        minor = [row[:j] + row[j + 1:] for row in a[1:]]
        total += (1 - 2 * (j % 2)) * val * det(minor)
    return total


def pencil(m, r, k):
    a = [[1 + int(i == j and j < r - 1) for j in range(m)] for i in range(m)]
    p = [1] * m
    x = [p]
    y = [[0] * m]
    for i in range(m - 1):
        v = [int(j == i) - int(j == m - 1) for j in range(m)]
        if i < r - 1:
            z = [h + 2 * int(i < k - 1) for h in v]
            x.append(z)
            y.append([(i + 1) * b for b in mv(a, z)])
        else:
            x.append(v)
            y.append([int(j == i) for j in range(m)])
    base = tr(x)
    scale = abs(det(base))
    ck(scale == m, "basis")
    out = []
    for row in tr(y):
        coeff = []
        for j in range(m):
            tmp = [s[:] for s in base]
            tmp[j] = row[:]
            coeff.append(det(tmp) * (1 if det(base) > 0 else -1))
        out.append(coeff)
    return a, out, x


def check_signed_counterexample():
    a = [[1 + int(i == 0 and j == 0) for j in range(4)] for i in range(4)]
    w = [0, 1, -1, 0]
    wta = [sum(w[i] * a[i][j] for i in range(4)) for j in range(4)]
    ck(wta == [0, 0, 0, 0], "signed-left-null")
    coeffs = [
        [0, 1, -1, 0],
        [1, 1, 1, 1],
        [1, 0, 0, 0],
        [0, 0, 0, 1],
    ]
    ck(abs(det(coeffs)) == 2, "signed-h1")


def check_math():
    for m, r in [(3, 1), (4, 2), (5, 3)]:
        for k in range(1, r + 1):
            a, d, x = pencil(m, r, k)
            ck(sum(map(sum, a)) == m * m + r - 1, "fixture")
            beta = 1 + max(abs(t) for row in d for t in row)
            ck(all(beta * a[i][j] + d[i][j] > 0 for i in range(m) for j in range(m)), "Bpositive")
            ck(mv(d, [1] * m) == [0] * m, "baseline")
            size = 0
            for t in range(r):
                z = x[t]
                ck(mv(d, z) == [m * t * q for q in mv(a, z)], "root")
                ck(all(q > 0 for q in z) or min(z) < 0 < max(z), "boundary")
                size += int(min(z) > 0)
            ck(size == k, "simplex")
            leading = None
            for t in range(-2, m * r + 2):
                g = math.prod(t - m * j for j in range(r))
                mat = [[d[i][j] - t * a[i][j] for j in range(m)] for i in range(m)]
                h = det(mat)
                if leading is None:
                    leading, rem = divmod(h, g)
                    ck(rem == 0 and leading != 0, "leading")
                ck(h == g * leading, "pencil-polynomial")
    check_signed_counterexample()


def changes():
    return [
        ("1 + int(i == j and", " j < r - 1)", "2 + int(i == j and j < r - 1)", "fixture"),
        ("int(j == i) - int", "(j == m - 1)", "int(j == i) + int(j == m - 1)", "basis"),
        ("h + 2 * int(i", " < k - 1)", "h + 0 * int(i < k - 1)", "simplex"),
        ("(i + 1) * b for", " b in mv", "(i + 2) * b for b in mv", "root"),
        ("y.append([int(j == i)", " for j in range(m)])", "y.append([1 for j in range(m)])", "pencil"),
        ("coeff.append(det(tmp)", " * (1 if", "coeff.append(-det(tmp) * (1 if", "root"),
        ("(1 - 2 * (j % 2))", " * val", "(1 + 2 * (j % 2)) * val", "baseline"),
        ("beta = 1 + max", "(abs(t)", "beta = 0 * max(abs(t)", "Bpositive"),
        ("w = [0, 1, -1,", " 0]", "w = [1, 1, -1, 0]", "signed-left-null"),
        ("ck(abs(det(coeffs))", " == 2,", "ck(abs(det(coeffs)) == 4,", "signed-h1"),
    ]


def run_mutations():
    src = Path(__file__).read_bytes()
    ck(src.isascii() and src.endswith(bytes([10])) and 13 not in src, "physical-format")
    ck(max(map(len, src.splitlines())) <= 115, "width")
    ck(all(bytes([i]) not in src for i in [47, 92]), "forbidden-char")
    ck(bytes([42, 42]) not in src, "double-star")
    code = src.decode("ascii")
    total = 0
    with tempfile.TemporaryDirectory() as tmp:
        dest = os.path.join(tmp, "test_mutant.py")
        for a, b, replacement, tag in changes():
            anchor = a + b
            ck(code.count(anchor) == 1, "unique-anchor:" + anchor)
            with open(dest, "wb") as fh:
                fh.write(code.replace(anchor, replacement).encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [dest, "probe"]
            proc = subprocess.run(args, capture_output=True)
            err = proc.stderr.decode("ascii").strip()
            ck(proc.returncode == 1 and err.startswith("CHECK "), "survivor:" + anchor + ":" + err)
            ck(err[6:] in ("pencil-polynomial", "leading") if tag == "pencil" else err == "CHECK " + tag,
               "unexpected:" + anchor + ":" + err)
            total += 1
    return total


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    check_math()
    if len(sys.argv) > 1 and sys.argv[1] == "probe":
        return
    print("VEGA_COSO_2612_04119_VERIFIED PENCILS=6 MUTANTS_KILLED=" + str(run_mutations()))


if __name__ == "__main__":
    main()
