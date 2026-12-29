"""Exact finite tests for positive contraction defects and escaped columns."""
import hashlib
import itertools
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as F


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Refuted(Exception):
    pass


def demand(condition):
    if not condition:
        raise Refuted()


def mean_certificate(t, a, b):
    # Compare the two sides after clearing the denominator and the root.
    n = len(t)  # alt: n = len(t) + 1
    xsum = sum(k ** b for k in t)  # alt: xsum = sum(k ** (b + 1) for k in t)
    energy = sum(k ** a for k in t)  # alt: energy = sum(k ** (a - 1) for k in t)
    lower = xsum ** a  # alt: lower = xsum ** b
    factor = n ** (a - b)  # alt: factor = n ** a
    upper = factor * energy ** b  # alt: upper = factor + energy ** b
    return lower, upper


def padded_ones(n, a, b):
    # On the constant input, the padded output-to-input mass ratio is 2 - n**(1-p).
    # Compare the deficiency of the original column with one, in integral powers.
    head_num = n ** b  # alt: head_num = n ** a
    head_den = n ** a  # alt: head_den = (n - 1) ** a
    return head_num, head_den


def diag_budget(weights, den, j, degree, x):
    # Scale all energies by den**degree.
    unit = den ** degree  # alt: unit = den ** (degree - 1)
    coeff = unit - weights[j] ** degree  # alt: coeff = unit + weights[j] ** degree
    source = unit * sum(abs(k) ** degree for k in x)  # alt: source = unit * sum(abs(k) for k in x)
    head = sum(abs(k * w) ** degree for k, w in zip(x, weights))  # alt: head = 0
    tail = coeff * abs(x[j]) ** degree  # alt: tail = coeff * abs(x[j])
    return coeff, source, head, tail


def moved_row(a, j, c, m, n):
    head = a[:m]  # alt: head = a[:max(0, m - 1)]
    added = [c if k == j else 0 for k in range(n)]  # alt: added = [c if k != j else 0 for k in range(n)]
    suffix = [[0] * n for _ in range(n - m - 1)]  # alt: suffix = [[0] * n for _ in range(n - m)]
    return head + [added] + suffix


def transpose(a):
    return [list(t) for t in zip(*a)]  # alt: return [list(t) for t in a]


def apply(a, x):
    return [sum(c * z for c, z in zip(row, x)) for row in a]  # alt: return [sum(row) for row in a]


def dual_euler(v, w, a, b, degree):
    # Markov-type positive matrix with normalized input v and dual witness w.
    primal = apply(a, v)  # alt: primal = apply(a, w)
    dinput = [z ** (degree - 1) for z in v]  # alt: dinput = [z ** degree for z in v]
    doutput = [z ** (degree - 1) for z in w]  # alt: doutput = [z ** (degree + 1) for z in w]
    dual = apply(transpose(a), doutput)  # alt: dual = apply(a, doutput)
    return primal, [b * z for z in w], dual, [b * z for z in dinput]


def geometric(s, t, degree):
    # Exact numerator for the bilateral-shift example at the ratio s:t.
    scale = 2 ** degree  # alt: scale = 2 ** (degree - 1)
    numerator = scale * (t ** degree + s ** degree)  # alt: numerator = scale * (t ** degree - s ** degree)
    cross = 2 * (s + t) ** degree  # alt: cross = 2 * (t - s) ** degree
    bottom = scale * (t ** degree - s ** degree)  # alt: bottom = scale * (t ** degree + s ** degree)
    return F(numerator - cross, bottom)


def interpolation(a, b, k):
    # Numerator of the full-positive perturbation of a rational stochastic block.
    n = len(a)  # alt: n = len(a) + 1
    den = k * n * b  # alt: den = k * n + b
    old = (k - 1) * n  # alt: old = k * n
    out = [[old * z + b for z in row] for row in a]  # alt: out = [[old * z - b for z in row] for row in a]
    return out, den


def differences(a, b):
    dist = [abs(x - y) for x, y in zip(a, b)]  # alt: dist = [abs(x + y) for x, y in zip(a, b)]
    return max(dist)  # alt: return min(dist)


def check_means():
    count = 0
    for n, (a, b) in itertools.product((2, 3), ((3, 1), (4, 1), (3, 2), (4, 3))):
        h, k = padded_ones(n, a, b)
        demand(F(h, k) == F(1, n ** (a - b)) and h < k)
        for t in itertools.product(range(5), repeat=n):
            lhs, rhs = mean_certificate(t, a, b)
            demand(lhs <= rhs and ((lhs == rhs) == (len(set(t)) == 1)))
            if len(set(t)) == 1:
                demand(lhs == (n ** a) * t[0] ** (a * b))
            if sum(t) == 1:
                demand(lhs == 1 and rhs == n ** (a - b))
            count += 1
    return count


def check_diagonal():
    count = 0
    for deg in (2, 3, 4):
        for dims in (2, 3):
            w = (2, 1, 3)[:dims]
            for j in range(dims):
                for z in itertools.product(range(-2, 3), repeat=dims):
                    coeff, source, head, tail = diag_budget(w, 3, j, deg, z)
                    demand(0 <= tail <= source - head)
                    norm = sum(abs(t) ** deg for t in z)
                    demand(source == norm * 3 ** deg)
                    if all(k == j or t == 0 for k, t in enumerate(z)):
                        demand(head + tail == source)
                        if z[j]:
                            demand(head == abs(w[j] * z[j]) ** deg)
                            demand(tail == (3 ** deg - w[j] ** deg) * abs(z[j]) ** deg)
                            demand(coeff == 3 ** deg - w[j] ** deg)
                    count += 1
    return count


def check_escape():
    n = 5
    a = [[int(i == j) * (i + 1) for j in range(n)] for i in range(n)]
    for m, j in itertools.product(range(1, n), range(n)):
        b = moved_row(a, j, 6, m, n)
        demand(len(b) == n and all(len(row) == n for row in b))
        for k in range(n):
            e = [int(h == k) for h in range(n)]
            column = apply(b, e)
            row = apply(transpose(b), e)
            demand(column == [a[h][k] if h < m else 6 * int(h == m and k == j) for h in range(n)])
            demand(row == (a[k] if k < m else [6 * int(k == m and h == j) for h in range(n)]))
    return (n - 1) * n ** 2


def check_contact():
    # For p=3, v=(1,2), w=(2,1): the positive rational matrix maps v to w.
    # Its transpose maps w**2 to v**2. Weighted Jensen then certifies its true norm.
    v, w = [1, 2], [2, 1]
    b = 16
    mat = [[2, 15], [8, 4]]
    lhs, rhs, dl, dr = dual_euler(v, w, mat, b, 3)
    demand(lhs == rhs == [32, 16] and dl == dr == [16, 64])
    for x in itertools.product(range(5), repeat=2):
        demand(sum(t ** 3 for t in apply(mat, x)) <= b ** 3 * sum(t ** 3 for t in x))
    return 25


def check_geometric():
    count = 0
    for t in range(2, 30):
        s = t - 1
        # Independently factor the Jensen numerator for degrees two, three and four.
        answers = [F(t - s, 2 * (t + s)), F(3 * (t - s) ** 2 * (t + s), 4 * (t ** 3 - s ** 3)),
                   F((t - s) ** 2 * (7 * t ** 2 + 10 * t * s + 7 * s ** 2), 8 * (t ** 4 - s ** 4))]
        for deg, ans in enumerate(answers, 2):
            demand(geometric(s, t, deg) == ans > 0)
            count += 1
    return count


def check_mixing():
    for k in (2, 5, 8):
        base = [[1, 2, 0], [2, 0, 1], [0, 1, 2]]
        a, den = interpolation(base, 3, k)
        demand(den == 9 * k)
        demand(all(min(row) > 0 and sum(row) == den for row in a + transpose(a)))
        for x in ([1, 1, 1], [0, 1, 0], [2, 0, 1]):
            y = apply(a, x)
            original = [3 * k * z for z in apply(base, x)]
            gap = differences(y, original)
            reference = max(abs(sum(x) - z) for z in apply(base, x)) * 3
            demand(gap == reference)
    return 9


def checks():
    return (check_means(), check_diagonal(), check_escape(), check_contact(), check_geometric(), check_mixing())


def mutations():
    original = pathlib.Path(__file__).read_bytes()
    lines = original.decode("ascii").splitlines(keepends=True)
    marker = "  # " + "alt: "
    seen = set()
    with tempfile.TemporaryDirectory() as folder:
        target = pathlib.Path(folder).joinpath("changed.py")
        for i, line in enumerate(lines):
            if marker not in line:
                continue
            left, right = line.split(marker)
            new = " " * (len(left) - len(left.lstrip())) + right
            altered = lines[:i] + [new] + lines[i + 1:]
            raw = "".join(altered).encode("ascii")
            digest = hashlib.sha256(raw).digest()
            demand(digest not in seen and sum(x != y for x, y in zip(lines, altered)) == 1)
            target.write_bytes(raw)
            for opt in ([], ["-O"]):
                args = [sys.executable, "-B", "-S"] + opt + [str(target)]
                done = subprocess.run(args, capture_output=True, check=False)
                if (done.returncode, done.stdout, done.stderr) != (42, b"REFUTED\n", b""):
                    raise RuntimeError("Surviving or malformed physical edit on line " + str(i + 1))
            seen.add(digest)
    demand(len(seen) >= 30)
    return len(seen)


def main():
    try:
        counts = checks()
        print("Mean, diagonal, escape, contact, geometric, mixing:", *counts)
        if sys.argv[1:] == ["--mutate"]:
            print("Physical mathematical edits rejected in both modes:", mutations())
        elif sys.argv[1:]:
            raise ValueError("Unexpected option")
    except Refuted:
        print("REFUTED")
        return 42
    return 0


if __name__ == "__main__":
    sys.exit(main())
