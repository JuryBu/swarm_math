"""Exact arithmetic checks for shifted Newton coefficients of Popov-Vinberg varieties."""
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def check(value, label):
    if not value:
        raise Mismatch(label)


def dim(n):
    return n * (n + 1) // 2 - 1


def unit(top):
    return [1] + [0] * top


def times(a, b, top):
    ans = [0] * (top + 1)
    for j, x in enumerate(a[:top + 1]):
        if x:
            for k, y in enumerate(b[:top + 1 - j]):
                ans[j + k] += x * y
    return ans


def product(v, lo, hi):
    for j in range(lo, min(hi + 1, len(v))):
        for k in range(len(v) - 1, j - 1, -1):
            v[k] -= v[k - j]
    return v


def partitions(s, top):
    v = unit(top)
    for j in range(2, min(s, top) + 1):
        for k in range(j, top + 1):
            v[k] += v[k - j]
    return v


def reciprocal(poly, n, top):
    v = [0] * (top + 1)
    for k, y in enumerate(poly):
        j = dim(n) - k
        if 0 <= j <= top:
            v[j] = y
    return v


def direct(N, T):
    rows = [unit(T), unit(T)]
    for n in range(2, N + 1):
        top = min(T, (dim(n) - 1) // 2)
        v = [0] * (top + 1)
        for s in range(1, n):
            rev = reciprocal(rows[s], s, top)
            if not any(rev):
                continue
            w = times(rev, rows[n - s], top)
            ratio = product(partitions(s, top), n - s + 1, n)
            w = times(w, ratio, top)
            v = [x + y for x, y in zip(v, w)]
        rows.append(v + [0] * (T - top))
    return rows


def diff(row):
    return [y - x for x, y in zip(row, row[1:])]


def newtons(rows, I, N):
    a = []
    for i in range(I + 1):
        degree = i // 2
        v = [rows[n][i] for n in range(i, N + 1)]
        row = []
        for k in range(degree + 1):
            row.append(v[0])
            v = diff(v)
        check(not any(v), "next differences")
        for n in range(i, N + 1):
            val = sum(x * math.comb(n - i, k) for k, x in enumerate(row) if k <= n - i)
            check(val == rows[n][i], "Newton interpolation")
        check(min(row) >= 0, "negative coefficient")
        a.append(row)
    return a


def digest(obj):
    return hashlib.sha256(json.dumps(obj, separators=(",", ":")).encode("ascii")).hexdigest()


def gaussian_check(P, N):
    # Independent full signed kernel via Gaussian Pascal; no formal division.
    old = [[1]]
    for n in range(1, N + 1):
        gauss = [[1]]
        for s in range(1, n):
            prev = old[s - 1]
            shift = [0] * s + old[s]
            w = [0] * max(len(prev), len(shift))
            for k, x in enumerate(shift):
                w[k] += x
            for k, x in enumerate(prev):
                w[k] += x
            gauss.append(w)
        gauss.append([1])
        old = gauss
        if n == 1:
            continue
        d = dim(n)
        total = [0] * (d + 1)
        for s in range(1, n):
            g = gauss[s]
            kernel = [g[0]] + [g[k] - g[k - 1] for k in range(1, len(g))] + [-g[-1]]
            w = times(kernel, P[n - s], d)
            w = times(w, reciprocal(P[s], s, d), d)
            total = [x + y for x, y in zip(total, w)]
        pos = (P[n] + [0] * (d + 1))[:d + 1]
        expected = [x - y for x, y in zip(pos, reversed(pos))]
        check(total == expected, "full reciprocal identity")


def word_check(P, N, T):
    # Equation (6): all words of positive-size blocks, including the single block.
    # Construct their generating series by adjoining the first block.
    words = [[1] + [0] * T]
    colors = [None]
    for n in range(1, N + 1):
        d = (n - 1) * (n + 2) // 2
        composite = [0] * (T + 1)
        for size in range(1, n):
            for j, count in enumerate(colors[size]):
                if count:
                    for k in range(T - j + 1):
                        composite[j + k] += count * words[n - size][k]
        if n == 1:
            polynomial = [1] + [0] * T
        else:
            polynomial = composite[:]
            for size in range(2, min(n, T) + 1):
                prev = polynomial[:]
                for k in range(size, T + 1):
                    polynomial[k] = prev[k] - prev[k - size]
            polynomial = [x if 2 * j < d else 0 for j, x in enumerate(polynomial)]
        check(polynomial == P[n], "composition polynomial")
        single = [polynomial[d - j] if 0 <= d - j <= T else 0 for j in range(T + 1)]
        for size in range(2, min(n, T) + 1):
            for j in range(size, T + 1):
                single[j] += single[j - size]
        colors.append(single)
        words.append([x + y for x, y in zip(composite, single)])


def choose(h, k):
    if 0 <= k <= h:
        return math.comb(h, k)
    return 0


def coefficients(P, A, I, N):
    blocks = {}
    for s in range(2, I + 1):
        parts = partitions(s, I)
        rev = reciprocal(P[s], s, I)
        weights = times(parts, rev, I)
        check(not any(weights[:s]) and min(weights) >= 0, "block support")
        blocks[s] = [(j, w) for j, w in enumerate(weights) if w]
    for i in range(1, I + 1):
        D = i // 2
        got = [P[i][i]] + [0] * D
        terms = [(s, j, w) for s in range(2, i + 1) for j, w in blocks[s] if j <= i]
        for s, j, w in terms:
            h = j + 1 - s
            for ell, y in enumerate(A[i - j]):
                for k in range(ell + 1):
                    got[k + 1] += w * y * choose(h, ell - k)
        check(got == A[i], "positive Newton recursion")
        for n in range(i + 1, N + 1):
            value = sum(w * P[n - s][i - j] for s, j, w in terms)
            check(value == P[n][i] - P[n - 1][i], "stable first difference")

        if i >= 2:
            edges = [(s, j, w) for s, j, w in terms if s < i]
            edge_sum = sum(w * P[i - s][i - j] for s, j, w in edges)
            reflected = reciprocal(P[i], i, i)[i]
            diagonal = P[i - 1][i] - P[i - 1][0] + reflected + edge_sum
            check(diagonal == P[i][i], "signed boundary")
        if i >= 4:
            check(P[i][i] >= P[i - 2][i - 2], "diagonal monotonicity")
        if i >= 2:
            for k in range(1, D + 1):
                lower = choose(D - 1, k - 1)
                check(A[i][k] >= lower, "strict Pascal bound")
        for k, x in enumerate(A[i]):
            zero = k == 0 and 1 <= i <= 4
            check((x == 0) == zero, "zero classification")


def run():
    I, T, N = 40, 44, 66
    P = direct(N, T)
    A = newtons(P, I, N)
    rows = []
    for n in range(1, 14):
        row = P[n][:]
        while row and row[-1] == 0:
            row.pop()
        rows.append(row)
    check(digest(rows) == "7c71595b9905549ca5a5cdc78f652ab23145b068b4fb1571fffebffb527b4daf", "appendix")
    check(digest(A) == "f1dc657b2862740b3ebc45c835a760c52419309f02bd3d3bf172c58418449e86", "finite table")
    for i in range(I + 1):
        top = i // 2 if i % 2 else 1
        check(A[i][-1] == top, "leading coefficient")
    word_check(P, N, T)
    gaussian_check(P, 13)
    coefficients(P, A, I, N)
    return A


# One replacement per file; left columns identify exact executable lines.
CHANGES = [
    ("return n * (n + 1) // 2 - 1", "return n * (n + 1) // 2"),
    ("return [1] + [0] * top", "return [2] + [0] * top"),
    ("ans[j + k] += x * y", "ans[j + k] -= x * y"),
    ("for j, x in enumerate(a[:top + 1]):", "for j, x in enumerate(a[:top]):"),
    ("for k, y in enumerate(b[:top + 1 - j]):", "for k, y in enumerate(b[:top - j]):"),
    ("for j in range(lo, min(hi + 1, len(v))):", "for j in range(lo + 1, min(hi + 1, len(v))):"),
    ("for k in range(len(v) - 1, j - 1, -1):", "for k in range(len(v) - 1, j, -1):"),
    ("v[k] -= v[k - j]", "v[k] += v[k - j]"),
    ("for j in range(2, min(s, top) + 1):", "for j in range(3, min(s, top) + 1):"),
    ("for k in range(j, top + 1):", "for k in range(top, j - 1, -1):"),
    ("v[k] += v[k - j]", "v[k] -= v[k - j]"),
    ("j = dim(n) - k", "j = dim(n) + k"),
    ("if 0 <= j <= top:", "if 0 < j <= top:"),
    ("v[j] = y", "v[j] = 2 * y"),
    ("top = min(T, (dim(n) - 1) // 2)", "top = min(T, max(0, (dim(n) - 3) // 2))"),
    ("rev = reciprocal(rows[s], s, top)", "rev = reciprocal(rows[s], s + 1, top)"),
    ("w = times(rev, rows[n - s], top)", "w = times(rev, rows[s], top)"),
    ("ratio = product(partitions(s, top), n - s + 1, n)", "ratio = product(partitions(s, top), n - s + 2, n)"),
    ("v = [x + y for x, y in zip(v, w)]", "v = [x - y for x, y in zip(v, w)]"),
    ("return [y - x for x, y in zip(row, row[1:])]", "return [x - y for x, y in zip(row, row[1:])]"),
    ("degree = i // 2", "degree = max(0, i // 2 - 1)"),
    ("row.append(v[0])", "row.append(v[1])"),
    ("prev = old[s - 1]", "prev = old[s]"),
    ("shift = [0] * s + old[s]", "shift = [0] * (s + 1) + old[s]"),
    ("w = times(kernel, P[n - s], d)", "w = times(kernel, P[s], d)"),
    ("w = times(w, reciprocal(P[s], s, d), d)", "w = times(w, reciprocal(P[s], n, d), d)"),
    ("total = [x + y for x, y in zip(total, w)]", "total = [x - y for x, y in zip(total, w)]"),
    ("expected = [x - y for x, y in zip(pos, reversed(pos))]",
     "expected = [x + y for x, y in zip(pos, reversed(pos))]"),
    ("return math.comb(h, k)", "return math.comb(h + 1, k)"),
    ("edges = [(s, j, w) for s, j, w in terms if s < i]", "edges = terms"),
    ("reflected = reciprocal(P[i], i, i)[i]", "reflected = 0"),
    ("diagonal = P[i - 1][i] - P[i - 1][0] + reflected + edge_sum",
     "diagonal = P[i - 1][i] + P[i - 1][0] + reflected + edge_sum"),
    ("lower = choose(D - 1, k - 1)", "lower = choose(D, k - 1)"),
    ("zero = k == 0 and 1 <= i <= 4", "zero = k == 0 and 1 <= i <= 5"),
    ("parts = partitions(s, I)", "parts = partitions(s - 1, I)"),
    ("rev = reciprocal(P[s], s, I)", "rev = reciprocal(P[s], s + 1, I)"),
    ("weights = times(parts, rev, I)", "weights = times(parts, parts, I)"),
    ("got = [P[i][i]] + [0] * D", "got = [P[i][i - 1]] + [0] * D"),
    ("h = j + 1 - s", "h = j - s"),
    ("for ell, y in enumerate(A[i - j]):", "for ell, y in enumerate(A[max(0, i - j - 1)]):"),
    ("got[k + 1] += w * y * choose(h, ell - k)", "got[k + 1] += w * y * choose(h, ell + k)"),
    ("value = sum(w * P[n - s][i - j] for s, j, w in terms)",
     "value = sum(w * P[n - s - 1][i - j] for s, j, w in terms)"),
]


def mutate():
    original = Path(__file__).read_bytes()
    lines = original.decode("ascii").splitlines(keepends=True)
    modes = []
    if sys.flags.dont_write_bytecode:
        modes.append("-B")
    if sys.flags.no_site:
        modes.append("-S")
    modes.extend(["-O"] * sys.flags.optimize)
    signature = "%d:%d:%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    env = dict(os.environ, TEST_MODE=signature)
    hashes = set()
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp).joinpath("case.py")
        for old, new in CHANGES:
            matches = [j for j, line in enumerate(lines) if line.strip() == old]
            check(len(matches) == 1, "nonunique physical line: " + old)
            j = matches[0]
            fixture = lines[:]
            fixture[j] = lines[j].replace(old, new)
            data = "".join(fixture).encode("ascii")
            hashes.add(hashlib.sha256(data).digest())
            path.write_bytes(data)
            proc = subprocess.run([sys.executable] + modes + [str(path), "--child"], env=env, capture_output=True)
            check(proc.returncode == 17 and proc.stdout.startswith(b"REJECT ") and not proc.stderr, old)
    check(len(hashes) == len(CHANGES) >= 30, "distinct physical mutants")
    print("Rejected %d/%d mathematical line mutations." % (len(hashes), len(CHANGES)))


if __name__ == "__main__":
    if sys.argv[1:] == ["--child"]:
        flags = "%d:%d:%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if flags != os.environ.get("TEST_MODE"):
            sys.exit(41)
        try:
            run()
        except Mismatch as exc:
            print("REJECT", exc)
            sys.exit(17)
    elif sys.argv[1:] not in ([], ["--mutate"]):
        sys.exit("usage: python verify_popov_vinberg_conj53.py [--mutate]")
    else:
        result = run()
        print("P1..P13: full appendix and independent signed Gaussian recursion agree.")
        print("Composition recursion independently agrees through n=66 and t-degree 44.")
        print("Newton rows i=0..40, n=i..66: %d nonnegative coefficients." % sum(map(len, result)))
        print("Row table SHA-256:", digest(result))
        print("Positive translated recursion and stable differences: exact agreement.")
        print("Diagonal boundary, strict Pascal lower bound and complete zero pattern agree.")
        if sys.argv[1:]:
            mutate()
