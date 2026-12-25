import ast
import hashlib
import itertools
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path


def need(ok, code):
    if not ok:
        print("FAIL:" + code)
        raise SystemExit(3)


def static(blob):
    need(blob.isascii() and blob.endswith(bytes([10])), "ASCII")
    need(13 not in blob and 0 not in blob, "LF")
    need(all(len(x) <= 115 for x in blob.splitlines()), "width")
    need(all(t not in blob for t in (bytes([47]), bytes([92]), bytes([42, 42]))), "bytes")
    tree = ast.parse(blob)
    forbidden = (ast.Assert, ast.Div, ast.FloorDiv, ast.Pow)
    need(not any(isinstance(n, forbidden) for n in ast.walk(tree)), "syntax")
    nums = [n.value for n in ast.walk(tree) if isinstance(n, ast.Constant)]
    need(not any(type(x) in (float, complex) for x in nums), "real")


def wordweight(word, u, v):
    stack = []
    result = 1
    for a in word:
        if a >= 0:
            stack.append(a)
            result *= u[a]  # m01
        else:
            idx = -1 - a  # m02
            if stack and stack.pop() != idx:
                return 0
            result *= v[idx]  # m03
    return result


def conv(a, b, n):
    return sum(a[i] * b[n - i] for i in range(n + 1))  # m04


def language(u, v, n):
    w = sum(a * b for a, b in zip(u, v))  # m05
    d, left, right, dl, out = [], [], [], [], []
    for j in range(n + 1):
        d.append(int(j == 0) + (w * conv(d, d, j - 2) if j >= 2 else 0))  # m06
        left.append(1 if j == 0 else sum(u) * conv(d, left, j - 1))  # m07
        right.append(1 if j == 0 else sum(v) * conv(d, right, j - 1))  # m08
        dl.append(conv(d, left, j))
        out.append(conv(dl, right, j))
    return out


def drift_checks(u, v):
    a, b = sum(u), sum(v)
    w = sum(x * y for x, y in zip(u, v))
    m = max(a, b)  # m09
    p = F(m * m, m * m + w)  # m10
    r = F(m * m + w, m)  # m11
    need(p > F(1, 2) and a * b > w and m * m > w, "drift")
    need(p * r == m and (1 - p) * r * m == w, "drift")
    q = 1 - p
    chosen = u if a >= b else v
    for x, y in zip(chosen, (v if a >= b else u)):
        c = F(x, m)
        d = F(x * y, w)
        mass = (p - q) * c + q * d  # m12
        pair = p * q * d  # m13
        need(pair - q * mass == q * (p - q) * (d - c), "shadow")
        need((d == c) == (y * m == w), "shadow")
    if a == b:
        drift = F(m * m - w, m * m + w)  # m14
        for x, y in zip(u, v):
            left = (p - q) * F(x, m) + q * F(x * y, w)
            right = q * F(x * y, w)
            need(left - right == drift * F(x, m), "entropy")


def tests():
    for u, v in [((1, 4), (2, 8)), ((1, 3), (2, 2)), ((3, 3, 2), (2, 1, 1))]:
        alpha = tuple(range(-len(u), len(u)))
        z = [sum(wordweight(t, u, v) for t in itertools.product(alpha, repeat=n)) for n in range(6)]
        need(language(u, v, 5) == z, "words")
        drift_checks(u, v)
    period = (1, 1, 1, -1, 1, -1, -1, -1)
    arcs = []
    for pos, step in enumerate(period):
        if step < 0:
            continue
        height = 1
        for length in range(1, len(period)):
            height += period[(pos + length) % len(period)]
            if height == 0:
                arcs.append((pos, length))
                break
    need(sorted(d for _, d in arcs) == [1, 1, 5, 7], "arcs")
    for n in range(1, 15):
        hits = 0
        for start in range(len(period)):
            for x in range(start, start + n):
                hits += sum(x % len(period) == pos and x + d >= start + n for pos, d in arcs)
        need(hits == sum(min(d, n) for _, d in arcs), "tails")


EDITS = [
    ("u[a]", "1", "words"), ("-1 - a", "-1", "words"), ("v[idx]", "1", "words"),
    ("n - i", "0", "words"), ("a * b", "a + b", "words"), ("w * conv", "1 * conv", "words"),
    ("sum(u)", "1", "words"), ("sum(v)", "1", "words"), ("max(a, b)", "min(a, b)", "drift"),
    ("m * m + w", "m * m + 1", "drift"), ("m * m + w", "m * m + 1", "drift"),
    ("p - q", "p + q", "shadow"), ("p * q", "q * q", "shadow"), ("m * m - w", "m * m + w", "entropy"),
]


def mutate(source):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp).joinpath("neg.py")
        for k, (old, new, code) in enumerate(EDITS, 1):
            suffix = "  # " + "m" + str(k).zfill(2)
            lines = [x for x in source.splitlines() if x.endswith(suffix)]
            need(len(lines) == 1 and lines[0].count(old) == 1, "anchor" + str(k))
            line = lines[0]
            mutant = source.replace(line, line.replace(old, new))
            path.write_bytes(mutant.encode("ascii"))
            for flags in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + flags + [str(path), "leaf"]
                got = subprocess.run(cmd, capture_output=True)
                wanted = ("FAIL:" + code).encode("ascii") + bytes([10])
                need(got.returncode == 3 and got.stdout == wanted and not got.stderr, "escape" + str(k))


def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="strict", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", errors="strict", newline=chr(10))
    src = Path(__file__).read_bytes()
    static(src)
    tests()
    if len(sys.argv) == 1:
        mutate(src.decode("ascii"))
        print("DYCK_NONBILATERAL_THERMODYNAMICS_VERIFIED mutations=14")


if __name__ == "__main__":
    main()
