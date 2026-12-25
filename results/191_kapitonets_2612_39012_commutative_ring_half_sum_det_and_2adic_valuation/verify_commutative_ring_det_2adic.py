import ast
import itertools
import math
import subprocess
import sys
import tempfile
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


def det(rows):
    if not rows:
        return 1
    value = 0
    for j, x in enumerate(rows[0]):
        rest = [r[:j] + r[j + 1:] for r in rows[1:]]
        term = x * det(rest)  # m01
        value += -term if j % 2 else term  # m02
    return value


def stepped(t, v):
    return [[t[i] if j == i else (v[i] if i < j else -v[i]) for j in range(len(t))] for i in range(len(t))]  # m03


def evenodd(t, v):
    e, o = 1, 0
    for a, b in zip(t, v):
        e, o = a * e + b * o, b * e + a * o  # m04
    return e, o


def val(x):
    if not x:
        return None
    x = abs(x)
    return (x & -x).bit_length() - 1  # m05


def tests():
    for k in range(1, 6):
        for mask in range(1 << k):
            t = [(i - 2) * ((mask >> i) & 1) for i in range(k)]
            v = [(i % 3) + 1 for i in range(k)]
            z, odd = evenodd(t, v)
            need(z == det(stepped(t, v)), "det")
            a = math.prod(x + y for x, y in zip(t, v))
            b = math.prod(x - y for x, y in zip(t, v))
            need((z + odd, z - odd) == (a, b), "even")
            d = [x + y for x, y in zip(t, v)]
            rankone = math.prod(d) + sum(v[i] * math.prod(d[:i] + d[i + 1:]) for i in range(k))  # m06
            need((z - rankone) % 2 == 0, "char2")
            for n in (1, 3, 5):
                m = 1 << n
                need(z % m == det([[x % m for x in row] for row in stepped(t, v)]) % m, "mod")
        t = [1 << (1 << i) for i in range(k)]
        actual = val(det(stepped(t, [1] * k)))
        expect = (val(t[0]) if k % 2 else 0)  # m07
        need(actual == expect, "tower")
    need(val(0) is None and val(-24) == 3, "value")
    for k in range(1, 6):
        for t in itertools.product((-1, 0, 1, 2, 3), repeat=k):
            a = math.prod(x + 1 for x in t)
            b = math.prod(x - 1 for x in t)
            aa, bb = val(a), val(b)
            if aa is None and bb is None:
                target = None
            elif aa is None or bb is None or aa != bb:
                target = min(i for i in (aa, bb) if i is not None) - 1  # m08
            else:
                unit_sum = (a >> aa) + (b >> bb)  # m09
                target = None if not unit_sum else aa + val(unit_sum) - 1  # m10
            need(val(evenodd(t, (1,) * k)[0]) == target, "valuation")


EDITS = [
    ("x * det", "x + det", "det"),
    ("-term if", "term if", "det"),
    ("i < j", "i < 1", "det"),
    ("b * e + a * o", "b * e - a * o", "even"),
    ("bit_length() - 1", "bit_length()", "tower"),
    ("+ sum", "+ 2 * sum", "char2"),
    ("if k % 2", "if not k % 2", "tower"),
    (") - 1", ") + 1", "valuation"),
    ("+ (b >> bb)", "- (b >> bb)", "valuation"),
    ("val(unit_sum) - 1", "val(unit_sum)", "valuation"),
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
        print("COMMUTATIVE_RING_DET_2ADIC_VERIFIED mutations=10")


if __name__ == "__main__":
    main()
