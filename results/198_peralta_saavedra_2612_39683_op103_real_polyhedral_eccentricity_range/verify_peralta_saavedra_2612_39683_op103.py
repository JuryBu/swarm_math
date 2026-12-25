import ast
import io
import subprocess
import sys
import tempfile
import tokenize
from fractions import Fraction as F
from pathlib import Path


def check(ok, name):
    if not ok:
        raise ValueError("CHECK:" + name)


def style(raw):
    check(bool(raw) and raw[-1] == 10 and 13 not in raw, "style:LF")
    check(all(v < 128 for v in raw), "style:ASCII")
    check(max(map(len, raw.splitlines())) <= 115, "style:width")
    check(not any(bytes([v]) in raw for v in (47, 92)), "style:slash")
    check(bytes([42, 42]) not in raw, "style:power")
    nodes = ast.walk(ast.parse(raw))
    check(not any(isinstance(n, ast.Assert) for n in nodes), "style:assert")
    for tok in tokenize.tokenize(io.BytesIO(raw).readline):
        if tok.type == tokenize.NUMBER:
            check(isinstance(ast.literal_eval(tok.string), int), "style:integer")


def polygon(x, y, h):
    return max(abs(x), abs(y), abs(x + y) * F(1, 2 - h), abs(x - y) * (1 + h) * F(1, 2))


def tailradius(u):
    r = max([abs(v) for v in u if abs(v) < 1] + [0])
    return 1 + r


def mixradius(a, r):
    b = 1 - a
    return max(2 * b, 1 + a + b * r)


def geo():
    check(tailradius([1, -1, 0]) == 1, "tail-zero")
    check(tailradius([1, -F(3, 4)]) == F(7, 4), "tail-residue")
    check(mixradius(F(1, 8), 0) == F(7, 4), "mixed-apex")
    check(mixradius(F(3, 4), F(1, 2)) == F(15, 8), "mixed-base")
    for den in range(2, 10):
        for num in range(1, den):
            h = F(num, den)
            m = 1 - h * F(1, 2)
            check(polygon(m, m, h) == 1, "edge-midpoint")
            check(polygon(1, 1 - h, h) == polygon(1 - h, 1, h) == 1, "endpoints")
            length = polygon(1 - m, 1 - h - m, h)
            check(length == h * (1 + h) * F(1, 2) and 0 < length < 1, "short-edge")
            check(mixradius(h, h) < 2, "mixed-open")
            for i in range(6):
                s = F(i, 5)
                x, y = 1 - h * s, 1 - h * (1 - s)
                check(polygon(x, y, h) == 1 and polygon(x - m, y - m, h) <= length, "whole-edge")
    h = F(1, 3)
    check(polygon(F(5, 6), F(5, 6), h) == 1, "third-midpoint")
    check(polygon(F(1, 6), F(-1, 6), h) == F(2, 9), "third-radius")


def anchors():
    return [
        ("F(1, ", "2 - h)", "F(1, 2 + h)"),
        ("abs(x - y)", " * (1 + h)", "abs(x - y) * (1 - h)"),
        ("if abs", "(v) < 1", "if abs(v) <= 1"),
        ("return", " 1 + r", "return 1 - r"),
        ("return max(2 * b", ", 1 + a + b * r)", "return max(b, 1 + a + b * r)"),
        ("b = 1", " - a", "b = 1 + a"),
        ("m = 1 - h", " * F(1, 2)", "m = 1 - h * F(1, 3)"),
        ("y = 1 - h * s, ", "1 - h * (1 - s)", "y = 1 - h * s, 1 + h * (1 - s)"),
    ]


def mutation_test(source, raw):
    baseline = []
    for opts in ([], ["-O"]):
        run = subprocess.run([sys.executable, *opts, str(source), "--core"], capture_output=True, timeout=40)
        check(run.returncode == 0 and not run.stderr, "baseline")
        baseline.append(run.stdout)
    check(baseline[0] == baseline[1], "baseline-modes")
    table = anchors()
    before = set()
    with tempfile.TemporaryDirectory() as folder:
        for i, (head, tail, replace) in enumerate(table):
            old = (head + tail).encode()
            new = replace.encode()
            check(old not in before and raw.count(old) == 1 and old != new, "anchor-" + str(i))
            before.add(old)
            changed = raw.replace(old, new)
            style(changed)
            dest = Path(folder).joinpath("case" + str(i) + ".py")
            dest.write_bytes(changed)
            check(dest.read_bytes() == changed, "physical")
            for opts in ([], ["-O"]):
                run = subprocess.run([sys.executable, *opts, str(dest), "--core"], capture_output=True, timeout=40)
                check(run.returncode != 0 and b"ValueError: CHECK:" in run.stderr, "survivor-" + str(i))
                check(b"ValueError: CHECK:style:" not in run.stderr, "style-kill")
    print("PERALTA_OP103_MUTANTS=" + str(len(table)) + " BOTH_MODES=PASS")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    source = Path(__file__).resolve()
    raw = source.read_bytes()
    style(raw)
    geo()
    print("PERALTA_OP103_RANGE=OPEN_0_2 C0=1_2 MIXED=0_AND_1_2 POLYGON_GAP=0_1")
    if sys.argv[1:] != ["--core"]:
        check(not sys.argv[1:], "arguments")
        mutation_test(source, raw)


if __name__ == "__main__":
    main()
