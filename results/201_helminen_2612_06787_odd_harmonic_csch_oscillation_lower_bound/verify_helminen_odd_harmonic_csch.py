import ast
import os
import subprocess
import sys
import tempfile
from pathlib import Path


def ck(ok, label):
    if not ok:
        raise ValueError("CERT:" + label)


def gi(z, w):
    a, b = z
    c, d = w
    return a * c - b * d, a * d + b * c


def gp(z, n):
    out = (1, 0)
    for _ in range(n):
        out = gi(out, z)
    return out


def verify_harmonics():
    ck(gi((3, 2), (5, 7)) == (1, 31), "gaussian")
    # For r=2 (alpha = quarter-pi), (1+i)^(4k+2) is purely imaginary -> zero-moment phase cancellation
    for k in range(16):
        z = gp((1, 1), 4 * k + 2)
        ck(z == (0, (1 if k % 2 == 0 else -1) * (1 << (2 * k + 1))), "zeromoment")
    # Exact odd-harmonic geometric sum identity and strict improvement over m=1 term
    for a, b in [(1, 3), (2, 5), (7, 8), (11, 13)]:
        for k in (1, 3, 8):
            n = 2 * k
            s = sum(pow(a, j) * pow(b, n - 1 - j) for j in range(1, n, 2))
            ck(s * (b * b - a * a) == a * (pow(b, n) - pow(a, n)), "oddseries")
            ck(2 * a * b * b > 2 * a * (b * b - a * a), "improvement")
    ck(gi((0, 1), (3, 5)) == (-5, 3), "orientation")
    ck(gp((1, 1), 4) == (-4, 0) and gp((1, 1), 2) == (0, 2), "wedgepole")


def anchors():
    return [
        ("a * c - ", "b * d,", "a * c + b * d,"),
        ("(1, 1), 4 * k", " + 2)", "(1, 1), 4 * k + 1)"),
        ("if k % 2 == 0", " else -1)", "if k % 2 == 0 else 1)"),
        ("for j in range(1", ", n, 2)", "for j in range(0, n, 2)"),
        ("gp((1, 1),", " 4)", "gp((1, 1), 3)"),
        ("2 * a * b * b >", " 2 * a * (b * b - a * a)", "2 * a * b * b < 2 * a * (b * b - a * a)"),
    ]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if sys.argv[1:] == ["probe"]:
        verify_harmonics()
        print("HELMINEN_ODD_HARMONIC_CSCH_UPGRADE_OK")
        return
    ck(not sys.argv[1:], "args")
    src = Path(__file__).read_bytes()
    ck(src.isascii() and not any(c in src for c in (13, 47, 92)) and bytes([42, 42]) not in src, "ascii")
    code = src.decode("ascii")
    ck(max(map(len, code.splitlines())) <= 115 and src.endswith(bytes([10])), "lines")
    ck(not any(isinstance(n, ast.Assert) for n in ast.walk(ast.parse(code))), "ast")
    cand = anchors()
    seen = set()
    base = []
    with tempfile.TemporaryDirectory() as wd:
        child = Path(wd).joinpath("spec.py")
        child.write_bytes(src)
        for opt in ([], ["-O"]):
            p = subprocess.run([sys.executable] + opt + [os.fspath(child), "probe"], capture_output=True)
            ck(p.returncode == 0 and not p.stderr, "baseline")
            base.append(p.stdout)
        ck(base[0] == base[1], "modes")
        for a, b, rep in cand:
            old = a + b
            ck(code.count(old) == 1 and old not in seen, "anchor")
            seen.add(old)
            changed = code.replace(old, rep, 1)
            ast.parse(changed)
            child.write_bytes(changed.encode("ascii"))
            for opt in ([], ["-O"]):
                p = subprocess.run([sys.executable] + opt + [os.fspath(child), "probe"], capture_output=True)
                ck(p.returncode != 0 and b"ValueError: CERT:" in p.stderr and not p.stdout, "survived")
    print(base[0].decode("ascii").strip())
    print("HELMINEN_MUTANTS=" + str(len(seen)) + " BOTH_MODES=PASS")


if __name__ == "__main__":
    main()
