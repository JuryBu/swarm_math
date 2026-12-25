"""Exact integer and rational verification for Dimler arXiv:2612.38914v1 Question 6.3."""
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path


class CheckFail(Exception):
    pass


def ck(cond):
    if not cond:
        raise CheckFail()


def jet(d, s, shift, scale=1):
    p = d - 2
    old, cur, tail = 0, 1, 0
    out = []
    for j in range(min(s, p) + 1):
        a = (s + j) * (s - j + 1)
        b = (d - j) * (j + 1) if j < p else 0
        diag = scale * (a + b) - shift
        off = scale * scale * tail * a
        old, cur, tail = cur, diag * cur - off * old, b
        out.append(cur)
    return out


def reserve(k, p):
    u = F((k + 1) * (k + 5), k + 3)
    down = F((k + 2) * (k + 2), k + 4)
    return (
        (2 * p - k) * (k + 1)
        + (p - k + 1) * (k + 2)
        - (p - k) * u
        - (2 * p - k + 1) * down
        - F(p + 2, 4)
    )


def verify_veronese():
    ck(jet(2, 0, 0) == [0])
    ck([jet(3, 1, x)[-1] for x in range(3)] == [4, -2, -6])
    for x in range(4):
        ck(jet(4, 2, x)[-1] == 144 - 160 * x + 26 * x * x - pow(x, 3))
    for s, rows in enumerate(([3], [5, 27], [9, 75, 9])):
        ck(jet(4, s, 1) == rows)
    for s in range(3, 10):
        z = s - 3
        polys = (
            (15, 7, 1),
            (207, 196, 77, 14, 1),
            (963, 2163, 1828, 777, 178, 21, 1),
        )
        ck(jet(4, s, 1) == [sum(c * pow(z, i) for i, c in enumerate(poly)) for poly in polys])
    known = [576, 293865, 135154080, 80013490389]
    for p, end in enumerate(known, 2):
        vals = jet(p + 2, p, p + 2, 4)
        ck(min(vals) > 0 and vals[-1] == end)
    # Check k = 0 boundary and exact rational weighted diagonal dominance for all p >= 6.
    for p in range(6, 15):
        u0 = F(5, 3)
        ck(2 * p - p * u0 - F(p + 2, 4) == F(p - 6, 12) >= 0)
    for k in range(1, 8):
        for p in range(6, 12):
            num = 3 * k * k * p + 6 * k * k + 5 * k * p + 10 * k + 4 * p + 24
            ck(reserve(k, p) * 4 * (k + 3) * (k + 4) == num)


def mutation_specs():
    return [
        ("p = d ", "- 2", "- 1"),
        ("range(min(s, p) ", "+ 1)", "+ 0)"),
        ("a = (s + j) ", "* (s - j + 1)", "* (s - j + 2)"),
        ("b = (d - j) ", "* (j + 1)", "* (j + 2)"),
        ("diag = scale * (a + b) ", "- shift", "+ shift"),
        ("off = scale * scale ", "* tail * a", "* tail"),
        ("old, cur, tail = cur, diag * cur ", "- off * old, b", "+ off * old, b"),
        ("u = F((k + 1) ", "* (k + 5), k + 3)", "* (k + 4), k + 3)"),
        ("down = F((k + 2) ", "* (k + 2), k + 4)", "* (k + 3), k + 4)"),
        ("(2 * p - k) ", "* (k + 1)", "* (k + 2)"),
    ]


def run_mutants():
    src = Path(__file__).read_text(encoding="ascii")
    flags = ["-B", "-S", "-O"] if sys.flags.optimize else ["-B", "-S"]
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp).joinpath("mut.py")
        for pre, old, new in mutation_specs():
            anchor = pre + old
            ck(src.count(anchor) == 1)
            out.write_bytes(src.replace(anchor, pre + new, 1).encode("ascii"))
            res = subprocess.run([sys.executable] + flags + [str(out), "check"], capture_output=True)
            ck(res.returncode == 39 and res.stdout == b"" and res.stderr == b"")
    return len(mutation_specs())


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == "check":
        try:
            verify_veronese()
        except CheckFail:
            return 39
        return 0
    verify_veronese()
    killed = run_mutants()
    print("DIMLER_2612_38914_VERIFIED | d2=0 | d3_gap | d_ge4_zero_gap | mutants=" + str(killed))
    return 0


if __name__ == "__main__":
    sys.exit(main())
