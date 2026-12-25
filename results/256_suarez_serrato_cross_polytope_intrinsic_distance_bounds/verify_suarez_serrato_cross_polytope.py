"""Independent exact verifier for Suarez-Serrato 2612.09205v1 cross-polytope distance bounds."""
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as F


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def inv(x):
    return F(x.denominator, x.numerator)


def verify_core():
    checked = 0
    for d in range(4, 21):
        a = F(d, 2 * (d - 2))
        b = F(d - 1, d - 2)
        h4 = F(4 * d, d - 1)
        ck(h4 - a - b > 0 and pow(h4 - a - b, 2) > 4 * a * b, "Strict edge-midpoint eccentricity < 2H")
        for i in range(10):
            e = F(i, 9)
            t = (1 - e) * F(d - 1, 1) * inv(2 * (d - 1) - 2 * (d - 2) * e)
            ck(0 <= t <= F(1, 2), "First ridge parameter in unit half")
            coef = e * (2 * e - 1) * inv(d - 1 - (d - 2) * e)
            ck(-F(1, d - 2) <= coef <= 1, "Ridge-section containment")
            ck(coef == e - t * F(2 * d, d - 1) * e, "Exact ridge intersection coefficient")
            u = 1 - F(d - 2, d - 1) * e
            v = F(d, d - 1) * e
            chord = 4 * (u * u * F(d, d - 1) + v * v * F(d - 2, d - 1))
            bound = h4 * (1 - F(2 * (d - 2), d - 1) * e * (1 - e))
            ck(chord == bound <= h4, "Exact unfolded chord squared <= 4H^2")
            checked += 1
        ck(F(4 * d, 2 * (d - 2)) < h4, "Antipodal facet barycenter j=2 strictly < 2H")
    return 17, checked


def mutations():
    return [
        ("F(2 * d, d - 1)", "F(3 * d, d - 1)"),
        ("F(2 * (d - 2), d - 1)", "F(2 * (d - 3), d - 1)"),
        ("pow(h4 - a - b, 2) > 4 * a * b", "pow(h4 - a - b, 2) > 6 * a * b"),
        ("-F(1, d - 2) <= coef <= 1", "0 <= coef <= 1"),
        ("u = 1 - F(d - 2, d - 1) * e", "u = 1 - F(d - 1, d - 1) * e"),
        ("F(4 * d, 2 * (d - 2)) < h4", "F(4 * d, 2 * (d - 2)) > h4"),
    ]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if "--probe" in sys.argv:
        try:
            verify_core()
        except Bad:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    res = verify_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    front, tail = src.split("def mutations():", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(os.path.join(tmp, "mut.py"))
        for old, new in mutations():
            ck(front.count(old) == 1, "Mutation site " + old)
            path.write_bytes((front.replace(old, new) + "def mutations():" + tail).encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if not __debug__ else []) + [str(path), "--probe"]
            r = subprocess.run(args, capture_output=True, timeout=60)
            ck((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""), "Mutant " + old)
            killed += 1
    print("Suarez-Serrato cross-polytope dims_checks:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
