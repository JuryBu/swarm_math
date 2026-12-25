"""Independent exact verifier for Ardila-FSS 2411.19521v2 rank-3 matroid line-surplus dichotomy."""
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def proj_plane(prime):
    pts = [(x, y, 1) for x, y in itertools.product(range(prime), repeat=2)]
    pts += [(x, 1, 0) for x in range(prime)] + [(1, 0, 0)]
    return [frozenset(i for i, w in enumerate(pts) if sum(a * b for a, b in zip(v, w)) % prime == 0) for v in pts]


def surplus(lines, line):
    n = len(set.union(set(), *lines))
    k = len(line)
    m = n - k
    omega = math.comb(n - 4, 2) - sum(math.comb(len(l) - 2, 2) for l in lines)
    raw = omega - (k - 3) * (m - 2)
    parts = [(len(l - line), bool(l & line)) for l in lines if len(l - line) >= 2]
    inc = sum(s - 1 for s, hit in parts) - m + 1
    extra = sum(s - 2 for s, hit in parts if not hit)
    return raw, inc + extra


def fill_lines(n, big):
    ls = [frozenset(v) for v in big]
    return ls + [frozenset(p) for p in itertools.combinations(range(n), 2) if not any(set(p) <= l for l in ls)]


def verify_core():
    checked = 0
    for p in (2, 3):
        lines = proj_plane(p)
        for line in lines:
            v = pow(p - 1, 2) * (p + 1)
            ck(surplus(lines, line) == (v, v), "Projective plane surplus")
            checked += 1
    for h, m in itertools.product(range(3, 7), repeat=2):
        for linked in (0, 1):
            n = h + m
            lines = fill_lines(n, [range(h), list(range(h, n)) + ([0] if linked else [])])
            expected = 0 if linked else m - 2
            ck(surplus(lines, lines[0]) == (expected, expected), "Two-line dichotomy witness")
            checked += 1
    s = fill_lines(5, [range(3), (0, 3, 4)])
    ck(surplus(s, s[0]) == (0, 0), "m=2 boundary witness")
    for m in range(3, 31):
        for h in range(2, m):
            gap = (h - 1) * (m - h) - (m - 2)
            ck(gap == (h - 2) * (m - h - 1) and gap >= 0, "Non-collinear lower bound")
    return checked


def mutations():
    return [
        ("(k - 3) * (m - 2)", "(k - 2) * (m - 2)"),
        ("for s, hit in parts) - m + 1", "for s, hit in parts) - m"),
        ("for s, hit in parts if not hit", "for s, hit in parts if hit"),
        ("math.comb(len(l) - 2, 2)", "math.comb(len(l) - 1, 2)"),
        ("expected = 0 if linked else m - 2", "expected = 0 if linked else m - 1"),
        ("(h - 1) * (m - h) - (m - 2)", "(h - 1) * (m - h) - (m - 1)"),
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
    checked = verify_core()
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
    print("Ardila-FSS rank-3 surplus checks:", checked, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
