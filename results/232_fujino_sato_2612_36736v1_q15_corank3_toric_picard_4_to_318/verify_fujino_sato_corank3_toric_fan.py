"""Independent exact verifier for Fujino-Sato 2612.36736v1 Q1.5 corank-3 toric fan flip."""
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


def det(rows):
    a = [list(r) for r in rows]
    sg, div = 1, 1
    for j in range(len(a) - 1):
        k = next((i for i in range(j, len(a)) if a[i][j]), None)
        if k is None:
            return 0
        if k != j:
            a[j], a[k] = a[k], a[j]
            sg = -sg
        v = a[j][j]
        for i in range(j + 1, len(a)):
            for h in range(j + 1, len(a)):
                val = v * a[i][h] - a[i][j] * a[j][h]
                q, rem = divmod(val, div)
                ck(rem == 0, "Bareiss exact division")
                a[i][h] = q
        div = v
    return sg * a[-1][-1]


def verify_core():
    v = [(), (2, -1, 1), (-1, 2, 1), (-1, -1, 1), (-1, 2, -1), (-1, -1, -1), (2, -1, -1)]
    cones = [(1, 2, 3), (6, 5, 4), (1, 4, 2), (1, 6, 4), (2, 5, 3), (2, 4, 5), (3, 6, 1), (3, 5, 6)]

    def vol(t):
        return det([v[i] for i in t])

    vols = [vol(t) for t in cones]
    ck(vols == [9, 9, 6, 6, 6, 6, 6, 6], "Original cone determinants")
    flipped = [t for t in cones if not {1, 4} <= set(t)] + [(2, 6, 1), (2, 6, 4)]
    ck(len(flipped) == 8, "Flipped cone count")
    mins = []
    for heights, expect in [((0, 1, 0, 0, 1, 0, 0), -3), ((0, 4, 3, 3, 4, 3, 3), 6)]:
        cert = []
        for t in flipped:
            w = vol(t)
            for j in set(range(1, 7)) - set(t):
                lin = sum(heights[t[k]] * vol(t[:k] + (j,) + t[k + 1:]) for k in range(3))
                cert.append((1 if w > 0 else -1) * (w * heights[j] - lin))
        ck(len(cert) == 24 and min(cert) == expect, "Outer-ray convexity certificate")
        mins.append(min(cert))
    return vols, mins


def mutations():
    return [
        ("if not {1, 4} <= set(t)", "if not {1, 2} <= set(t)"),
        ("w * heights[j] - lin", "w * heights[j] + lin"),
        ("(-1, 2, -1),", "(-1, 3, -1),"),
        ("sg = -sg", "sg = sg"),
        ("((0, 4, 3, 3, 4, 3, 3), 6)", "((0, 4, 3, 3, 4, 3, 3), 7)"),
        ("[(2, 6, 1), (2, 6, 4)]", "[(2, 5, 1), (2, 6, 4)]"),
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
    vols, mins = verify_core()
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
    print("Fujino-Sato corank-3 toric vols:", vols, "height_mins:", mins, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
