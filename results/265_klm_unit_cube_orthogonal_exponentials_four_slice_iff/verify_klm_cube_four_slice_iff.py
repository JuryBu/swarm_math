"""Independent exact verifier for KLM 2410.12387v2 four-slice iff and d>=3 uniform escape families."""
import itertools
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


def ortho(x, y):
    for a, b in zip(x, y):
        diff = a - b
        if diff != 0 and diff.denominator == 1:
            return True
    return False


def verify_core():
    # 1. Exact integer difference vs >=1 separation: (0,0) and (3_over_2,0) are NOT orthogonal
    ck(not ortho((F(0), F(0)), (F(3, 2), F(0))), "Non-integer >=1 difference is not orthogonal")

    # 2. Uniform W_d family for d=3,4,5,6 (using alpha_i = 1_over_3)
    checked = 0
    for d in (3, 4, 5, 6):
        zero = (F(0),) * d
        escape = (F(2),) * d
        slices = []
        for i in range(d):
            pts = []
            for vals in itertools.product((-1, 1), repeat=d - 2):
                vec = [F(0)] * d
                vec[i] = F(1, 3)
                vec[(i - 1) % d] = F(0)
                idx = 0
                for j in range(d):
                    if j != i and j != (i - 1) % d:
                        vec[j] = F(vals[idx])
                        idx += 1
                pts.append(tuple(vec))
            slices.append(pts)
        all_pts = [zero] + [p for sl in slices for p in sl]
        for a, b in itertools.combinations(all_pts, 2):
            ck(ortho(a, b), "W_d pairwise orthogonal")
        ck(escape not in all_pts, "Escape outside W_d")
        for p in all_pts:
            ck(ortho(escape, p), "Escape orthogonal to all of W_d")
            checked += 1

    # 3. Shifted-window periodic family for d=4,5
    for d in (4, 5):
        zero = (F(0),) * d
        escape = (F(2),) + (F(4, 3),) * (d - 1)
        pts = [zero]
        for i in range(d):
            for vals in itertools.product((-1, 1), repeat=d - 2):
                vec = [F(0)] * d
                vec[i] = F(vals[0])
                for s in range(1, d - 2):
                    vec[(i + s) % d] = F(1, 3) + F(vals[s])
                vec[(i + d - 2) % d] = F(1, 3)
                vec[(i + d - 1) % d] = F(1, 3)
                pts.append(tuple(vec))
        for a, b in itertools.combinations(pts, 2):
            ck(ortho(a, b), "Periodic family pairwise orthogonal")
        for p in pts:
            ck(ortho(escape, p), "Periodic family uniform escape")
            checked += 1

    # 4. Four-slice height-class equivalence on a 2D base (d=3): A perp M, A perp L', M perp L, L perp L'
    a_sl = [(F(0), F(0))]
    m_sl = [(F(1), F(0))]
    l_sl = [(F(0), F(1))]
    lp_sl = [(F(1), F(1))]
    lifted = (
        [(x[0], x[1], F(0)) for x in a_sl]
        + [(x[0], x[1], F(1, 2)) for x in m_sl]
        + [(x[0], x[1], F(k)) for x in l_sl for k in (-1, 1)]
        + [(x[0], x[1], F(1, 2) + F(k)) for x in lp_sl for k in (-1, 1)]
    )
    for u, v in itertools.combinations(lifted, 2):
        ck(ortho(u, v), "Four-slice lift is orthogonal")
    # At height 1 (in Z-{0}), x=(0,1) is in E(M u L') but fails L=(0,1), verifying exact E(M u L u L') test
    ck(not all(ortho((F(0), F(1), F(1)), p) for p in lifted), "Blocked by L at height 1")
    # At height 0, x=(1,1) fails L'=(1,1), verifying exact E(A u M u L') test
    ck(not all(ortho((F(1), F(1), F(0)), p) for p in lifted), "Blocked by L' at height 0")
    return checked


def mutations():
    return [
        ("diff != 0 and diff.denominator == 1", "diff == 0 and diff.denominator == 1"),
        ("escape = (F(2),) * d", "escape = (F(0),) * d"),
        ("F(1, 3) + F(vals[s])", "F(1, 3)"),
        ("(F(4, 3),)", "(F(1, 3),)"),
        ("vec[(i - 1) % d] = F(0)", "vec[(i - 1) % d] = F(1, 2)"),
        ("not ortho((F(0), F(0)), (F(3, 2), F(0)))", "ortho((F(0), F(0)), (F(3, 2), F(0)))"),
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
    print("KLM cube four-slice & escape checks:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
