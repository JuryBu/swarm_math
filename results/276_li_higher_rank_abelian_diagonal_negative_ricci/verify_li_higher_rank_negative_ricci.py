"""Independent exact verifier for Li 2611.40752v1 Sec. 8 higher-rank abelian negative Ricci criterion."""
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as F


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def check_core():
    # Exact 10-dimensional full 100-entry Koszul Ricci tensor verification
    n = 10
    c = [[[F(0) for _ in range(n)] for _ in range(n)] for _ in range(n)]
    rules = [
        (0, 8, 1, 1), (0, 1, 8, -1), (0, 1, 9, F(1, 50)), (8, 1, 0, F(-1, 100)),
        (2, 8, 9, F(1, 25)), (2, 9, 9, 2), (2, 7, 7, 4),
    ]
    for x, y in ((3, 4), (5, 6)):
        rules.extend([(2, x, x, -1), (2, y, y, 5), (x, y, 7, 7)])
    for i, j, k, val in rules:
        c[i][j][k] = F(val)
        c[j][i][k] = F(-val)
    g = [[[F(c[i][j][k] - c[j][k][i] + c[k][i][j], 2) for k in range(n)] for j in range(n)] for i in range(n)]
    diag = [
        F(3, 20000), F(41, 4000), F(90001, 1250), F(21, 2), F(189, 2),
        F(21, 2), F(189, 2), F(7, 1), F(217, 20000), F(27999, 1000),
    ]
    neg_ric = [[F(0)] * n for _ in range(n)]
    for j, k in itertools.product(range(n), repeat=2):
        val = sum(
            g[j][k][l] * g[i][l][i] - g[i][k][l] * g[j][l][i] - c[i][j][l] * g[l][k][i]
            for i, l in itertools.product(range(n), repeat=2)
        )
        neg_ric[j][k] = -val
        target = diag[j] if j == k else F(33, 100) * int({j, k} == {8, 9})
        require(neg_ric[j][k] == target, "ric_entry")
    det89 = neg_ric[8][8] * neg_ric[9][9] - neg_ric[8][9] * neg_ric[9][8]
    require(det89 == F(3897783, 20000000) and det89 > 0, "block89_det")

    # Rank-2 abelian complement A = R^2 acting faithfully on two 3D Heisenberg blocks
    # Block 1: mu=(-1, 3), nu=(3, -1), lam=(2, 2); Block 2: mu=(4, -1), nu=(-1, 4), lam=(3, 3)
    # At H0 = (1, 1): Block 1 mu=2, nu=2, lam=4 > 0; Block 2 mu=3, nu=3, lam=6 > 0
    for h0 in [(1, 1), (2, 3)]:
        b1 = (h0[0] * (-1) + h0[1] * 3, h0[0] * 3 + h0[1] * (-1))
        b2 = (h0[0] * 4 + h0[1] * (-1), h0[0] * (-1) + h0[1] * 4)
        require(sum(b1) > max(0, -b1[0], -b1[1]) and sum(b2) > max(0, -b2[0], -b2[1]), "rank2_surplus")
    return n, det89.numerator


MUTANTS = [
    ("(2, 8, 9, F(1, 25))", "(2, 8, 9, F(2, 25))"),
    ("(x, y, 7, 7)", "(x, y, 7, 6)"),
    ("c[i][j][k] - c[j][k][i] + c[k][i][j]", "c[i][j][k] + c[j][k][i] + c[k][i][j]"),
    ("F(33, 100)", "F(34, 100)"),
    ("F(3897783, 20000000)", "F(3897782, 20000000)"),
    ("F(90001, 1250)", "F(90000, 1250)"),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == "--probe":
        try:
            check_core()
        except ValueError:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    res = check_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    head, tail = src.split(chr(10) + "MUTANTS = [", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(MUTANTS):
            require(head.count(old) == 1 and old != new, "anchor_" + str(idx))
            mut = head.replace(old, new) + chr(10) + "MUTANTS = [" + tail
            f = pathlib.Path(tmp).joinpath("m" + str(idx) + ".py")
            f.write_bytes(mut.encode("ascii"))
            for fl in ([], ["-O"]):
                r = subprocess.run([sys.executable, "-B", "-S"] + fl + [os.fspath(f), "--probe"],
                                   capture_output=True, timeout=60)
                require((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""),
                        "survivor_" + str(idx))
            killed += 1
    print("Li higher-rank abelian negative Ricci OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
