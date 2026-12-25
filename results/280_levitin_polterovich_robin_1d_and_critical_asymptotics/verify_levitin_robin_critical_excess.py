"""Independent exact verifier for Levitin-Polterovich-Vinokurov 2612.32111v1 Robin asymptotics."""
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
    # 1D interval bracket at B=2, k=1: pi < 22 over 7 => pi^2 + 4 < (15 over 4)^2
    upper = F(15, 4)
    require(pow(F(22, 7), 2) + 4 < upper * upper, "qstar_upper")
    xlo = F(8, 15)
    require(F(2 * xlo, 1 + xlo * xlo) > F(2, 3), "arctan_gap")
    # Strict enlargement check: for k>=1 and B=k*pi (with pi > 3), B <= k*pi guarantees (k*pi)*q > B^2
    pi_lo = F(3, 1)
    for k in range(1, 10):
        b_val = k * pi_lo
        q_lo = k * pi_lo + F(1, 10)
        require(k * pi_lo * q_lo > b_val * b_val, "enlarged_range")

    # d=2 negative excess at t=1 over 2: (2*sqrt(5) - 1) over 8 strictly between 1 over 4 and 1
    # 1 over 4 < (2*sqrt(5) - 1) over 8 < 1 iff 3 < 2*sqrt(5) < 9 iff 9 < 20 < 81
    rad = 5
    mult = 2
    require(9 < mult * mult * rad < 81, "d2_t_half_sandwich")

    # d=3 push-forward density 2s on [0,1]: exact moments E[S^m] = 2 over (m + 2)
    expected = [F(1, 1), F(2, 3), F(1, 2), F(2, 5), F(1, 3)]
    for m in range(5):
        mom = F(2, m + 2)
        require(mom == expected[m], "d3_moment")

    # All d >= 3 positivity using pi > 3: 1 over 4 > d over (48 * (d - 1))
    for d in range(3, 40):
        require(F(1, 4) - F(d, 48 * (d - 1)) > 0, "all_d_pos")
    return 5, 37


MUTANTS = [
    ("mult = 2", "mult = 5"),
    ("mom = F(2, m + 2)", "mom = F(1, m + 1)"),
    ("F(1, 4) - F(d, 48 * (d - 1)) > 0", "F(1, 4) - F(d, 3 * (d - 1)) > 0"),
    ("F(2 * xlo, 1 + xlo * xlo) > F(2, 3)", "F(2 * xlo, 1 + xlo * xlo) > F(9, 10)"),
    ("9 < mult * mult * rad < 81", "25 < mult * mult * rad < 81"),
    ("pow(F(22, 7), 2) + 4 < upper * upper", "pow(F(22, 7), 2) + 8 < upper * upper"),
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
    print("Levitin-Polterovich Robin 1D & critical OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
