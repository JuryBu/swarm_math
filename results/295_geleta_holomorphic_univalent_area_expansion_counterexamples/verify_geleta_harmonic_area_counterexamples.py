"""Independent exact verifier for Geleta 2601.14717v1 holomorphic area counterexamples."""
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def check_core():
    # 1) Mobius counterexamples at r = 4 over 5 and surjective r = 1
    a, eps = Q(1, 2), Q(1, 4)
    for r, want in ((Q(4, 5), Q(36864, 30625)), (Q(1, 1), Q(2304, 1225))):
        def mob(z):
            return r * (z - a) * pow(1 - a * z, -1)
        ratio = pow((mob(a + eps) - mob(a - eps)) * pow(2 * eps, -1), 2)
        require(ratio == want and ratio > 1, "mobius_area")

    # 2) Origin-fixing polynomial f(z) = (2z + z^2) over 3 on K = B(3 over 4, 1 over 8)
    z0, rad = Q(3, 4), Q(1, 8)
    j_min = Q(4, 9) * pow(1 + z0 - rad, 2)
    j_mean = Q(4, 9) * (pow(1 + z0, 2) + rad * rad * Q(1, 2))
    require(j_min == Q(169, 144) and j_min > 1 and j_mean == Q(131, 96), "subdisk_jacobian")

    # 3) Convex origin-star-shaped sector rho = 9 over 10, |theta| <= pi over 6
    rho = Q(9, 10)
    c0 = -Q(5, 18) + rho * rho * Q(1, 9)
    c1 = Q(8, 27) * rho
    require(c0 == -Q(169, 900) and c1 == Q(4, 15), "sector_coeffs")
    # Strict pointwise positivity for cos(theta) >= sqrt(3) over 2: 4*c0^2 < 3*c1^2
    require(c0 < 0 < c1 and 4 * c0 * c0 < 3 * c1 * c1, "pointwise_sector_pos")
    # Using pi < 4 and c0 < 0 gives exact rational area excess lower bound 33 over 2500 > 0
    excess_lb = rho * rho * (c1 + Q(4, 3) * c0)
    require(excess_lb == Q(33, 2500) and excess_lb > 0, "sector_excess")
    return j_min, excess_lb


MUTANTS = [
    ("pow(1 - a * z, -1)", "pow(1 + a * z, -1)"),
    ("rad * rad * Q(1, 2)", "rad * rad"),
    ("c0 = -Q(5, 18) + rho * rho * Q(1, 9)", "c0 = -Q(5, 18) - rho * rho * Q(1, 9)"),
    ("4 * c0 * c0 < 3 * c1 * c1", "4 * c0 * c0 < c1 * c1"),
    ("Q(33, 2500)", "Q(35, 2500)"),
    ("Q(169, 144)", "Q(169, 145)"),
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
    print("Geleta holomorphic area counterexamples OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
