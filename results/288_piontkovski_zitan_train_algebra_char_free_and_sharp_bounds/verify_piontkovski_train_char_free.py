"""Independent exact verifier for Piontkovski-Zitan 2612.40168v1 char!=2 identity & sharp bounds."""
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def step(state, t):
    a, b, g, d, f = state
    return (a + t, b + a * a, g + 2 * a * (b + d), d + 2 * (b * g - a * f), f + 2 * b * d)


def check_core():
    # Unisolvent Cartesian grid certifying exact polynomial identity in Z[a, t, b, g, d, f]
    # Individual degrees <= (5, 3, 2, 1, 1, 1) -> 7 x 7 x 3 x 3 x 3 x 3 = 3969 grid points
    grid_pts = 0
    for a, t in itertools.product(range(7), repeat=2):
        for b, g, d, f in itertools.product(range(3), repeat=4):
            s0 = (a, b, g, d, f)
            s1 = step(s0, t)
            s2 = step(s1, t)
            s3 = step(s2, t)
            a1, b1, _, d1, _ = s1
            delta3 = s3[3] - 3 * s2[3] + 3 * d1 - d
            rest = 4 * a * a * a1 * b1 + 4 * a * a * a * (b1 + b)
            rest += t * (2 * (2 * a + t) * s2[2] + 4 * b1 * (b1 - d1))
            require(delta3 == 4 * a * a * a1 * d1 + rest, "delta3_id")
            grid_pts += 1

    # Verify initial d_3 leading alpha^5 coefficient equals 8 at tau=0
    # At tau=0: s0=(a,0,0,0,0), s1=(a,a^2,0,0,0), s2=(a,2a^2,2a^3,0,0), s3 has d3 = 2*(2a^2)*(2a^3) = 8*a^5
    for alpha in range(1, 8):
        s = (alpha, 0, 0, 0, 0)
        for _ in range(3):
            s = step(s, 0)
        require(s[3] == 8 * pow(alpha, 5), "d3_leading_8")

    # Verify sharp triangular degree doubling 2^(m-1) for m = 1..10
    for m in range(1, 11):
        degs = [1] * m
        for k in range(m + 1):
            require(max(degs) == pow(2, min(k, m - 1)), "tri_sharp")
            degs = [degs[0]] + [2 * x for x in degs[:-1]]
    return grid_pts


MUTANTS = [
    ("2 * (b * g - a * f)", "2 * (b * g + a * f)"),
    ("[2 * x for x in degs[:-1]]", "[3 * x for x in degs[:-1]]"),
    ("4 * a * a * a1 * d1 + rest", "2 * a * a * a1 * d1 + rest"),
    ("s[3] == 8 * pow(alpha, 5)", "s[3] == 4 * pow(alpha, 5)"),
    ("4 * b1 * (b1 - d1)", "4 * b1 * (b1 + d1)"),
    ("2 * a * (b + d)", "2 * a * (b - d)"),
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
    print("Piontkovski-Zitan char!=2 & sharp bounds OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
