"""Independent exact verifier for Borhani-Martin 2612.15392v1 Rem. 7.3 Q3 quaternion filtration."""
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def q_mul(x, y):
    # Basis (1, i, j, k=ij) with i^2 = -1, j^2 = 3, ij = -ji = k, k^2 = 3
    a0, a1, a2, a3 = x
    b0, b1, b2, b3 = y
    return (
        (a0 * b0 - a1 * b1 + 3 * a2 * b2 + 3 * a3 * b3) % 9,
        (a0 * b1 + a1 * b0 - 3 * a2 * b3 + 3 * a3 * b2) % 9,
        (a0 * b2 + a1 * b3 + a2 * b0 - a3 * b1) % 3,
        (a0 * b3 - a1 * b2 + a2 * b1 + a3 * b0) % 3,
    )


def q_inv(x):
    # For norm 1 mod 9: inverse is conjugate (a0, -a1, -a2, -a3)
    return (x[0] % 9, (-x[1]) % 9, (-x[2]) % 3, (-x[3]) % 3)


def check_core():
    units = []
    for a, b, c, d in itertools.product(range(9), range(9), range(3), range(3)):
        norm = a * a + b * b - 3 * (c * c + d * d)
        if norm % 9 == 1:
            units.append((a, b, c, d))
    g1 = [v for v in units if v[0] % 3 == 1 and v[1] % 3 == 0]
    g2 = [v for v in g1 if v[2:] == (0, 0)]
    require((len(units), len(g1), len(g2)) == (108, 27, 3), "filtration_sizes")
    require((7, 0, 1, 0) in g1 and (1, 0, 0, 0) in g2, "witness_membership")

    # Verify commutator descent [G0, G0] <= G1 and [G1, G1] <= G2 directly in G over G3
    g1_set = set(g1)
    g2_set = set(g2)
    e = (1, 0, 0, 0)
    non_comm_g0 = 0
    for x in units[:18]:
        require(q_mul(x, q_inv(x)) == e, "inv_check")
        for y in units[:18]:
            comm = q_mul(q_mul(x, y), q_mul(q_inv(x), q_inv(y)))
            require(comm in g1_set, "g0_comm_descent")
            if comm != e:
                non_comm_g0 += 1
    require(non_comm_g0 > 0, "nonabelian_mod_m3")
    for x in g1:
        for y in g1:
            comm = q_mul(q_mul(x, y), q_mul(q_inv(x), q_inv(y)))
            require(comm in g2_set, "g1_comm_descent")
    return len(units), len(g1), len(g2), non_comm_g0


MUTANTS = [
    ("a * a + b * b - 3 * (c * c + d * d)", "a * a + b * b + 3 * (c * c + d * d)"),
    ("v[2:] == (0, 0)", "v[2:] == (0, 1)"),
    ("v[0] % 3 == 1 and v[1] % 3 == 0", "v[0] % 3 == 0 and v[1] % 3 == 0"),
    ("non_comm_g0 > 0", "non_comm_g0 == 0"),
    ("(len(units), len(g1), len(g2)) == (108, 27, 3)", "(len(units), len(g1), len(g2)) == (108, 27, 9)"),
    ("(a0 * b0 - a1 * b1 + 3 * a2 * b2 + 3 * a3 * b3) % 9",
     "(a0 * b0 + a1 * b1 + 3 * a2 * b2 + 3 * a3 * b3) % 9"),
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
    print("Borhani-Martin Rem7.3 Q3 quaternion OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
