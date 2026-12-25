"""Independent exact verifier for ICM 2026 Iyengar Q2.5 on non-CI Example 6.9 (2502.12868v1)."""
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def mm(a, b):
    return [[dot(row, col) for col in zip(*b)] for row in a]


def madd(a, b, sign=1):
    return [[x + sign * y for x, y in zip(r, s)] for r, s in zip(a, b)]


def check_core():
    # Evaluate over dual numbers (x,y,z)^2 = 0 by testing each linear direction x, y, z independently
    checked = 0
    for key in range(3):
        x, y, z = [int(key == j) for j in range(3)]
        zero = [[0] * 3 for _ in range(3)]

        def unit(r, c, val=1):
            m = [row[:] for row in zero]
            m[r][c] = val
            return m

        eye = [[int(i == j) for j in range(3)] for i in range(3)]
        d_mat = [[0, 0, 0], [y, z, 0], [-x, -y, 0]]
        u_map = [
            (unit(1, 0), [[0, x, y], [0, 0, 0], [0, 0, 0]]),
            (unit(2, 1), [[0, 0, -y], [0, 0, x], [0, 0, 0]]),
        ]
        v_map = [
            (unit(2, 0), [[0, y, z], [0, 0, 0], [0, 0, 0]]),
            (unit(2, 0, -1), [[0, 0, -z], [0, 0, y], [0, 0, 0]]),
        ]
        for mp in (u_map, v_map):
            require(mm(d_mat, mp[1][0]) == mm(mp[0][0], d_mat), "chain_map")
        pairs = [
            (u_map, u_map, x, unit(0, 2)),
            (u_map, v_map, y, unit(1, 2)),
            (v_map, u_map, y, unit(0, 1, -1)),
            (v_map, v_map, z, unit(1, 1, -1)),
        ]
        for ma, mb, tgt, h_mat in pairs:
            for deg in (0, 1):
                aa, ab = ma[deg]
                ba, bb = mb[deg]
                require(mm(aa, ba) == zero, "const_quad_zero")
                lhs = madd(mm(aa, bb), mm(ab, ba))
                rhs = mm(d_mat, h_mat) if deg == 0 else mm(h_mat, d_mat)
                require(lhs == madd(rhs, eye, tgt), "homotopy_eq")
                checked += 1
    return checked


MUTANTS = [
    ("[[0, 0, 0], [y, z, 0], [-x, -y, 0]]", "[[0, 0, 0], [y, z, 0], [x, -y, 0]]"),
    ("unit(1, 1, -1)", "unit(1, 1, 1)"),
    ("unit(0, 2)", "unit(0, 2, -1)"),
    ("unit(1, 2)", "unit(1, 2, -1)"),
    ("unit(2, 0, -1)", "unit(2, 0, 1)"),
    ("madd(rhs, eye, tgt)", "madd(rhs, eye, -tgt)"),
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
    print("Iyengar ICM2026 Q2.5 Ex6.9 freeness OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
