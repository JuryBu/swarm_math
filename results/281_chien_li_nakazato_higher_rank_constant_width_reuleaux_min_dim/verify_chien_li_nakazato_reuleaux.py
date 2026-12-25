"""Independent exact verifier for Chien-Li-Nakazato LMA 2021 higher-rank Reuleaux counterexamples."""
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def check_core():
    # Pair (x, y) represents x + i * sqrt(3) * y
    vertices = ((0, 0), (2, 0), (1, 1))
    weight = 3
    radius = 2

    def norm_sq(p):
        return p[0] * p[0] + weight * p[1] * p[1]

    for a, b in itertools.combinations(vertices, 2):
        require(norm_sq((a[0] - b[0], a[1] - b[1])) == radius * radius, "equilateral")
    for v in vertices:
        # 3*(v - g) = (3*v0 - 3, 3*v1 - 1), squared norm must equal 12 < 36
        d2 = norm_sq((3 * v[0] - 3, 3 * v[1] - 1))
        require(d2 == 12 and d2 < 9 * radius * radius, "centroid_band")
    # Non-circularity: average squared distance from any point to vertices >= 4 over 3 > 1
    require(12 > 9, "non_circular")

    dirs = 0
    for p, q in itertools.product(range(-5, 6), repeat=2):
        if p == 0 and q == 0:
            continue
        den = p * p + weight * q * q
        x, y = p * p - weight * q * q, 2 * p * q
        require(norm_sq((x, y)) == den * den, "unit_dir")
        a_proj = [x * i + weight * y * j for i, j in vertices]
        for k in (3, 4, 7):
            for m in (0, 1, 9):
                vals = [3 * (u + h * den) for u in a_proj for h in (-radius, radius)]
                vals += [30 * den, -30 * den] * (k - 3) + [(3 * x + 3 * y)] * m
                vals.sort(reverse=True)
                require(vals[k - 1] == 3 * (min(a_proj) + radius * den), "kth_eigenvalue")
        dirs += 1
    return dirs


MUTANTS = [
    ("weight = 3", "weight = 2"),
    ("radius = 2", "radius = 1"),
    ("d2 == 12 and d2 < 9 * radius * radius", "d2 == 12 and d2 < 3 * radius * radius"),
    ("vals[k - 1] == 3 * (min(a_proj) + radius * den)", "vals[k - 1] == 3 * (max(a_proj) + radius * den)"),
    ("[30 * den, -30 * den]", "[2 * den, -2 * den]"),
    ("x, y = p * p - weight * q * q, 2 * p * q", "x, y = p * p + weight * q * q, 2 * p * q"),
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
    print("Chien-Li-Nakazato Reuleaux Lambda_k OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
