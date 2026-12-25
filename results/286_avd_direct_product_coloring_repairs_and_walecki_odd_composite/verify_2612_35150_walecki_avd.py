"""Independent exact verifier for arXiv:2612.35150v2 AVD coloring repairs & Walecki antipodal partition."""
import collections
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def check_core():
    # 1) r=1 bipartite double-cover 4-AVD total coloring for all m in [3, 35]
    for m in range(3, 36):
        stars = collections.defaultdict(list)
        for u, p in itertools.product(range(m), (0, 1)):
            a, b = (u, p), ((u + 1) % m, 1 - p)
            col = p + 1
            stars[a].append(col)
            stars[b].append(col)
        for (u, p), s in stars.items():
            require(sorted(s) == [1, 2], "double_cover")
            nb = ((u + 1) % m, 1 - p)
            require(set(s + [3 + p]) != set(stars[nb] + [4 - p]), "avd_r1")

    # 2) Composite modulus period obstruction: (1, 3) in Z5 x Z9 has period 15 != 45
    require(divmod(5 * 9, math.gcd(9, 3))[0] == 15, "composite_period")

    # 3) Exact 7-color AVD base coloring of K5
    ov = {(0, 3): 6, (2, 4): 6, (3, 4): 7}
    missing = []
    for a in range(5):
        at = [a + 1] + [ov.get(tuple(sorted((a, b))), 1 + 3 * (a + b) % 5) for b in range(5) if a != b]
        require(len(set(at)) == 5, "k5_proper")
        missing.append(set(range(1, 8)).difference(at))
    require(missing[1] & missing[2] == {7} and missing[3] & missing[0] == {5}, "k5_bridges")

    # 4) Walecki Hamiltonian partition & rainbow antipodal matching for odd n = 2s + 1 (s = 3..12)
    tested_odd = 0
    for s in range(3, 13):
        n = 2 * s + 1
        edges = set()
        used_verts = set()
        for a in range(s):
            cyc = [2 * s, a]
            for j in range(1, s):
                cyc += [(a - j) % (2 * s), (a + j) % (2 * s)]
            cyc.append((a - s) % (2 * s))
            diam = []
            for i, v in enumerate(cyc):
                w = cyc[(i + 1) % n]
                e = tuple(sorted((v, w)))
                require(e not in edges, "walecki_disjoint")
                edges.add(e)
                if 2 * s not in e and abs(v - w) == s:
                    diam.append(e)
            require(len(diam) == 1 and not used_verts.intersection(diam[0]), "antipodal_matching")
            used_verts.update(diam[0])
        require(len(edges) == n * s and len(used_verts) == 2 * s, "walecki_full")
        tested_odd += 1
    return tested_odd


MUTANTS = [
    ("col = p + 1", "col = 1"),
    ("(2, 4): 6", "(2, 4): 5"),
    ("abs(v - w) == s", "abs(v - w) == s - 1"),
    ("missing[1] & missing[2] == {7}", "missing[1] & missing[2] == {6}"),
    ("cyc.append((a - s) % (2 * s))", "cyc.append((a - s + 1) % (2 * s))"),
    ("divmod(5 * 9, math.gcd(9, 3))[0] == 15", "divmod(5 * 9, math.gcd(9, 3))[0] == 45"),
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
    print("AVD direct product & Walecki odd-composite OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
