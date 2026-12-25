"""Independent exact verifier for Scoville 2604.18172v1 Conj. 28 minimal n=4 disproof."""
import math
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def matchings(n, delete):
    verts = list(range(1, 1 << n))
    edges = [
        (a, b) for a in verts for b in verts
        if a != b and (a & b) == a and not (a ^ b) & ((a ^ b) - 1)
    ]
    edges = [(a, b) for a, b in edges if a not in delete and b not in delete]
    faces = []

    def walk(idx, used, face):
        faces.append(face)
        for i in range(idx, len(edges)):
            a, b = edges[i]
            if a not in used and b not in used:
                walk(i + 1, used | {a, b}, face + (i,))

    walk(0, set(), ())
    return faces


def fv(f):
    return tuple(sum(len(s) == j for s in f) for j in range(1, max(map(len, f)) + 1))


def red_betti_mod2(f):
    cells = [[s for s in f if len(s) == k] for k in range(max(map(len, f)) + 1)]
    ranks = [0]
    for prev, row in zip(cells, cells[1:]):
        loc = {s: 1 << i for i, s in enumerate(prev)}
        piv = {}
        for s in row:
            col = sum(loc[s[:i] + s[i + 1:]] for i in range(len(s)))
            while col and col.bit_length() in piv:
                col ^= piv[col.bit_length()]
            if col:
                piv[col.bit_length()] = col
        ranks.append(len(piv))
    ranks.append(0)
    return tuple(len(s) - ranks[i] - ranks[i + 1] for i, s in enumerate(cells))


def check_core():
    def rows(drop):
        verts = set(range(1, 32)) - set(drop)
        right = sorted(v for v in verts if bin(v).count("1") % 2 == 0)
        return right, [
            sum(1 << j for j, b in enumerate(right) if (a ^ b) in (1, 2, 4, 8, 16))
            for a in sorted(verts - set(right))
        ]

    # Path 1: exact bipartite subset DP for full, boundary, and link of 4-simplex
    vals = []
    for drop, target in (((), 1728), ((31,), -62592), ((31, 30), -12864)):
        right, ns = rows(drop)
        dp = {0: 1}
        for nbs in ns:
            nxt = dict(dp)
            for m, z in dp.items():
                free = nbs & ~m
                while free:
                    bit = free & -free
                    free -= bit
                    nxt[m | bit] = nxt.get(m | bit, 0) - z
            dp = nxt
        s = sum(dp.values())
        require(s == target, "dp_target")
        vals.append(s)
    require(vals[0] == vals[1] - 5 * vals[2] and -vals[0] != -vals[1], "cone_id_n4")

    # Path 2: independent 2^14 inclusion-exclusion over right side R of the link
    nr = len(right)
    total = 0
    for sub in range(1 << nr):
        k = bin(sub).count("1")
        poly = [1] + [0] * nr
        for row in ns:
            c = bin(row & sub).count("1")
            for j in range(nr, 0, -1):
                poly[j] += c * poly[j - 1]
        total += pow(-1, k) * sum(math.comb(nr - k, j - k) * poly[j] for j in range(k, nr + 1))
    require(total == -12864, "ie_link")

    # Small exact boundary checks for n=1, 2, 3 (N=2, 3, 4)
    for n_verts in (2, 3, 4):
        top = (1 << n_verts) - 1
        a, b, lnk = [matchings(n_verts, d) for d in (set(), {top}, {top, top - 1})]
        pol = lambda f: sum((-1 if len(s) % 2 else 1) for s in f)
        require(pol(a) == pol(b) - n_verts * pol(lnk), "small_cone_id")
        if n_verts == 2:
            require(fv(a) == (2,) and fv(b) == (), "n1_check")
        if n_verts == 3:
            require(fv(lnk) == (4, 3) and not any(red_betti_mod2(lnk)), "n2_link")
        if n_verts == 4:
            require(fv(lnk) == (21, 162, 570, 924, 612, 116), "n3_link_fv")
            require(red_betti_mod2(lnk) == (0, 0, 0, 0, 2, 2, 0), "n3_link_betti")
    return -vals[0], -vals[1], total


MUTANTS = [
    ("nxt[m | bit] = nxt.get(m | bit, 0) - z", "nxt[m | bit] = nxt.get(m | bit, 0) + z"),
    ("vals[0] == vals[1] - 5 * vals[2]", "vals[0] == vals[1] - 4 * vals[2]"),
    ("pow(-1, k) * sum(", "pow(1, k) * sum("),
    ("col ^= piv[col.bit_length()]", "col = 0"),
    ("pol(b) - n_verts * pol(lnk)", "pol(b) - (n_verts - 1) * pol(lnk)"),
    ("((31, 30), -12864)", "((31, 30), -12863)"),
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
    print("Scoville Conj28 n=4 disproof OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
