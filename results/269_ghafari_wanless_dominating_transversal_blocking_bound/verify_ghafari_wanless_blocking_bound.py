"""Independent exact verifier for Ghafari-Wanless 2607.17547v2 blocking-set bound & L5 audit."""
import itertools as it
import os
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def check_core():
    latin = ("01234", "10342", "23401", "34120", "42013")
    diff_set = {(r, c) for r, c in it.product(range(5), repeat=2) if (r + c) % 5 != int(latin[r][c])}
    require(len(diff_set) == 8, "diff_size")
    tab = {}
    for p in it.permutations(range(5)):
        if len({latin[i][v] for i, v in enumerate(p)}) != 5:
            continue
        tr = set(enumerate(p))
        blk = tr | diff_set
        counts = [sum(r == a for r, c in blk) for a in range(5)]
        counts += [sum((c - k * r) % 5 == a for r, c in blk) for k, a in it.product(range(5), repeat=2)]
        require(min(counts) > 0, "not_blocking")
        t_inter = len(tr & diff_set)
        require(len(diff_set) >= 5 - 1 + t_inter, "bound_fail")
        tab[p] = (t_inter, len(blk))
    require(tab == {(3, 0, 2, 4, 1): (2, 11), (4, 0, 1, 3, 2): (2, 11), (2, 0, 3, 1, 4): (0, 13)}, "tab_exact")
    require(set.intersection(*(set(enumerate(p)) for p in tab)) == {(1, 0)}, "common_cell")

    perms = list(it.permutations(range(5)))
    grid = Counter()
    for rp in perms:
        if rp[:2] != (0, 1):
            continue
        for cp in perms:
            if cp[0] != 0:
                continue
            mat = [[0] * 5 for _ in rp]
            for i, j in it.product(range(5), repeat=2):
                mat[(rp[i] + cp[j]) % 5][int(latin[i][j])] += 1
            for sig in perms:
                grid[25 - sum(mat[x][sig[x]] for x in range(5))] += 1
    require(sum(grid.values()) == 17280 and min(grid) == 8 and grid[8] == 18, "autotopy_min")
    return len(diff_set), min(grid), grid[8]


MUTANTS = [
    ('"34120"', '"34210"'),
    ("(r + c) % 5 != int", "(r - c) % 5 != int"),
    ("len(diff_set) >= 5 - 1 + t_inter", "len(diff_set) >= 5 + 4 + t_inter"),
    ("min(counts) > 0", "min(counts) > 1"),
    ("grid[8] == 18", "grid[8] == 19"),
    ("25 - sum(mat[x][sig[x]] for x in range(5))", "24 - sum(mat[x][sig[x]] for x in range(5))"),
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
    print("Ghafari-Wanless blocking bound OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
