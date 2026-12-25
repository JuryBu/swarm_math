"""Independent exact verifier for Jankiewicz-Miri 2610.37641v1 all-parameter RACG virtual fibering."""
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
    checked = 0
    for n in range(1, 11):
        for k in range(1, n + 1):
            base = set(range(n))
            right = [frozenset(c) for c in itertools.combinations(base, k)]
            edges = sum(len(s) for s in right)
            chi4 = 4 - 2 * (n + len(right)) + edges
            require(chi4 == 4 - 2 * n + (k - 2) * math.comb(n, k), "euler_id")
            if (n, k) == (1, 1):
                require(chi4 == 1, "finite_11")
            elif k <= 2 or n == k:
                require((chi4 == 0) == ((n, k) == (2, 2)) and chi4 <= 0, "neg_branch")
            else:
                j = 4 if k == 3 else 2
                blocks = [frozenset(c) for c in itertools.combinations(base, j)]
                cover = {a: {s for s in right if (s <= a if j == 4 else a <= s)} for a in blocks}
                require(set.union(*cover.values()) == set(right), "full_cover")
                if j == 2:
                    require(all(len(cover[a]) >= 3 for a in blocks), "k2m_inf")
                todo, seen = [blocks[0]], {blocks[0]}
                while todo:
                    a = todo.pop()
                    for b in blocks:
                        if b not in seen and len(a & b) == j - 1:
                            require(len(a & b) >= 2 or len(cover[a] & cover[b]) >= 2, "inf_inter")
                            seen.add(b)
                            todo.append(b)
                require(seen == set(blocks), "johnson_conn")
            checked += 1
    return checked


MUTANTS = [
    ("chi4 = 4 - 2 * (n + len(right)) + edges", "chi4 = 3 - 2 * (n + len(right)) + edges"),
    ("len(a & b) == j - 1", "len(a & b) == j"),
    ("j = 4 if k == 3 else 2", "j = 2 if k == 3 else 2"),
    ("all(len(cover[a]) >= 3 for a in blocks)", "all(len(cover[a]) >= 4 for a in blocks)"),
    ("(chi4 == 0) == ((n, k) == (2, 2))", "(chi4 == 0) == ((n, k) == (2, 1))"),
    ("len(cover[a] & cover[b]) >= 2", "len(cover[a] & cover[b]) >= 99"),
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
    print("Jankiewicz-Miri RACG virtual fibering OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
