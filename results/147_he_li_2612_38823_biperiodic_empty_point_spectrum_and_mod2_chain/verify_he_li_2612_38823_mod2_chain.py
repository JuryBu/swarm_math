from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import sys


class Mismatch(Exception):
    pass


def need(cond, tag):
    if not cond:
        raise Mismatch(tag)


CYC = ("APBHK", "KDC", "BQEFG", "QACDE", "BGIH", "KHIFED", "AKC", "FIG")
BR = ("111101", "111000", "110011", "100001", "001010", "101101")


def build_tile_matrix():
    owners = {}
    for idx, face in enumerate(CYC):
        for a, b in zip(face, face[1:] + face[:1]):
            owners.setdefault(tuple(sorted((a, b))), []).append(idx)
    mat = [0] * 8
    for idx, face in enumerate(CYC):
        mat[idx] = (len(face) % 2) << idx
    internal = 0
    for grp in owners.values():
        if len(grp) == 2:
            i, j = grp
            mat[i] ^= 1 << j
            mat[j] ^= 1 << i
            internal += 1
    need(internal == 15, "internal edges")
    return mat


def apply_u(x):
    w = 114
    return x ^ (w if bin(x & w).count("1") % 2 else 0)


def apply_mat(rows, vec):
    return sum((bin(row & vec).count("1") % 2) << i for i, row in enumerate(rows))


def check_decoupling():
    mat = build_tile_matrix()
    blk = [3, 3] + [int(row[::-1], 2) << 2 for row in BR]
    for x in range(256):
        need(apply_u(apply_u(x)) == x, "involution")
        need(apply_u(apply_mat(mat, apply_u(x))) == apply_mat(blk, x), "similarity")
    need([apply_u(1 << i) for i in (0, 2, 3)] == [1, 4, 8], "ports")
    return blk


def twisted_det_mod2(rows):
    entries = {}
    for i, row in enumerate(rows):
        for j in range(8):
            pol = set()
            if (row >> j) & 1:
                pol.add((0, 0))
            if i == j:
                pol.add((1, 0))
            entries[i, j] = pol
    for i, j, power in ((0, 2, 0), (2, 0, 0), (0, 3, -1), (3, 0, 1)):
        entries[i, j].symmetric_difference_update({(0, power)})
    states = {0: {(0, 0)}}
    for i in range(8):
        nxt = {}
        for mask, vals in states.items():
            for j in range(8):
                bit = 1 << j
                if bit & mask:
                    continue
                dest = nxt.setdefault(mask | bit, set())
                for h, k in entries[i, j]:
                    dest.symmetric_difference_update((a + h, b + k) for a, b in vals)
        states = nxt
    return states[255]


def run_suite():
    blk = check_decoupling()
    det = twisted_det_mod2(blk)
    need(det == {(8, 0), (5, 1), (5, -1), (0, 1), (0, -1)}, "twisted det")


MUTANTS = (
    ('"APBHK", "KDC"', '"APBHK", "KDB"'),
    ("len(face) % 2", "(len(face) + 1) % 2"),
    ("mat[j] ^= 1 << i", "mat[j] ^= 1 << j"),
    ("w = 114", "w = 112"),
    ("x & w", "x | w"),
    ("int(row[::-1], 2)", "int(row, 2)"),
    ("(0, 3, -1)", "(0, 3, 0)"),
    ("(3, 0, 1)", "(3, 0, 2)"),
    ("pol.add((1, 0))", "pol.add((2, 0))"),
    ("a + h, b + k", "a + h, b - 2 * k"),
)


def audit_source(raw):
    need(all(x < 128 for x in raw) and 13 not in raw, "ascii-lf")
    need(all(len(line) <= 115 for line in raw.splitlines()), "width")
    need(bytes([47]) not in raw and bytes([92]) not in raw, "slash")
    need(bytes([42, 42]) not in raw, "power")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if "--worker" in sys.argv[1:]:
        try:
            run_suite()
        except Mismatch as exc:
            print("REJECT", exc)
            raise SystemExit(7)
        raise SystemExit(0)
    raw = Path(__file__).read_bytes()
    audit_source(raw)
    run_suite()
    text = raw.decode("ascii")
    head, sep, tail = text.partition("MUTANTS =")
    with TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(MUTANTS, 1):
            need(head.count(old) == 1, "anchor-" + str(idx))
            mut_path = Path(tmp).joinpath("mut_" + str(idx) + ".py")
            mut_path.write_bytes((head.replace(old, new, 1) + sep + tail).encode("ascii"))
            res = []
            for flags in ([], ["-O"]):
                proc = run(
                    [sys.executable, "-B", "-S"] + flags + [str(mut_path), "--worker"],
                    capture_output=True,
                    timeout=60,
                )
                need(proc.returncode == 7 and proc.stderr == b"", "kill-" + str(idx))
                res.append(proc.stdout)
            need(res[0] == res[1] and res[0].startswith(b"REJECT "), "dual-" + str(idx))
    print("HE_LI_38823_VERIFIED mutants=" + str(len(MUTANTS)))


if __name__ == "__main__":
    main()
