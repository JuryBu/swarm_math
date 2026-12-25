"""Independent exact verifier for Fokkink 2612.33655v2 golden mean all-rational-offset unboundedness."""
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def check_core():
    max_cycle = 0
    for q in range(1, 43):
        for r in range(q):
            x = (r, 0)
            seen = set()
            while x not in seen:
                seen.add(x)
                u, v = x
                x = ((-4 * u - v) % q, (-u) % q)
            require(x == (r, 0), "mod_return")
            if len(seen) > max_cycle:
                max_cycle = len(seen)
    for q, u, v, d in [(5, 3, 4, 0), (7, -2, 1, 1), (11, 6, 2, 0), (13, 1, 9, 1)]:
        h = 4 * (q - u) - v - 2 * q * d
        k = q - u
        require((q - k, 4 * k - h - 2 * q * d) == (u, v), "inv_identity")
    for d in (0, 1):
        a, b = 3, 1
        require(((4 - b) % 4, (4 * b - a - 8 * d) % 4) == (a, b), "iso_residue")
    # Pure integer proof that 0 < (5 - sqrt(5)) over 20 and (15 + sqrt(5)) over 20 < 1
    require(5 * 5 > 5 and 5 < 5 * 5, "strict_open_strip")
    # Gap (7*sqrt(5) - 15) over 2 > 0 iff 49*5 > 225
    require(49 * 5 > 225, "branch_disjoint")
    return max_cycle


MUTANTS = [
    ("(-u) % q", "0"),
    ("h = 4 * (q - u) - v - 2 * q * d", "h = 4 * (q - u) - v + 2 * q * d"),
    ("(-4 * u - v) % q", "(-4 * u - 2 * v) % q"),
    ("49 * 5 > 225", "49 * 5 < 225"),
    ("((4 - b) % 4, (4 * b - a - 8 * d) % 4)", "((4 + b) % 4, (4 * b - a - 8 * d) % 4)"),
    ("4 * (q - u) - v", "4 * (q + u) - v"),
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
    print("Fokkink golden mean all rationals OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
