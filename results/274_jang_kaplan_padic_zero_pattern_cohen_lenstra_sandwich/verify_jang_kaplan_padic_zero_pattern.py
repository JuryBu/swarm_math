"""Independent exact verifier for Jang-Kaplan-Lee-Yu 2606.06993v1 Conj. 1.6 finite moments & Hall bound."""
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


def pop(a):
    return bin(a).count("1")


def hall_surplus(cols, n):
    gaps = []
    full = (1 << n) - 1
    for mask in range(1, 1 << n):
        u = 0
        for j, col in enumerate(cols):
            if (mask >> j) & 1:
                u |= col
        if u != full:
            gaps.append(pop(u) - pop(mask))
    return min(gaps) if gaps else n


def check_core():
    patterns = 0
    for n in (2, 3):
        full = (1 << n) - 1
        vals = range(1 << n)
        for cols in itertools.product(vals, repeat=n):
            delta = hall_surplus(cols, n)
            opts = [[v for v in vals if (v & c) == v] for c in cols]
            samples = math.prod(map(len, opts))
            invert = moment = 0
            for mat in itertools.product(*opts):
                zeros = sum(all(pop(y & x) % 2 == 0 for x in mat) for y in range(1, full + 1))
                invert += int(zeros == 0)
                moment += zeros
            scaled = sum(1 << (n - sum(bool(y & c) for c in cols)) for y in range(1, full + 1))
            require(moment * (1 << n) == samples * scaled, "moment_id")
            if all(c == full for c in cols):
                require(scaled == full and delta == n, "dense_less_than_one")
            if delta < 0:
                require(invert == 0, "hall_singularity")
            if 0 <= delta < n:
                dense = math.prod((1 << n) - (1 << j) for j in range(n))
                denom = (1 << (delta + 2)) - 1
                require(invert * denom * (1 << (n * n)) <= dense * (denom - 1) * samples, "necessity_bound")
            patterns += 1
    return patterns


MUTANTS = [
    ("sum(bool(y & c) for c in cols)", "sum(not bool(y & c) for c in cols)"),
    ("denom = (1 << (delta + 2)) - 1", "denom = 1"),
    ("pop(y & x) % 2 == 0", "pop(y & x) % 2 != 0"),
    ("pop(u) - pop(mask)", "pop(u) - pop(mask) - 1"),
    ("if delta < 0:", "if delta <= 0:"),
    ("moment * (1 << n) == samples * scaled", "moment * (1 << n) == samples * (scaled + 1)"),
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
    print("Jang-Kaplan p-adic zero-pattern CL OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
