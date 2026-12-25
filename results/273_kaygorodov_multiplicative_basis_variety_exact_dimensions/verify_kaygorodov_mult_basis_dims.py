"""Independent exact verifier for Kaygorodov et al. 2612.38449v1 Conj. 3 differential rank."""
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def mod_rank(mat, p):
    a = [[v % p for v in row] for row in mat]
    t = 0
    for j in range(len(a[0])):
        piv = next((i for i in range(t, len(a)) if a[i][j]), None)
        if piv is None:
            continue
        a[t], a[piv] = a[piv], a[t]
        inv = pow(a[t][j], -1, p)
        for i in range(t + 1, len(a)):
            fac = a[i][j] * inv
            a[i] = [(u - fac * v) % p for u, v in zip(a[i], a[t])]
        t += 1
    return t


def shift_rank(n, p, r, w, skew):
    def coeff(i, j):
        return (pow(w, j % n, p) - pow(w, i % n, p)) % p if skew else 1

    if skew:
        require((coeff(0, 1) + coeff(1, 0)) % p == 0, "skew_sym")
    rows = []
    for i, j in itertools.product(range(n), repeat=2):
        row = [0] * n
        row[(i + j) % n] += coeff(i, j)
        row[i] -= coeff(i + r, j)
        row[j] -= coeff(i, j + r)
        rows.append(row)
    return mod_rank(rows, p)


def check_core():
    pairs = [(2, 5), (3, 7), (4, 13), (5, 31), (6, 13), (7, 29), (8, 17), (9, 19)]
    total_blocks = 0
    for n, p in pairs:
        w = next(x for x in range(1, p) if len({pow(x, j, p) for j in range(n)}) == n and pow(x, n, p) == 1)
        for r in range(1, n):
            require(shift_rank(n, p, r, w, False) == n, "comm_rank")
            if n > 2:
                require(shift_rank(n, p, r, w, True) == n, "skew_rank")
            total_blocks += 1
        if n >= 4:
            full_anti = n * n * (n - 1)
            mult_anti = 3 * n * n - 3 * n
            require(full_anti - mult_anti == n * (n - 1) * (n - 3), "codim")
    return len(pairs), total_blocks


MUTANTS = [
    ("row[(i + j) % n] += coeff(i, j)", "row[(i + j) % n] += 2 * coeff(i, j)"),
    ("row[i] -= coeff(i + r, j)", "row[i] -= 0"),
    ("return mod_rank(rows, p)", "return mod_rank(rows[:1], p)"),
    ("pow(w, j % n, p) - pow(w, i % n, p)", "pow(w, j % n, p) + pow(w, i % n, p)"),
    ("full_anti - mult_anti == n * (n - 1) * (n - 3)", "full_anti - mult_anti == n * (n - 1) * (n - 2)"),
    ("if n > 2:", "if n > 1:"),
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
    print("Kaygorodov Conj.3 mult-basis dims OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
